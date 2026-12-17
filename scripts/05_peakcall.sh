#!/bin/zsh
set -eo pipefail

###############################################################################
# 05_peakcall.sh
#
# SEACR peak calling (modes and thresholds from config.json), then MACS3:
#   - SEACR "norm" on unscaled bedGraphs (SEACR scales IgG to target)
#   - SEACR "non" on spike-in-scaled bedGraphs
#   - MACS3 on MAPQ30 BAMs (MACS3 scales treatment vs. control by read depth),
#     per replicate and with replicates pooled; narrow or broad per target
#     (macs3_narrow_targets / macs3_broad_targets in config.json)
# Each target is paired with the control of the same group and replicate
# (same tissue prep). Peaks are called on non-deduplicated data.
# Blacklist: removed from SEACR input in 04; MACS3 peaks filtered after calling.
# Existing outputs are kept, so a stopped run can be restarted.
#
# Inputs:
#   - 09_peaks_seacr/bedgraph/*.<assembly>.raw.bedgraph        (from 04_bw_bg.sh)
#   - 09_peaks_seacr/bedgraph/*.<assembly>.spikeNorm.bedgraph  (from 04_bw_bg.sh)
#   - 03_align_<assembly>/*.<assembly>.mapq30.bam
#
# Outputs:
#   - 09_peaks_seacr/<SAMPLE>_SEACR_<mode>.<threshold>.bed
#   - 08_peaks_macs3/<SAMPLE>_peaks.bed (blacklist-filtered narrowPeak/broadPeak, all columns)
#   - 08_peaks_macs3/<GENOTYPE>_<TARGET>_pooled_peaks.bed
#   - 08_peaks_macs3/ also keeps MACS3's own outputs (narrowPeak/broadPeak, xls, summits)
#
# Usage: zsh scripts/05_peakcall.sh [config.json]
# Requires: cutrun conda env (full path in config.json)
###############################################################################

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
REPO_DIR="${SCRIPT_DIR:h}"
source "$REPO_DIR/scripts/parse_config.sh"

CONFIG_FILE="${1:-$REPO_DIR/config.json}"
load_config "$CONFIG_FILE"

# Activate the env by its full path, using the conda installation it belongs to
[[ -d "$ENV_CUTRUN" ]] || { echo "ERROR: conda env not found: $ENV_CUTRUN"; exit 1; }
eval "$("${ENV_CUTRUN%/envs/*}/bin/conda" shell.zsh hook)"
conda activate "$ENV_CUTRUN"
detect_threads

[[ -f "$SEACR_SCRIPT" ]] || { echo "ERROR: SEACR script not found: $SEACR_SCRIPT"; exit 1; }

# SEACR calls "Rscript" from PATH (R is installed in the cutrun env)
command -v Rscript &>/dev/null || { echo "ERROR: Rscript not found in $ENV_CUTRUN"; exit 1; }

# MACS3 genome-size shorthand for the configured assembly
case "$SPEC_GEN" in
    mm*) MACS_GSIZE="mm" ;;
    hg*) MACS_GSIZE="hs" ;;
    *)   echo "ERROR: no MACS3 genome size defined for assembly $SPEC_GEN"; exit 1 ;;
esac

# SEACR modes and thresholds from config.json
SEACR_MODES=(${=PARAM_SEACR_MODES})
SEACR_THRESHOLDS=(${=PARAM_SEACR_THRESHOLDS})

mkdir -p "$MACS3_DIR" "$SEACR_DIR"

PIPELINE_LOG="$PROJECT/05_peakcall_$(date +%Y%m%d_%H%M%S).log"

{
echo "======================================="
echo " 05_peakcall.sh"
echo " Date: $(date)"
echo " Config: $CONFIG_FILE"
echo " Conda env: $CONDA_PREFIX"
echo " SEACR script: $SEACR_SCRIPT"
echo " Rscript: $(command -v Rscript)"
echo " SEACR modes: ${SEACR_MODES[*]}"
echo " SEACR thresholds: ${SEACR_THRESHOLDS[*]}"
echo " Control: $CONTROL"
echo " Blacklist: ${BLACKLIST:-none}"
echo " MACS3 genome size: $MACS_GSIZE"
echo " MACS3 narrow targets: ${PARAM_MACS_NARROW:-none}"
echo " MACS3 broad targets: ${PARAM_MACS_BROAD:-none}"
echo " Using $THREADS threads"
echo "======================================="
echo

###############################################################################
# SEACR peak calling
###############################################################################
for MODE in "${SEACR_MODES[@]}"; do
    # "norm": SEACR scales IgG to target itself, so use unscaled coverage
    # "non":  no internal scaling, so use spike-in-scaled coverage
    if [[ "$MODE" == "norm" ]]; then BG_TYPE="raw"; else BG_TYPE="spikeNorm"; fi

    echo "Running SEACR ($MODE mode, $BG_TYPE bedGraphs)..."

    for BG in "$BEDGRAPH_DIR"/*.$SPEC_GEN.$BG_TYPE.bedgraph; do
        BASENAME=$(basename "$BG" .$SPEC_GEN.$BG_TYPE.bedgraph)

        GENO=$(echo "$BASENAME" | cut -d'_' -f1)
        TARGET=$(echo "$BASENAME" | cut -d'_' -f2)
        REP=$(echo "$BASENAME" | cut -d'_' -f3)

        # Skip the control as treatment
        if [[ "$TARGET" == "$CONTROL" ]]; then continue; fi

        CTRL_BG=$(ls "$BEDGRAPH_DIR"/"${GENO}"_"${CONTROL}"_"${REP}"(|_*)".$SPEC_GEN.$BG_TYPE.bedgraph" 2>/dev/null | head -n1 || true)

        if [[ -z "$CTRL_BG" ]]; then
            echo "WARNING: No $CONTROL bedGraph for $BASENAME (rep $REP), skipping SEACR."
            continue
        fi

        OUT_PREFIX="$SEACR_DIR/${BASENAME}_SEACR_${MODE}"

        echo "SEACR treatment: $BG"
        echo "      control:   $CTRL_BG"
        echo "      prefix:    $OUT_PREFIX"

        for THR in "${SEACR_THRESHOLDS[@]}"; do
            if [[ -e "$OUT_PREFIX.$THR.bed" ]]; then echo "Exists, skipping: $OUT_PREFIX.$THR.bed"; continue; fi
            LC_ALL=C bash "$SEACR_SCRIPT" "$BG" "$CTRL_BG" "$MODE" "$THR" "$OUT_PREFIX"
        done

        echo
    done
done

echo "SEACR peak calling complete."
echo

###############################################################################
# MACS3 peak calling
###############################################################################
echo "Running MACS3 peak calling..."

for BAM in "$ALIGN_SPECIES"/*.$SPEC_GEN.mapq30.bam; do
    BASENAME=$(basename "$BAM" .$SPEC_GEN.mapq30.bam)
    GENO=$(echo "$BASENAME" | cut -d'_' -f1)
    TARGET=$(echo "$BASENAME" | cut -d'_' -f2)
    REP=$(echo "$BASENAME" | cut -d'_' -f3)

    if [[ "$TARGET" == "$CONTROL" ]]; then continue; fi
    if [[ -e "$MACS3_DIR/${BASENAME}_peaks.narrowPeak" || -e "$MACS3_DIR/${BASENAME}_peaks.broadPeak" ]]; then
        echo "Exists, skipping MACS3: $BASENAME"; continue
    fi

    CTRL_BAM=$(ls "$ALIGN_SPECIES"/"${GENO}"_"${CONTROL}"_"${REP}"(|_*)".$SPEC_GEN.mapq30.bam" 2>/dev/null | head -n1 || true)
    if [[ -z "$CTRL_BAM" ]]; then
        echo "WARNING: No $CONTROL control for $BASENAME (rep $REP), skipping."
        continue
    fi

    echo "MACS3 treatment: $BAM"
    echo "      control:   $CTRL_BAM"

    if [[ " $PARAM_MACS_BROAD " == *" $TARGET "* ]]; then
        macs3 callpeak -t "$BAM" -c "$CTRL_BAM" -f BAMPE -g "$MACS_GSIZE" \
            --keep-dup all --broad --broad-cutoff 0.1 \
            --outdir "$MACS3_DIR" -n "$BASENAME"
    elif [[ " $PARAM_MACS_NARROW " == *" $TARGET "* ]]; then
        macs3 callpeak -t "$BAM" -c "$CTRL_BAM" -f BAMPE -g "$MACS_GSIZE" \
            --keep-dup all \
            --outdir "$MACS3_DIR" -n "$BASENAME"
    else
        echo "  $TARGET is in neither macs3_narrow_targets nor macs3_broad_targets; skipping MACS3."
    fi
    echo
done

###############################################################################
# MACS3 pooled replicates: all replicates of a target vs. the controls of the
# same group and replicates. Move failed replicates out of
# 03_align_<assembly> before pooling.
###############################################################################
echo "Running MACS3 on pooled replicates..."

for GT in $(for B in "$ALIGN_SPECIES"/*.$SPEC_GEN.mapq30.bam; do basename "$B" | cut -d'_' -f1,2; done | sort -u); do
    GENO=${GT%%_*}
    TARGET=${GT#*_}
    NAME="${GT}_pooled"

    if [[ "$TARGET" == "$CONTROL" ]]; then continue; fi
    if [[ -e "$MACS3_DIR/${NAME}_peaks.narrowPeak" || -e "$MACS3_DIR/${NAME}_peaks.broadPeak" ]]; then
        echo "Exists, skipping MACS3: $NAME"; continue
    fi

    # Pool the target replicates and the controls of those same replicates
    T_BAMS=( "$ALIGN_SPECIES"/${GT}_*.$SPEC_GEN.mapq30.bam(N) )
    C_BAMS=()
    for TB in "${T_BAMS[@]}"; do
        REP=$(basename "$TB" .$SPEC_GEN.mapq30.bam | cut -d'_' -f3)
        C_BAMS+=( "$ALIGN_SPECIES"/${GENO}_${CONTROL}_${REP}(|_*).$SPEC_GEN.mapq30.bam(N) )
    done
    if (( ${#C_BAMS} == 0 )); then
        echo "WARNING: No $CONTROL BAMs for $GT replicates, skipping pooled $GT."
        continue
    fi

    echo "MACS3 pooled treatment: ${T_BAMS[*]:t}"
    echo "             control:   ${C_BAMS[*]:t}"

    if [[ " $PARAM_MACS_BROAD " == *" $TARGET "* ]]; then
        macs3 callpeak -t $T_BAMS -c $C_BAMS -f BAMPE -g "$MACS_GSIZE" \
            --keep-dup all --broad --broad-cutoff 0.1 \
            --outdir "$MACS3_DIR" -n "$NAME"
    elif [[ " $PARAM_MACS_NARROW " == *" $TARGET "* ]]; then
        macs3 callpeak -t $T_BAMS -c $C_BAMS -f BAMPE -g "$MACS_GSIZE" \
            --keep-dup all \
            --outdir "$MACS3_DIR" -n "$NAME"
    else
        echo "  $TARGET is in neither macs3_narrow_targets nor macs3_broad_targets; skipping MACS3."
    fi
    echo
done

# Final MACS3 peak BEDs: blacklist-filtered (MACS3 uses a local control background,
# so filtering is done after calling). All narrowPeak/broadPeak columns are kept.
echo "Writing MACS3 peak BEDs${BLACKLIST:+ (blacklist-filtered)}..."
for PK in "$MACS3_DIR"/*_peaks.(narrowPeak|broadPeak)(N); do
    if [[ -n "$BLACKLIST" ]]; then
        bedtools intersect -v -a "$PK" -b "$BLACKLIST" > "${PK%.*}.bed"
    else
        cp "$PK" "${PK%.*}.bed"
    fi
done

echo "MACS3 peak calling complete."
echo
echo "Next: scripts/06_annotate.sh (HOMER annotation), then scripts/07_consensus.sh."
echo "=== 05_peakcall.sh COMPLETE ==="

} 2>&1 | tee "$PIPELINE_LOG"
