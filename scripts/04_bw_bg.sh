#!/bin/zsh
set -eo pipefail

###############################################################################
# 04_bw_bg.sh
#
# Generates BigWigs and SEACR bedGraphs from NON-DEDUPLICATED MAPQ30 BAMs
# (duplicates retained), plus deduplicated BigWigs for the control (IgG),
# then runs 05_peakcall.sh. Deduplicated target BigWigs: scripts/Optional/04b_bw_dedup.sh.
# Existing non-empty outputs are kept, so a stopped run can be restarted.
#
# Inputs (from 03_align_spikein.sh):
#   - 03_align_<assembly>/*.<assembly>.mapq30.bam
#   - 05_spikein/spikein_normalization.tsv  (scaleFactor = min E. coli / E. coli)
#
# Outputs:
#   - 07_bigwig/<SAMPLE>.<assembly>.spikeNorm.bw
#   - 07_bigwig_cpm/<SAMPLE>.cpm.bw
#   - 07_bigwig/dedup/<CONTROL SAMPLE>.<assembly>.dedup.spikeNorm.bw
#   - 07_bigwig_cpm/dedup/<CONTROL SAMPLE>.dedup.cpm.bw
#   - 09_peaks_seacr/bedgraph/<SAMPLE>.<assembly>.raw.bedgraph        (SEACR "norm")
#   - 09_peaks_seacr/bedgraph/<SAMPLE>.<assembly>.spikeNorm.bedgraph  (SEACR "non")
#
# Usage: zsh scripts/04_bw_bg.sh [config.json]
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

mkdir -p "$BIGWIG_DIR" "$CPM_DIR" "$BIGWIG_DIR/dedup" "$CPM_DIR/dedup" "$SEACR_DIR" "$BEDGRAPH_DIR"

if [[ ! -f "$NORM_TSV" ]]; then
    echo "ERROR: $NORM_TSV not found. Run 03_align_spikein.sh first."
    exit 1
fi

PIPELINE_LOG="$PROJECT/04_bw_bg_$(date +%Y%m%d_%H%M%S).log"

{
echo "======================================="
echo " 04_bw_bg.sh"
echo " Date: $(date)"
echo " Config: $CONFIG_FILE"
echo " Conda env: $CONDA_PREFIX"
echo " Spike-in table: $NORM_TSV"
echo " BAM source: $ALIGN_SPECIES (mapq30, dups retained)"
echo " Blacklist: ${BLACKLIST:-none}"
echo " BigWigs with --centerReads: ${PARAM_BW_CENTER:-none}"
echo " Using $THREADS threads"
echo "======================================="
echo

# Generate genome sizes file from BAM headers
if [[ ! -f "$GENOME_SIZES" ]]; then
    echo "Generating chromosome sizes from first BAM header..."
    FIRST_BAM=$(ls "$ALIGN_SPECIES"/*.$SPEC_GEN.mapq30.bam | head -1)
    samtools view -H "$FIRST_BAM" \
        | grep "^@SQ" \
        | awk -F'\t' '{gsub(/SN:/, "", $2); gsub(/LN:/, "", $3); print $2"\t"$3}' \
        > "$GENOME_SIZES"
    echo "Wrote: $GENOME_SIZES ($(wc -l < "$GENOME_SIZES") contigs)"
fi

###############################################################################
# Spike-in-normalized BigWigs (deeptools bamCoverage)
###############################################################################
echo "Generating spike-in-normalized BigWigs (non-deduplicated BAMs)..."

tail -n +2 "$NORM_TSV" | while read SAMPLE SPEC_UNIQ ECOLI_UNIQ SPIKE_FRAC SCALE; do
    BAM="$ALIGN_SPECIES/${SAMPLE}.$SPEC_GEN.mapq30.bam"

    if [[ ! -f "$BAM" ]]; then
        echo "WARNING: BAM not found for $SAMPLE, skipping BigWig."
        continue
    fi

    BW_OUT="$BIGWIG_DIR/${SAMPLE}.$SPEC_GEN.spikeNorm.bw"
    if [[ -s "$BW_OUT" ]]; then echo "Exists, skipping: $BW_OUT"; continue; fi

    # TF tracks: --centerReads (fragment midpoints); other targets: full fragments
    TARGET=$(echo "$SAMPLE" | cut -d'_' -f2)
    if [[ " $PARAM_BW_CENTER " == *" $TARGET "* ]]; then CENTER="--centerReads"; else CENTER=""; fi

    echo "Sample: $SAMPLE  scaleFactor: $SCALE  $CENTER"

    bamCoverage \
        -b "$BAM" \
        -o "${BW_OUT%.bw}.tmp.bw" \
        --normalizeUsing None \
        --scaleFactor "$SCALE" \
        --binSize "$PARAM_BW_BIN" \
        --extendReads $CENTER \
        -p $THREADS
    mv "${BW_OUT%.bw}.tmp.bw" "$BW_OUT"

    echo
done

echo "Spike-in BigWigs generated."
echo

###############################################################################
# CPM-normalized BigWigs
###############################################################################
echo "Generating CPM-normalized BigWigs..."

for BAM in "$ALIGN_SPECIES"/*.$SPEC_GEN.mapq30.bam; do
    BASENAME=$(basename "$BAM" .$SPEC_GEN.mapq30.bam)
    BW="$CPM_DIR/${BASENAME}.cpm.bw"
    if [[ -s "$BW" ]]; then echo "Exists, skipping: $BW"; continue; fi

    TARGET=$(echo "$BASENAME" | cut -d'_' -f2)
    if [[ " $PARAM_BW_CENTER " == *" $TARGET "* ]]; then CENTER="--centerReads"; else CENTER=""; fi

    echo "Processing: $BASENAME  $CENTER"

    bamCoverage \
        --bam "$BAM" \
        --outFileName "${BW%.bw}.tmp.bw" \
        --binSize "$PARAM_BW_BIN" \
        --normalizeUsing CPM \
        --ignoreForNormalization chrX chrY chrM \
        --extendReads $CENTER \
        -p $THREADS
    mv "${BW%.bw}.tmp.bw" "$BW"
done

echo "CPM tracks generated in $CPM_DIR"
echo

###############################################################################
# Deduplicated BigWigs for the control (spike-in and CPM); display only
###############################################################################
echo "Generating deduplicated $CONTROL BigWigs..."

tail -n +2 "$NORM_TSV" | while read SAMPLE SPEC_UNIQ ECOLI_UNIQ SPIKE_FRAC SCALE; do
    TARGET=$(echo "$SAMPLE" | cut -d'_' -f2)
    if [[ "$TARGET" != "$CONTROL" ]]; then continue; fi

    BAM="$ALIGN_SPECIES/${SAMPLE}.$SPEC_GEN.mapq30.dedup.bam"
    if [[ ! -f "$BAM" ]]; then echo "WARNING: $BAM not found, skipping."; continue; fi

    BW_OUT="$BIGWIG_DIR/dedup/${SAMPLE}.$SPEC_GEN.dedup.spikeNorm.bw"
    if [[ -s "$BW_OUT" ]]; then
        echo "Exists, skipping: $BW_OUT"
    else
        bamCoverage -b "$BAM" -o "${BW_OUT%.bw}.tmp.bw" \
            --normalizeUsing None --scaleFactor "$SCALE" \
            --binSize "$PARAM_BW_BIN" --extendReads -p $THREADS
        mv "${BW_OUT%.bw}.tmp.bw" "$BW_OUT"
    fi

    BW="$CPM_DIR/dedup/${SAMPLE}.dedup.cpm.bw"
    if [[ -s "$BW" ]]; then
        echo "Exists, skipping: $BW"
    else
        bamCoverage --bam "$BAM" --outFileName "${BW%.bw}.tmp.bw" \
            --binSize "$PARAM_BW_BIN" --normalizeUsing CPM \
            --ignoreForNormalization chrX chrY chrM --extendReads -p $THREADS
        mv "${BW%.bw}.tmp.bw" "$BW"
    fi
    echo "  $SAMPLE (sf=$SCALE)"
done
echo

###############################################################################
# SEACR-compatible bedGraphs (bedtools fragment method)
###############################################################################
echo "Generating SEACR-compatible fragment bedGraphs (raw and spike-in-scaled)..."

tail -n +2 "$NORM_TSV" | while read SAMPLE SPEC_UNIQ ECOLI_UNIQ SPIKE_FRAC SCALE; do
    BAM="$ALIGN_SPECIES/${SAMPLE}.$SPEC_GEN.mapq30.bam"

    if [[ ! -f "$BAM" ]]; then
        echo "WARNING: BAM not found for $SAMPLE, skipping bedGraph."
        continue
    fi

    BG_RAW="$BEDGRAPH_DIR/${SAMPLE}.$SPEC_GEN.raw.bedgraph"
    BG_OUT="$BEDGRAPH_DIR/${SAMPLE}.$SPEC_GEN.spikeNorm.bedgraph"
    if [[ -s "$BG_RAW" && -s "$BG_OUT" ]]; then echo "Exists, skipping: $SAMPLE bedGraphs"; continue; fi

    echo "Sample: $SAMPLE  scaleFactor: $SCALE"

    # Name-sort → fragment BED → coverage bedGraph
    samtools sort -n -@ $THREADS "$BAM" \
    | bedtools bamtobed -bedpe -i stdin \
    | awk -v maxfrag="$PARAM_FRAG_MAX" '$1==$4 && $6-$2 < maxfrag {print $0}' \
    | cut -f 1,2,6 \
    | sort -k1,1 -k2,2n -k3,3n \
    > "$BEDGRAPH_DIR/${SAMPLE}.fragments.bed"

    # Drop fragments overlapping blacklisted regions (SEACR thresholds use genome-wide signal)
    if [[ -n "$BLACKLIST" ]]; then
        bedtools intersect -v -a "$BEDGRAPH_DIR/${SAMPLE}.fragments.bed" -b "$BLACKLIST" \
            > "$BEDGRAPH_DIR/${SAMPLE}.fragments.noBL.bed"
        mv "$BEDGRAPH_DIR/${SAMPLE}.fragments.noBL.bed" "$BEDGRAPH_DIR/${SAMPLE}.fragments.bed"
    fi

    # Unscaled fragment coverage (SEACR "norm") and spike-in-scaled copy (SEACR "non")
    bedtools genomecov \
        -bg \
        -i "$BEDGRAPH_DIR/${SAMPLE}.fragments.bed" \
        -g "$GENOME_SIZES" \
    > "$BG_RAW.tmp"
    mv "$BG_RAW.tmp" "$BG_RAW"

    awk -v sf="$SCALE" 'BEGIN{OFS="\t"} {$4 = $4 * sf; print}' "$BG_RAW" > "$BG_OUT.tmp"
    mv "$BG_OUT.tmp" "$BG_OUT"

    rm -f "$BEDGRAPH_DIR/${SAMPLE}.fragments.bed"
    echo
done

echo "SEACR bedGraphs generated."
echo

echo "=== 04_bw_bg.sh COMPLETE ==="

} 2>&1 | tee "$PIPELINE_LOG"

# Continue the chain: peak calling (05)
zsh "$SCRIPT_DIR/05_peakcall.sh" "$CONFIG_FILE"
