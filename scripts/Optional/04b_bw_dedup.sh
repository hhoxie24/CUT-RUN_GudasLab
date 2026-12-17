#!/bin/zsh
set -eo pipefail

###############################################################################
# 04b_bw_dedup.sh  (optional)
#
# Deduplicated BigWigs (spike-in and CPM) for target samples, from the
# mapq30.dedup.bam files made by 03_align_spikein.sh. Run by hand after
# checking duplicate rates (end of the 03 log, multiqc_report.html).
# Control BigWigs are already made by 04_bw_bg.sh and are skipped here.
# Display only: peaks are called on non-deduplicated data.
# Existing non-empty outputs are kept, so a stopped run can be restarted.
#
# Outputs:
#   - 07_bigwig/dedup/<SAMPLE>.<assembly>.dedup.spikeNorm.bw
#   - 07_bigwig_cpm/dedup/<SAMPLE>.dedup.cpm.bw
#
# Usage: zsh scripts/Optional/04b_bw_dedup.sh [config.json]
# Requires: cutrun conda env (full path in config.json)
###############################################################################

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
REPO_DIR="${SCRIPT_DIR:h:h}"
source "$REPO_DIR/scripts/parse_config.sh"

CONFIG_FILE="${1:-$REPO_DIR/config.json}"
load_config "$CONFIG_FILE"

# Activate the env by its full path, using the conda installation it belongs to
[[ -d "$ENV_CUTRUN" ]] || { echo "ERROR: conda env not found: $ENV_CUTRUN"; exit 1; }
eval "$("${ENV_CUTRUN%/envs/*}/bin/conda" shell.zsh hook)"
conda activate "$ENV_CUTRUN"
detect_threads

mkdir -p "$BIGWIG_DIR/dedup" "$CPM_DIR/dedup"

if [[ ! -f "$NORM_TSV" ]]; then
    echo "ERROR: $NORM_TSV not found. Run 03_align_spikein.sh first."
    exit 1
fi

PIPELINE_LOG="$PROJECT/04b_bw_dedup_$(date +%Y%m%d_%H%M%S).log"

{
echo "======================================="
echo " 04b_bw_dedup.sh"
echo " Date: $(date)"
echo " Config: $CONFIG_FILE"
echo " Conda env: $CONDA_PREFIX"
echo " BAM source: $ALIGN_SPECIES (mapq30.dedup)"
echo " BigWigs with --centerReads: ${PARAM_BW_CENTER:-none}"
echo " Using $THREADS threads"
echo "======================================="
echo

tail -n +2 "$NORM_TSV" | while read SAMPLE SPEC_UNIQ ECOLI_UNIQ SPIKE_FRAC SCALE; do
    BAM="$ALIGN_SPECIES/${SAMPLE}.$SPEC_GEN.mapq30.dedup.bam"
    if [[ ! -f "$BAM" ]]; then echo "WARNING: $BAM not found, skipping."; continue; fi

    TARGET=$(echo "$SAMPLE" | cut -d'_' -f2)
    if [[ " $PARAM_BW_CENTER " == *" $TARGET "* ]]; then CENTER="--centerReads"; else CENTER=""; fi

    # Spike-in-scaled BigWig
    BW_OUT="$BIGWIG_DIR/dedup/${SAMPLE}.$SPEC_GEN.dedup.spikeNorm.bw"
    if [[ -s "$BW_OUT" ]]; then
        echo "Exists, skipping: $BW_OUT"
    else
        bamCoverage -b "$BAM" -o "${BW_OUT%.bw}.tmp.bw" \
            --normalizeUsing None --scaleFactor "$SCALE" \
            --binSize "$PARAM_BW_BIN" --extendReads $CENTER -p $THREADS
        mv "${BW_OUT%.bw}.tmp.bw" "$BW_OUT"
    fi

    # CPM BigWig
    BW="$CPM_DIR/dedup/${SAMPLE}.dedup.cpm.bw"
    if [[ -s "$BW" ]]; then
        echo "Exists, skipping: $BW"
    else
        bamCoverage --bam "$BAM" --outFileName "${BW%.bw}.tmp.bw" \
            --binSize "$PARAM_BW_BIN" --normalizeUsing CPM \
            --ignoreForNormalization chrX chrY chrM --extendReads $CENTER -p $THREADS
        mv "${BW%.bw}.tmp.bw" "$BW"
    fi
    echo "  $SAMPLE (sf=$SCALE) $CENTER"
done

echo
echo "=== 04b_bw_dedup.sh COMPLETE ==="

} 2>&1 | tee "$PIPELINE_LOG"
