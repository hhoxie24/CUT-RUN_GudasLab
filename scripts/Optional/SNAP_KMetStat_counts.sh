#!/bin/zsh
set -eo pipefail

###############################################################################
# SNAP_KMetStat_counts.sh  (optional)
#
# Histone specificity QC for CUT&RUN with the EpiCypher SNAP-CUTANA K-MetStat
# Panel: counts the panel's 32 nucleosome barcodes in the raw FASTQs of samples
# whose target is in kmetstat_targets (config.json). Counting is done by
# kmetstat_counts.R (same folder) with the R in the cutrun conda env.
# Run after 03_align_spikein.sh to include barcode reads as % of aligned reads.
#
# Outputs (<project_dir>/qc_kmetstat/):
#   - kmetstat_barcode_counts.tsv  per sample, read (R1/R2) and barcode
#   - kmetstat_ptm_summary.tsv     per sample and PTM: % of barcode reads, % of on-target PTM
#   - kmetstat_sample_summary.tsv  per sample: barcode reads as % of uniquely aligned pairs
#
# Usage: zsh scripts/Optional/SNAP_KMetStat_counts.sh [config.json]
# Requires: cutrun conda env (full path in config.json)
###############################################################################

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
REPO_DIR="${SCRIPT_DIR:h:h}"
source "$REPO_DIR/scripts/parse_config.sh"

CONFIG_FILE="${1:-$REPO_DIR/config.json}"
load_config "$CONFIG_FILE"

[[ -n "$PARAM_KMETSTAT" ]] || { echo "ERROR: set parameters.kmetstat_targets in config.json"; exit 1; }

# Activate the env by its full path, using the conda installation it belongs to
[[ -d "$ENV_CUTRUN" ]] || { echo "ERROR: conda env not found: $ENV_CUTRUN"; exit 1; }
eval "$("${ENV_CUTRUN%/envs/*}/bin/conda" shell.zsh hook)"
conda activate "$ENV_CUTRUN"

OUT_DIR="$PROJECT/qc_kmetstat"
PIPELINE_LOG="$PROJECT/SNAP_KMetStat_counts_$(date +%Y%m%d_%H%M%S).log"

{
echo "======================================="
echo " SNAP_KMetStat_counts.sh"
echo " Date: $(date)"
echo " Input dir: $INPUT_DIR"
echo " Targets: $PARAM_KMETSTAT"
echo " Rscript: $(command -v Rscript)"
echo " Output: $OUT_DIR"
echo "======================================="
echo

Rscript "$SCRIPT_DIR/kmetstat_counts.R" "$INPUT_DIR" "$OUT_DIR" "$SPIKE_DIR/spikein_counts_raw.tsv" ${=PARAM_KMETSTAT}

echo
echo "=== SNAP_KMetStat_counts.sh COMPLETE ==="

} 2>&1 | tee "$PIPELINE_LOG"
