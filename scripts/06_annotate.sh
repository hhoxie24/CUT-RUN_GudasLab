#!/bin/zsh
set -eo pipefail

###############################################################################
# 06_annotate.sh
#
# HOMER annotation (annotatePeaks.pl) of every individual peak BED from 05:
#   - 08_peaks_macs3/*_peaks.bed  (per replicate and pooled; blacklist-filtered)
#   - 09_peaks_seacr/*_SEACR_<mode>.<threshold>.bed
# Writes <peak file name>_anno.txt next to each BED. Empty peak files are skipped.
# Existing annotations are kept, so a stopped run can be restarted.
#
# Usage: zsh scripts/06_annotate.sh [config.json]
# Requires: cutrun conda env, HOMER with the genome for <assembly> installed
#           (perl <Homer>/configureHomer.pl -install <assembly>)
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

export PATH="$HOMER_BIN:$HOMER_CPP:$PATH"
command -v annotatePeaks.pl &>/dev/null || { echo "ERROR: annotatePeaks.pl not found in $HOMER_BIN"; exit 1; }

PIPELINE_LOG="$PROJECT/06_annotate_$(date +%Y%m%d_%H%M%S).log"

{
echo "======================================="
echo " 06_annotate.sh"
echo " Date: $(date)"
echo " Config: $CONFIG_FILE"
echo " HOMER: $HOMER_BIN   Genome: $SPEC_GEN"
echo "======================================="
echo

echo "Annotating MACS3 peaks in $MACS3_DIR ..."
for BED in "$MACS3_DIR"/*_peaks.bed(N); do
    annotate_peaks "$BED" "${BED%.bed}"
done
echo

echo "Annotating SEACR peaks in $SEACR_DIR ..."
for BED in "$SEACR_DIR"/*_SEACR_*.(stringent|relaxed).bed(N); do
    annotate_peaks "$BED" "${BED%.bed}"
done
echo

echo "=== 06_annotate.sh COMPLETE ==="

} 2>&1 | tee "$PIPELINE_LOG"
