#!/bin/zsh
set -eo pipefail

###############################################################################
# 08_motifs.sh
#
# HOMER motif analysis (findMotifsGenome.pl) of the consensus peak sets from
# 07_consensus.sh, for the targets in homer_motif_targets (config.json; empty =
# all targets). Known-motif enrichment always; de novo motifs if
# homer_motif_denovo is true. Regions are centered and resized to
# homer_motif_size bp; HOMER picks a GC-matched genomic background.
# Finished sets are skipped, so a stopped run can be restarted.
#
# Outputs (11_motifs/):
#   - <GENOTYPE>_<TARGET>_<set>/knownResults.txt and knownResults.html
#   - <GENOTYPE>_<TARGET>_<set>/homerResults.html  (de novo, if enabled)
#   - preparsed/  HOMER background files, reused between runs
#
# Usage: zsh scripts/08_motifs.sh [config.json]
# Requires: cutrun conda env, HOMER with the genome for <assembly> installed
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

export PATH="$HOMER_BIN:$HOMER_CPP:$PATH"
command -v findMotifsGenome.pl &>/dev/null || { echo "ERROR: findMotifsGenome.pl not found in $HOMER_BIN"; exit 1; }

if [[ "$PARAM_MOTIF_DENOVO" == "true" ]]; then
    NOMOTIF=""; DONE_FILE="homerResults.html"
else
    NOMOTIF="-nomotif"; DONE_FILE="knownResults.html"
fi

mkdir -p "$MOTIF_DIR/preparsed"

PIPELINE_LOG="$PROJECT/08_motifs_$(date +%Y%m%d_%H%M%S).log"

{
echo "======================================="
echo " 08_motifs.sh"
echo " Date: $(date)"
echo " Config: $CONFIG_FILE"
echo " HOMER: $HOMER_BIN   Genome: $SPEC_GEN"
echo " Targets: ${PARAM_MOTIF_TARGETS:-all}"
echo " Region size: $PARAM_MOTIF_SIZE bp   De novo: $PARAM_MOTIF_DENOVO"
echo " Using $THREADS threads"
echo "======================================="
echo

for BED in "$CONSENSUS_DIR"/*.consensus.bed(N); do
    NAME=${${BED:t}%.consensus.bed}
    TARGET=$(echo "$NAME" | cut -d'_' -f2)
    if [[ -n "$PARAM_MOTIF_TARGETS" && " $PARAM_MOTIF_TARGETS " != *" $TARGET "* ]]; then continue; fi

    OUT="$MOTIF_DIR/$NAME"
    if [[ -s "$OUT/$DONE_FILE" ]]; then echo "Exists, skipping: $NAME"; continue; fi
    if [[ ! -s "$BED" ]]; then echo "No consensus regions, skipping: $NAME"; continue; fi

    echo "Motif analysis: $NAME ($(wc -l < "$BED" | tr -d ' ') regions)"

    # HOMER needs unique peak IDs and a strand column
    awk 'BEGIN{OFS="\t"} {print $1, $2, $3, $4, ".", "+"}' "$BED" > "$MOTIF_DIR/$NAME.homer.tmp.bed"

    findMotifsGenome.pl "$MOTIF_DIR/$NAME.homer.tmp.bed" "$SPEC_GEN" "$OUT" \
        -size "$PARAM_MOTIF_SIZE" -p $THREADS \
        -preparsedDir "$MOTIF_DIR/preparsed" $NOMOTIF

    rm -f "$MOTIF_DIR/$NAME.homer.tmp.bed"
    echo
done

echo "=== 08_motifs.sh COMPLETE ==="

} 2>&1 | tee "$PIPELINE_LOG"
