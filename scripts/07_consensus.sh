#!/bin/zsh
set -eo pipefail

###############################################################################
# 07_consensus.sh
#
# Consensus peaks: regions found in at least consensus_min_replicates
# replicates (config.json, default 2), for each group + target and each peak set:
#   - MACS3 per-replicate peaks   (08_peaks_macs3/*_peaks.bed; pooled peaks not used)
#   - SEACR, each mode/threshold  (09_peaks_seacr/*_SEACR_<mode>.<threshold>.bed)
# Method: each replicate's peaks are labelled with the replicate number, pooled,
# and merged with bedtools merge; a merged region's replicate count is the number
# of distinct replicates with a peak overlapping it. Overlapping peaks are joined,
# so a consensus region spans the union of its overlapping replicate peaks.
#
# Outputs (10_consensus/):
#   - <GENOTYPE>_<TARGET>_<set>.consensus.bed       chr, start, end, name, n_replicates, strand
#   - <GENOTYPE>_<TARGET>_<set>.consensus_anno.txt  HOMER annotation
#   - consensus_summary.tsv                         per set: replicates, merged regions,
#                                                   consensus regions, regions in all replicates
#   - frip.tsv                                      per replicate peak file: % of the sample's
#                                                   fragments (MAPQ30, < fragment_max_size)
#                                                   overlapping its peaks (FRiP)
#
# Usage: zsh scripts/07_consensus.sh [config.json]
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
command -v annotatePeaks.pl &>/dev/null || { echo "ERROR: annotatePeaks.pl not found in $HOMER_BIN"; exit 1; }

mkdir -p "$CONSENSUS_DIR"
SUMMARY="$CONSENSUS_DIR/consensus_summary.tsv"

PIPELINE_LOG="$PROJECT/07_consensus_$(date +%Y%m%d_%H%M%S).log"

{
echo "======================================="
echo " 07_consensus.sh"
echo " Date: $(date)"
echo " Config: $CONFIG_FILE"
echo " Minimum replicates: $PARAM_MIN_REP"
echo " Output: $CONSENSUS_DIR"
echo "======================================="
echo

# Peak sets: label and file-name suffix (MACS3 first, then every SEACR mode/threshold)
SET_LABELS=(MACS3)
SET_DIRS=("$MACS3_DIR")
SET_SUFFIXES=("_peaks.bed")
for MODE in ${=PARAM_SEACR_MODES}; do
    for THR in ${=PARAM_SEACR_THRESHOLDS}; do
        SET_LABELS+=("SEACR_${MODE}.${THR}")
        SET_DIRS+=("$SEACR_DIR")
        SET_SUFFIXES+=("_SEACR_${MODE}.${THR}.bed")
    done
done

echo -e "group_target\tpeak_set\tn_replicates\tmerged_regions\tconsensus_regions\tin_all_replicates" > "$SUMMARY"

# FRiP: fragment BEDs are made once per sample, reused across peak sets, and removed at the end
FRIP="$CONSENSUS_DIR/frip.tsv"
FRAG_TMP="$CONSENSUS_DIR/fragments.tmp"
mkdir -p "$FRAG_TMP"
echo -e "sample\tpeak_set\tn_peaks\tfragments_in_peaks\ttotal_fragments\tfrip_pct" > "$FRIP"

# Genotype_target groups, from the MAPQ30 BAM names
for GT in $(for B in "$ALIGN_SPECIES"/*.$SPEC_GEN.mapq30.bam; do basename "$B" | cut -d'_' -f1,2; done | sort -u); do
    TARGET=${GT#*_}
    if [[ "$TARGET" == "$CONTROL" ]]; then continue; fi

    for i in {1..${#SET_LABELS}}; do
        LABEL=${SET_LABELS[$i]}
        # Replicate peak files for this group and set (pooled MACS3 peaks excluded)
        FILES=( "${SET_DIRS[$i]}"/${GT}_*${SET_SUFFIXES[$i]}(N) )
        FILES=( ${FILES:#*_pooled_*} )

        for F in "${FILES[@]}"; do
            S=${${F:t}%${SET_SUFFIXES[$i]}}
            FRAGS="$FRAG_TMP/$S.fragments.bed"
            if [[ ! -s "$FRAGS" ]]; then
                samtools sort -n -@ $THREADS "$ALIGN_SPECIES/$S.$SPEC_GEN.mapq30.bam" \
                | bedtools bamtobed -bedpe -i stdin \
                | awk -v maxfrag="$PARAM_FRAG_MAX" 'BEGIN{OFS="\t"} $1==$4 && $6-$2 < maxfrag {print $1, $2, $6}' \
                > "$FRAGS"
            fi
            N_TOT=$(wc -l < "$FRAGS" | tr -d ' ')
            N_PEAKS=$(wc -l < "$F" | tr -d ' ')
            if (( N_PEAKS > 0 )); then
                N_IN=$(cut -f1-3 "$F" | bedtools intersect -u -a "$FRAGS" -b stdin | wc -l | tr -d ' ')
            else
                N_IN=0
            fi
            awk -v s="$S" -v l="$LABEL" -v p="$N_PEAKS" -v n="$N_IN" -v t="$N_TOT" \
                'BEGIN{printf "%s\t%s\t%s\t%s\t%s\t%.2f\n", s, l, p, n, t, (t > 0 ? 100 * n / t : 0)}' >> "$FRIP"
        done

        if (( ${#FILES} < PARAM_MIN_REP )); then
            echo "$GT $LABEL: ${#FILES} replicate file(s), fewer than $PARAM_MIN_REP; skipped."
            continue
        fi

        OUT="$CONSENSUS_DIR/${GT}_${LABEL}.consensus"
        MERGED="$OUT.merged.tmp.bed"

        # Label peaks with the replicate number (third field of the sample name), then merge
        for F in "${FILES[@]}"; do
            REP=$(echo "${F:t}" | cut -d'_' -f3)
            awk -v r="$REP" 'BEGIN{OFS="\t"} {print $1, $2, $3, r}' "$F"
        done \
        | sort -k1,1 -k2,2n \
        | bedtools merge -i stdin -c 4 -o count_distinct \
        > "$MERGED"

        awk -v n="${GT}_${LABEL}" -v m="$PARAM_MIN_REP" 'BEGIN{OFS="\t"} $4 >= m {c++; print $1, $2, $3, n"_"c, $4, "."}' \
            "$MERGED" > "$OUT.bed"

        N_MERGED=$(wc -l < "$MERGED" | tr -d ' ')
        N_CONS=$(wc -l < "$OUT.bed" | tr -d ' ')
        N_ALL=$(awk -v k="${#FILES}" '$4 == k' "$MERGED" | wc -l | tr -d ' ')
        rm -f "$MERGED"

        echo -e "$GT\t$LABEL\t${#FILES}\t$N_MERGED\t$N_CONS\t$N_ALL" >> "$SUMMARY"
        echo "$GT $LABEL: ${#FILES} replicates, $N_MERGED merged regions, $N_CONS in >= $PARAM_MIN_REP replicates"

        annotate_peaks "$OUT.bed" "$OUT"
    done
done

rm -rf "$FRAG_TMP"

echo
cat "$SUMMARY"
echo
cat "$FRIP"
echo
echo "Next: scripts/08_motifs.sh (HOMER motif analysis of the consensus sets)."
echo "=== 07_consensus.sh COMPLETE ==="

} 2>&1 | tee "$PIPELINE_LOG"
