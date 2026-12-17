#!/bin/zsh
###############################################################################
# parse_config.sh
#
# Sourced by all pipeline scripts to load paths and parameters from config.json.
# Requires: python3 on PATH (used only to read the JSON; no extra packages).
# Functions: load_config, detect_threads, annotate_peaks
#
# Usage (in pipeline scripts in scripts/; scripts in scripts/Optional/ use ${SCRIPT_DIR:h:h}):
#   SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
#   REPO_DIR="${SCRIPT_DIR:h}"
#   source "$REPO_DIR/scripts/parse_config.sh"
#   load_config "${1:-$REPO_DIR/config.json}"
#
# After load_config, the following variables are set:
#   PROJECT, INPUT_DIR, SPEC_GEN, BT2, BT2_ECOLI, BLACKLIST, CONTROL,
#   HOMER_BIN, HOMER_CPP, SEACR_SCRIPT,
#   ENV_CUTRUN,
#   PARAM_MAX_INSERT, PARAM_MAPQ, PARAM_FRAG_MAX, PARAM_TG_CORES,
#   PARAM_BW_BIN, PARAM_BW_CENTER, PARAM_SEACR_MODES, PARAM_SEACR_THRESHOLDS,
#   PARAM_MACS_NARROW, PARAM_MACS_BROAD, PARAM_MIN_REP, PARAM_KMETSTAT,
#   PARAM_MOTIF_TARGETS, PARAM_MOTIF_SIZE, PARAM_MOTIF_DENOVO,
#   CLEAN_TAR
###############################################################################

load_config() {
    local CONFIG_FILE="$1"

    if [[ ! -f "$CONFIG_FILE" ]]; then
        echo "ERROR: config.json not found at $CONFIG_FILE"
        echo "       Copy config.json.example to config.json and edit paths."
        exit 1
    fi

    # Parse JSON with python (no jq dependency)
    eval "$(python3 - "$CONFIG_FILE" << 'PYEOF'
import json, sys

with open(sys.argv[1]) as f:
    cfg = json.load(f)

proj = cfg["project_dir"]
inp  = cfg.get("input_dir", "01_inputs")
g = cfg["genome"]
t = cfg["tools"]
p = cfg.get("parameters", {})
c = cfg.get("cleanup", {})

print(f'PROJECT="{proj}"')
print(f'INPUT_DIR="{proj}/{inp}"')
print(f'SPEC_GEN="{g["assembly"]}"')
print(f'BT2="{g["bowtie2_index"]}"')
print(f'BT2_ECOLI="{g["bowtie2_index_ecoli"]}"')
print(f'BLACKLIST="{g.get("blacklist", "")}"')
print(f'CONTROL="{cfg.get("samples", {}).get("control", "IgG")}"')
print(f'HOMER_BIN="{t["homer_bin"]}"')
print(f'HOMER_CPP="{t.get("homer_cpp", t["homer_bin"].replace("/bin", "/cpp"))}"')
print(f'SEACR_SCRIPT="{t["seacr_script"]}"')
print(f'ENV_CUTRUN="{cfg["conda_env"]}"')

print(f'PARAM_MAX_INSERT="{p.get("bowtie2_max_insert", 700)}"')
print(f'PARAM_MAPQ="{p.get("mapq_threshold", 30)}"')
print(f'PARAM_FRAG_MAX="{p.get("fragment_max_size", 1000)}"')
print(f'PARAM_TG_CORES="{p.get("trim_galore_cores", 4)}"')
print(f'PARAM_BW_BIN="{p.get("bigwig_bin_size", 10)}"')
print(f'PARAM_BW_CENTER="{p.get("bigwig_center_targets", "")}"')
print(f'PARAM_SEACR_MODES="{p.get("seacr_modes", "norm non")}"')
print(f'PARAM_SEACR_THRESHOLDS="{p.get("seacr_thresholds", "stringent")}"')
print(f'PARAM_MACS_NARROW="{p.get("macs3_narrow_targets", "")}"')
print(f'PARAM_MACS_BROAD="{p.get("macs3_broad_targets", "")}"')
print(f'PARAM_MIN_REP="{p.get("consensus_min_replicates", 2)}"')
print(f'PARAM_KMETSTAT="{p.get("kmetstat_targets", "")}"')
print(f'PARAM_MOTIF_TARGETS="{p.get("homer_motif_targets", "")}"')
print(f'PARAM_MOTIF_SIZE="{p.get("homer_motif_size", 200)}"')
print(f'PARAM_MOTIF_DENOVO="{str(p.get("homer_motif_denovo", True)).lower()}"')

print(f'CLEAN_TAR="{str(c.get("remove_tar_after_extract", False)).lower()}"')
PYEOF
)"

    # Derived output directories (relative to PROJECT)
    TRIM_DIR="$PROJECT/02_trimmed"
    ALIGN_SPECIES="$PROJECT/03_align_$SPEC_GEN"
    ALIGN_ECOLI="$PROJECT/04_align_ecoli"
    SPIKE_DIR="$PROJECT/05_spikein"
    BIGWIG_DIR="$PROJECT/07_bigwig"
    CPM_DIR="$PROJECT/07_bigwig_cpm"
    MACS3_DIR="$PROJECT/08_peaks_macs3"
    SEACR_DIR="$PROJECT/09_peaks_seacr"
    BEDGRAPH_DIR="$SEACR_DIR/bedgraph"
    CONSENSUS_DIR="$PROJECT/10_consensus"
    MOTIF_DIR="$PROJECT/11_motifs"

    LOG_SPECIES="$ALIGN_SPECIES/logs"
    STATS_SPECIES="$ALIGN_SPECIES/stats"
    LOG_ECOLI="$ALIGN_ECOLI/logs"
    LOG_TRIM="$TRIM_DIR/logs"

    NORM_TSV="$SPIKE_DIR/spikein_normalization.tsv"
    GENOME_SIZES="$ALIGN_SPECIES/${SPEC_GEN}.chrom.sizes"

    # Ignore ~/.local Python packages so the conda env's versions are used
    export PYTHONNOUSERSITE=1

    # Placeholder check (full path validation is in 01_preflight_check.sh)
    local ERRORS=0
    for VAR_NAME VAR_VAL in \
        "project_dir" "$PROJECT" \
        "bowtie2_index" "$BT2" \
        "bowtie2_index_ecoli" "$BT2_ECOLI"; do
        if [[ "$VAR_VAL" == *"/path/to/"* ]]; then
            echo "ERROR: $VAR_NAME is not configured in config.json (still contains placeholder path)"
            ERRORS=$((ERRORS + 1))
        fi
    done

    if [[ -n "$BLACKLIST" && ! -f "$BLACKLIST" ]]; then
        echo "ERROR: blacklist file not found: $BLACKLIST (set \"blacklist\": \"\" to run without one)"
        ERRORS=$((ERRORS + 1))
    fi

    if [[ $ERRORS -gt 0 ]]; then
        echo "Fix the above path(s) in config.json before running."
        exit 1
    fi
}

# Thread detection for Apple Silicon (P-cores only) or fallback
detect_threads() {
    if sysctl -n hw.perflevel0.logicalcpu &>/dev/null; then
        THREADS=$(sysctl -n hw.perflevel0.logicalcpu)
    elif command -v nproc &>/dev/null; then
        THREADS=$(nproc)
    else
        THREADS=$(sysctl -n hw.ncpu 2>/dev/null || echo 4)
    fi
}

# HOMER annotation of a peak BED file (needs HOMER on PATH and the HOMER genome installed).
# Writes <prefix>_anno.txt; HOMER needs unique peak IDs and a strand column, so a
# temporary 6-column copy is annotated and then removed.
annotate_peaks() {   # <peaks.bed> <output prefix>
    local BED="$1" PREFIX="$2"
    if [[ ! -s "$BED" ]]; then echo "  Empty, not annotated: ${BED:t}"; return 0; fi
    if [[ -s "${PREFIX}_anno.txt" ]]; then echo "  Exists, skipping: ${PREFIX:t}_anno.txt"; return 0; fi
    awk -v p="${PREFIX:t}" 'BEGIN{OFS="\t"} {print $1, $2, $3, p"_"NR, ".", "+"}' "$BED" > "${PREFIX}.homer.tmp.bed"
    annotatePeaks.pl "${PREFIX}.homer.tmp.bed" "$SPEC_GEN" > "${PREFIX}_anno.txt.tmp"
    mv "${PREFIX}_anno.txt.tmp" "${PREFIX}_anno.txt"
    rm -f "${PREFIX}.homer.tmp.bed"
    echo "  Annotated: ${PREFIX:t}_anno.txt"
}
