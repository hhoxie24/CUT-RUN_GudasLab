#!/bin/zsh
set -eo pipefail

###############################################################################
# 01_preflight_check.sh
#
# Checks every path in config.json and the inputs before the pipeline is run:
# conda envs and their tools, genome indices, blacklist (and that its
# chromosome names match the genome index), inputs (FASTQ pairs or archives,
# and a control for every target sample), MACS3 narrow/broad assignment,
# HOMER (and its genome), SEACR, free disk space.
#
# Usage: zsh scripts/01_preflight_check.sh [config.json] 2>&1 | tee preflight.log
###############################################################################

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
REPO_DIR="${SCRIPT_DIR:h}"
source "$REPO_DIR/scripts/parse_config.sh"

PASS=0; FAIL=0; WARN=0
pass() { echo "  PASS: $1"; PASS=$((PASS + 1)); }
fail() { echo "  FAIL: $1"; FAIL=$((FAIL + 1)); }
warn() { echo "  WARN: $1"; WARN=$((WARN + 1)); }

echo "======================================="
echo " CUT&RUN Pipeline: Pre-flight Check"
echo " Date: $(date)"
echo "======================================="
echo

CONFIG_FILE="${1:-$REPO_DIR/config.json}"
load_config "$CONFIG_FILE"
echo " Config: $CONFIG_FILE"
echo " Project: $PROJECT   Assembly: $SPEC_GEN"
echo

# 1. Project folder
echo "--- 1. Project folder ---"
if [[ -d "$PROJECT" ]]; then
    pass "project_dir exists: $PROJECT"
    FREE_GB=$(df -k "$PROJECT" | awk 'NR==2 {printf "%d", $4 / 1048576}')
    pass "Free disk space: ${FREE_GB} GB"
else
    fail "project_dir not found: $PROJECT"
fi
echo

# 2. Conda environments and tools
echo "--- 2. Conda environment ---"
ENV_OK=1
if [[ -d "$ENV_CUTRUN" && -x "${ENV_CUTRUN%/envs/*}/bin/conda" ]]; then
    pass "Env exists: $ENV_CUTRUN"
    eval "$("${ENV_CUTRUN%/envs/*}/bin/conda" shell.zsh hook)"
    conda activate "$ENV_CUTRUN"
    for TOOL in bowtie2 bowtie2-inspect samtools bedtools picard java trim_galore macs3 multiqc bamCoverage Rscript; do
        command -v "$TOOL" &>/dev/null && pass "$TOOL" || fail "$TOOL not found in $ENV_CUTRUN"
    done
    conda deactivate
else
    fail "Env not found, or not inside <conda root>/envs/: $ENV_CUTRUN"
    ENV_OK=0
fi
echo

# 3. Genome indices
echo "--- 3. Bowtie2 indices ---"
for IDX_PREFIX in "$BT2" "$BT2_ECOLI"; do
    MISSING=0
    for EXT in .1.bt2 .2.bt2 .3.bt2 .4.bt2 .rev.1.bt2 .rev.2.bt2; do
        [[ -f "${IDX_PREFIX}${EXT}" || -f "${IDX_PREFIX}${EXT}l" ]] || MISSING=$((MISSING + 1))
    done
    [[ $MISSING -eq 0 ]] && pass "Bowtie2 index: $IDX_PREFIX" || fail "Bowtie2 index: $IDX_PREFIX ($MISSING of 6 files missing)"
done
echo

# 4. Blacklist
echo "--- 4. Blacklist ---"
if [[ -z "$BLACKLIST" ]]; then
    warn "No blacklist set; peaks will not be blacklist-filtered"
elif [[ ! -f "$BLACKLIST" ]]; then
    fail "Blacklist not found: $BLACKLIST"
else
    pass "Blacklist found: $BLACKLIST"
    if (( ENV_OK )); then
        conda activate "$ENV_CUTRUN"
        case "$BLACKLIST" in
            *.gz) BL_CHR=$(gzip -dc "$BLACKLIST" | awk 'NR==1 {print $1}') ;;
            *)    BL_CHR=$(awk 'NR==1 {print $1}' "$BLACKLIST") ;;
        esac
        IDX_CHR=$(bowtie2-inspect -n "$BT2" 2>/dev/null | cut -d' ' -f1 || true)
        if grep -qx "$BL_CHR" <<< "$IDX_CHR"; then
            pass "Blacklist chromosome names match the genome index (e.g. $BL_CHR)"
        else
            fail "Blacklist chromosome '$BL_CHR' not in genome index: check chromosome naming (chr1 vs 1) or assembly"
        fi
        conda deactivate
    fi
fi
echo

# 5. Inputs
echo "--- 5. Inputs ($INPUT_DIR) ---"
if [[ ! -d "$INPUT_DIR" ]]; then
    fail "input_dir not found: $INPUT_DIR"
else
    R1S=( "$INPUT_DIR"/*_R1_001.fastq.gz(N) )
    TARS=( "$INPUT_DIR"/*.(tar|tar.gz|tgz)(N) )
    if (( ${#R1S} == 0 && ${#TARS} > 0 )); then
        pass "${#TARS} archive(s) found; 03_align_spikein.sh will extract them (sample checks run after extraction)"
    elif (( ${#R1S} == 0 )); then
        fail "No *_R1_001.fastq.gz files or .tar archives found"
    else
        pass "Found ${#R1S} samples"
        TARGETS=()
        for R1 in "${R1S[@]}"; do
            SAMPLE=${${R1:t}%_R1_001.fastq.gz}
            [[ -f "$INPUT_DIR/${SAMPLE}_R2_001.fastq.gz" ]] || fail "Missing R2 for: $SAMPLE"
            GENO=$(echo "$SAMPLE" | cut -d'_' -f1)
            TARGET=$(echo "$SAMPLE" | cut -d'_' -f2)
            REP=$(echo "$SAMPLE" | cut -d'_' -f3)
            if [[ "$TARGET" != "$CONTROL" ]]; then
                TARGETS+=("$TARGET")
                CTRL=( "$INPUT_DIR"/${GENO}_${CONTROL}_${REP}(|_*)_R1_001.fastq.gz(N) )
                (( ${#CTRL} > 0 )) || warn "No ${GENO}_${CONTROL}_${REP} control for $SAMPLE (it will be skipped in peak calling)"
            fi
        done
        for TARGET in ${(u)TARGETS}; do
            if [[ " $PARAM_MACS_NARROW $PARAM_MACS_BROAD " == *" $TARGET "* ]]; then
                pass "MACS3 peak type set for $TARGET"
            else
                warn "$TARGET is in neither macs3_narrow_targets nor macs3_broad_targets (MACS3 will skip it)"
            fi
        done
    fi
fi
echo

# 6. HOMER
echo "--- 6. HOMER ---"
if [[ -f "$HOMER_BIN/annotatePeaks.pl" ]]; then
    pass "HOMER found: $HOMER_BIN"
    [[ -d "$HOMER_CPP" ]] || warn "homer_cpp folder not found: $HOMER_CPP"
    if [[ -d "${HOMER_BIN:h}/data/genomes/$SPEC_GEN" ]]; then
        pass "HOMER genome installed: $SPEC_GEN"
    else
        warn "HOMER genome $SPEC_GEN not found in ${HOMER_BIN:h}/data/genomes (install: perl ${HOMER_BIN:h}/configureHomer.pl -install $SPEC_GEN; needed for 06-07)"
    fi
else
    warn "HOMER not found at $HOMER_BIN (needed for 06-07)"
fi
echo

# 7. SEACR
echo "--- 7. SEACR ---"
if [[ -f "$SEACR_SCRIPT" ]]; then
    pass "SEACR script: $SEACR_SCRIPT"
    [[ -f "${SEACR_SCRIPT:h}/SEACR_1.3.R" ]] && pass "SEACR_1.3.R found next to it" || fail "SEACR_1.3.R not found in ${SEACR_SCRIPT:h}"
else
    fail "SEACR script not found: $SEACR_SCRIPT"
fi
echo

# 8. System resources
echo "--- 8. System resources ---"
detect_threads
pass "Threads: $THREADS"
RAM_BYTES=$(sysctl -n hw.memsize 2>/dev/null || echo 0)
[[ $RAM_BYTES -gt 0 ]] && pass "RAM: $((RAM_BYTES / 1073741824)) GB"
echo

# Summary
echo "==========================================="
echo " SUMMARY: PASS=$PASS  WARN=$WARN  FAIL=$FAIL"
echo "==========================================="
if [[ $FAIL -gt 0 ]]; then
    echo "  STATUS: BLOCKED — fix FAIL items before running the pipeline."
    exit 1
elif [[ $WARN -gt 0 ]]; then
    echo "  STATUS: READY with warnings."
else
    echo "  STATUS: READY — all checks passed."
fi
