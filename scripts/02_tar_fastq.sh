#!/bin/zsh
set -eo pipefail

###############################################################################
# 02_tar_fastq.sh
#
# Extracts FASTQ archives (.tar, .tar.gz, .tgz) in <project_dir>/<input_dir>
# into the same folder. FASTQs inside subfolders of an archive are moved up
# into <input_dir>. Run automatically by 03_align_spikein.sh when archives are
# present and no *_R1_001.fastq.gz files are; can also be run on its own.
#
# Archives are deleted after extraction only if
# "cleanup": {"remove_tar_after_extract": true} in config.json.
#
# Usage: zsh scripts/02_tar_fastq.sh [config.json]
###############################################################################

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
REPO_DIR="${SCRIPT_DIR:h}"
source "$REPO_DIR/scripts/parse_config.sh"

CONFIG_FILE="${1:-$REPO_DIR/config.json}"
load_config "$CONFIG_FILE"

PIPELINE_LOG="$PROJECT/02_tar_fastq_$(date +%Y%m%d_%H%M%S).log"

{
echo "======================================="
echo " 02_tar_fastq.sh"
echo " Date: $(date)"
echo " Input dir: $INPUT_DIR"
echo " Remove archives after extraction: $CLEAN_TAR"
echo "======================================="
echo

TARS=( "$INPUT_DIR"/*.(tar|tar.gz|tgz)(N) )
if (( ${#TARS} == 0 )); then
    echo "No .tar/.tar.gz/.tgz files in $INPUT_DIR; nothing to extract."
else
    for TAR in "${TARS[@]}"; do
        echo "Extracting ${TAR:t} → $INPUT_DIR"
        tar -xf "$TAR" -C "$INPUT_DIR"
    done

    # Move FASTQs out of any subfolders created by the archives, then remove empty subfolders
    find "$INPUT_DIR" -mindepth 2 -name '*.fastq.gz' -exec mv -n {} "$INPUT_DIR"/ \;
    find "$INPUT_DIR" -mindepth 1 -type d -empty -delete

    echo
    echo "FASTQ R1 files now in $INPUT_DIR: $(ls "$INPUT_DIR"/*_R1_001.fastq.gz 2>/dev/null | wc -l | tr -d ' ')"

    if [[ "$CLEAN_TAR" == "true" ]]; then
        echo "Removing archives: ${TARS:t}"
        rm -f "${TARS[@]}"
    fi
fi

echo "=== 02_tar_fastq.sh COMPLETE ==="

} 2>&1 | tee "$PIPELINE_LOG"
