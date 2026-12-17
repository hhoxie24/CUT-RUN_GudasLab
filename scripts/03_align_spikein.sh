#!/bin/zsh
set -eo pipefail

###############################################################################
# 03_align_spikein.sh
#
# CUT&RUN pipeline: Trim → <assembly> alignment → MarkDup → QC → MAPQ filter → E. coli spike-in
#
# Produces (per sample):
#   - markdup BAM:      03_align_<assembly>/<SAMPLE>.<assembly>.markdup.bam
#   - MAPQ30 w/ dups:   03_align_<assembly>/<SAMPLE>.<assembly>.mapq30.bam
#   - MAPQ30 deduped:   03_align_<assembly>/<SAMPLE>.<assembly>.mapq30.dedup.bam
#   - E. coli BAM:      04_align_ecoli/<SAMPLE>.ecoli.sorted.bam
#   - Spike-in table:   05_spikein/spikein_normalization.tsv
#   - Stats:            03_align_<assembly>/stats/ (samtools stats; Picard insert-size metrics and histogram PDF)
#
# If <input_dir> holds .tar archives and no *_R1_001.fastq.gz files,
# 02_tar_fastq.sh is run first to extract them.
# Ends with per-sample duplicate rates: check these and multiqc_report.html
# before deciding whether to run scripts/Optional/04b_bw_dedup.sh.
#
# Usage: zsh scripts/03_align_spikein.sh [config.json]
# Requires: cutrun conda env (full path in config.json)
###############################################################################

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
REPO_DIR="${SCRIPT_DIR:h}"
source "$REPO_DIR/scripts/parse_config.sh"

CONFIG_FILE="${1:-$REPO_DIR/config.json}"
load_config "$CONFIG_FILE"

# Extract archives if the inputs have not been unpacked yet
TARS=( "$INPUT_DIR"/*.(tar|tar.gz|tgz)(N) )
R1S=( "$INPUT_DIR"/*_R1_001.fastq.gz(N) )
if (( ${#TARS} > 0 && ${#R1S} == 0 )); then
    zsh "$SCRIPT_DIR/02_tar_fastq.sh" "$CONFIG_FILE"
fi

# Activate the env by its full path, using the conda installation it belongs to
[[ -d "$ENV_CUTRUN" ]] || { echo "ERROR: conda env not found: $ENV_CUTRUN"; exit 1; }
eval "$("${ENV_CUTRUN%/envs/*}/bin/conda" shell.zsh hook)"
conda activate "$ENV_CUTRUN"

detect_threads

mkdir -p "$ALIGN_SPECIES" "$ALIGN_ECOLI" "$LOG_SPECIES" "$STATS_SPECIES" "$LOG_ECOLI" \
         "$SPIKE_DIR" "$TRIM_DIR" "$LOG_TRIM"

PIPELINE_LOG="$PROJECT/03_align_spikein_$(date +%Y%m%d_%H%M%S).log"

{
echo "======================================="
echo " 03_align_spikein.sh"
echo " Date: $(date)"
echo " Project: $PROJECT"
echo " Input dir: $INPUT_DIR"
echo " Trimmed dir: $TRIM_DIR"
echo " $SPEC_GEN index: $BT2"
echo " E. coli index: $BT2_ECOLI"
echo " Rscript: $(command -v Rscript)"
echo " Using $THREADS threads"
echo "======================================="
echo

###############################################################################
# STEP 1: Trim, Align, Mark Duplicates, QC, Filter
###############################################################################
cd "$INPUT_DIR"

for R1 in *_R1_001.fastq.gz; do
    SAMPLE=${R1%_R1_001.fastq.gz}
    R2="${SAMPLE}_R2_001.fastq.gz"

    if [[ ! -f "$R2" ]]; then
        echo "WARNING: R2 missing for $SAMPLE, skipping."
        continue
    fi

    echo "==============================================="
    echo "Processing sample: $SAMPLE"
    echo "-----------------------------------------------"

    # Adapter trimming with Trim Galore
    TRIM_R1="$TRIM_DIR/${SAMPLE}_R1_001_val_1.fq.gz"
    TRIM_R2="$TRIM_DIR/${SAMPLE}_R2_001_val_2.fq.gz"

    if [[ -f "$TRIM_R1" && -f "$TRIM_R2" ]]; then
        echo "[Trim] Trimmed files exist for $SAMPLE, skipping trim step."
    else
        echo "[Trim] Running Trim Galore on $SAMPLE ..."
        trim_galore \
            --paired \
            --fastqc \
            --cores "$PARAM_TG_CORES" \
            --output_dir "$TRIM_DIR" \
            "$R1" "$R2" \
            2>&1 | tee "$LOG_TRIM/${SAMPLE}.trim_galore.log"
    fi

    # Reuse existing target genome assembly results; only missing samples aligned
    if [[ -f "$ALIGN_SPECIES/${SAMPLE}.$SPEC_GEN.mapq30.bam" ]]; then
        echo "[$SPEC_GEN] MAPQ30 BAM exists for $SAMPLE, skipping $SPEC_GEN steps."
    else
    # Align to target genome (end-to-end, dovetail for CUT&RUN short fragments)
    echo "[$SPEC_GEN] Aligning $SAMPLE ..."

    bowtie2 \
        --end-to-end --very-sensitive --dovetail \
        --no-mixed --no-discordant --phred33 -I 10 -X "$PARAM_MAX_INSERT" \
        -x "$BT2" \
        -1 "$TRIM_R1" \
        -2 "$TRIM_R2" \
        -p $THREADS \
        2> "$LOG_SPECIES/${SAMPLE}.$SPEC_GEN.bowtie2.log" \
    | samtools view -bS - \
    | samtools sort -@ $THREADS -o "$ALIGN_SPECIES/${SAMPLE}.$SPEC_GEN.sorted.bam" -

    # Mark duplicates (flag only, do not remove)
    echo "[$SPEC_GEN] Marking duplicates for $SAMPLE ..."

    samtools sort -n -@ $THREADS \
        -o "$ALIGN_SPECIES/${SAMPLE}.$SPEC_GEN.namesort.bam" \
        "$ALIGN_SPECIES/${SAMPLE}.$SPEC_GEN.sorted.bam"

    samtools fixmate -m -@ $THREADS \
        "$ALIGN_SPECIES/${SAMPLE}.$SPEC_GEN.namesort.bam" \
        "$ALIGN_SPECIES/${SAMPLE}.$SPEC_GEN.fixmate.bam"

    samtools sort -@ $THREADS \
        -o "$ALIGN_SPECIES/${SAMPLE}.$SPEC_GEN.coordsort.bam" \
        "$ALIGN_SPECIES/${SAMPLE}.$SPEC_GEN.fixmate.bam"

    MARKDUP="$ALIGN_SPECIES/${SAMPLE}.$SPEC_GEN.markdup.bam"
    samtools markdup -@ $THREADS \
        "$ALIGN_SPECIES/${SAMPLE}.$SPEC_GEN.coordsort.bam" "$MARKDUP"
    samtools index "$MARKDUP"

    # Cleanup intermediate BAMs
    rm -f "$ALIGN_SPECIES/${SAMPLE}.$SPEC_GEN.namesort.bam" \
          "$ALIGN_SPECIES/${SAMPLE}.$SPEC_GEN.fixmate.bam" \
          "$ALIGN_SPECIES/${SAMPLE}.$SPEC_GEN.coordsort.bam" \
          "$ALIGN_SPECIES/${SAMPLE}.$SPEC_GEN.sorted.bam"

    # QC: samtools stats + Picard insert size metrics
    samtools stats "$MARKDUP" > "$STATS_SPECIES/${SAMPLE}.$SPEC_GEN.stats"

    picard CollectInsertSizeMetrics \
          I="$MARKDUP" \
          O="$STATS_SPECIES/${SAMPLE}.insert_size_metrics.txt" \
          H="$STATS_SPECIES/${SAMPLE}.insert_size_histogram.pdf" \
          M=0.5 USE_JDK_DEFLATER=true USE_JDK_INFLATER=true \
    || {
        echo "WARNING: Picard histogram PDF failed for $SAMPLE (Picard uses Rscript from the cutrun env)."
        echo "         Metrics .txt was still written."
        if [[ ! -s "$STATS_SPECIES/${SAMPLE}.insert_size_metrics.txt" ]]; then
            picard CollectInsertSizeMetrics \
                  I="$MARKDUP" \
                  O="$STATS_SPECIES/${SAMPLE}.insert_size_metrics.txt" \
                  H=/dev/null \
                  M=0.5 USE_JDK_DEFLATER=true USE_JDK_INFLATER=true \
            || echo "ERROR: Picard metrics collection also failed for $SAMPLE."
        fi
    }

    # MAPQ-filtered output BAMs
    echo "[$SPEC_GEN] Creating MAPQ>=$PARAM_MAPQ BAMs for $SAMPLE ..."

    MAPQ30_BAM="$ALIGN_SPECIES/${SAMPLE}.$SPEC_GEN.mapq30.bam"
    MAPQ30_DEDUP_BAM="$ALIGN_SPECIES/${SAMPLE}.$SPEC_GEN.mapq30.dedup.bam"

    # Retain duplicates (target sample peak calling)
    samtools view -b -q "$PARAM_MAPQ" -f 2 "$MARKDUP" > "$MAPQ30_BAM"
    samtools index "$MAPQ30_BAM"

    # Remove duplicates (deduplicated BigWigs: IgG in 04, targets in Optional/04b; not used for peak calling)
    samtools view -b -q "$PARAM_MAPQ" -f 2 -F 1024 "$MARKDUP" > "$MAPQ30_DEDUP_BAM"
    samtools index "$MAPQ30_DEDUP_BAM"
    fi
    
    # E. coli spike-in alignment
    if [[ -f "$ALIGN_ECOLI/${SAMPLE}.ecoli.sorted.bam.bai" ]]; then
        echo "[Ecoli] BAM exists for $SAMPLE, skipping E. coli alignment."
    else
    bowtie2 \
        --end-to-end --very-sensitive --dovetail \
        --no-mixed --no-discordant --phred33 -I 10 -X "$PARAM_MAX_INSERT" \
        -x "$BT2_ECOLI" \
        -1 "$TRIM_R1" \
        -2 "$TRIM_R2" \
        -p $THREADS \
        2> "$LOG_ECOLI/${SAMPLE}.ecoli.bowtie2.log" \
    | samtools view -bS - \
    | samtools sort -@ $THREADS -o "$ALIGN_ECOLI/${SAMPLE}.ecoli.sorted.bam" -

    samtools index "$ALIGN_ECOLI/${SAMPLE}.ecoli.sorted.bam"
    fi
    
done

echo "All samples aligned, duplicates marked, MAPQ>=$PARAM_MAPQ BAMs created."
echo

###############################################################################
# STEP 2: Spike-in normalization table
###############################################################################
RAW_TSV="$SPIKE_DIR/spikein_counts_raw.tsv"

echo "sample	target_unique	ecoli_unique" > "$RAW_TSV"

for SPEC_LOG in "$LOG_SPECIES"/*.$SPEC_GEN.bowtie2.log; do
    SAMPLE_BASENAME=$(basename "$SPEC_LOG" .$SPEC_GEN.bowtie2.log)
    ECLOG="$LOG_ECOLI/${SAMPLE_BASENAME}.ecoli.bowtie2.log"

    if [[ ! -f "$ECLOG" ]]; then
        echo "WARNING: No E. coli log for $SAMPLE_BASENAME, skipping."
        continue
    fi

    SPEC_UNIQ=$(grep "aligned concordantly exactly 1 time" "$SPEC_LOG" | awk '{print $1}')
    ECOLI_UNIQ=$(grep "aligned concordantly exactly 1 time" "$ECLOG" | awk '{print $1}')

    if [[ -z "$SPEC_UNIQ" || -z "$ECOLI_UNIQ" ]]; then
        echo "WARNING: Could not parse unique counts for $SAMPLE_BASENAME, skipping."
        continue
    fi

    echo -e "${SAMPLE_BASENAME}\t${SPEC_UNIQ}\t${ECOLI_UNIQ}" >> "$RAW_TSV"
done

echo "Raw spike-in counts written to: $RAW_TSV"
echo "Computing spike fractions and scaleFactors..."

python3 - "$RAW_TSV" "$NORM_TSV" << 'EOF'
import sys

raw_path, out_path = sys.argv[1], sys.argv[2]

rows = []
with open(raw_path) as f:
    header = f.readline()
    for line in f:
        if not line.strip():
            continue
        sample, target, ecoli = line.strip().split("\t")
        target_u = int(target)
        ecoli_u = int(ecoli)
        spike_fraction = float(ecoli_u) / target_u if target_u > 0 else 0.0
        rows.append((sample, target_u, ecoli_u, spike_fraction))

if not rows:
    print("No rows found in spikein_counts_raw.tsv", file=sys.stderr)
    sys.exit(1)

# Spike-in calibration: S = C / E. coli reads, applied to raw coverage (cancels sequencing depth).
# C = smallest E. coli count, so that sample keeps S = 1.0.
if any(r[2] == 0 for r in rows):
    print("ERROR: a sample has zero E. coli reads; cannot calibrate.", file=sys.stderr)
    sys.exit(1)

min_ecoli = min(r[2] for r in rows)

with open(out_path, "w") as out:
    out.write("sample\ttarget_unique\tecoli_unique\tspike_fraction\tscaleFactor\n")
    for sample, target_u, ecoli_u, frac in rows:
        sf = min_ecoli / ecoli_u
        out.write(f"{sample}\t{target_u}\t{ecoli_u}\t{frac:.6g}\t{sf:.6g}\n")
EOF

echo "Spike-in normalization table written to: $NORM_TSV"
echo

cd "$PROJECT"
multiqc -f .   # -f: overwrite the previous report on reruns
# MultiQC's Picard module writes empty placeholder files for Picard tools that were not run
if [[ -d "$PROJECT/multiqc_data" ]]; then
    find "$PROJECT/multiqc_data" -type f -empty -delete
fi

# Duplicate rates, to decide whether deduplicated target BigWigs are needed
echo
echo "Duplicate rate per sample (samtools stats on markdup BAM: reads duplicated / reads mapped):"
for ST in "$STATS_SPECIES"/*.$SPEC_GEN.stats(N); do
    awk -F'\t' -v s="${ST:t:r:r}" '$1=="SN" && $2=="reads mapped:" {m=$3} $1=="SN" && $2=="reads duplicated:" {d=$3}
        END {printf "  %-40s %5.1f%%\n", s, (m > 0 ? 100 * d / m : 0)}' "$ST"
done
echo
echo "Next steps:"
echo "  1. Review the duplicate rates above and $PROJECT/multiqc_report.html."
echo "  2. Run scripts/04_bw_bg.sh (BigWigs, bedGraphs, then peak calling)."
echo "  3. Optional: scripts/Optional/04b_bw_dedup.sh for deduplicated target BigWigs."
echo
echo "=== 03_align_spikein.sh COMPLETE ==="

} 2>&1 | tee "$PIPELINE_LOG"
