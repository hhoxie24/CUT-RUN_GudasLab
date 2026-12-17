#!/usr/bin/env Rscript
###############################################################################
# kmetstat_counts.R  (optional; run through SNAP_KMetStat_counts.sh)
#
# Counts EpiCypher SNAP-CUTANA K-MetStat Panel barcodes in paired-end FASTQs,
# for histone specificity QC. Each FASTQ is read once, in chunks; every read
# sequence is searched for each of the 32 barcodes (exact match, as given),
# in R1 and R2 separately.
#
# Barcode sequences and counting approach (exact matches in R1 and R2, since the
# barcoded side of the nucleosome can be ligated in either direction) adapted from
# EpiCypher's SNAP-CUTANA K-MetStat Panel shell script (B. Venters, EpiCypher Inc.,
# updated 29 Oct 2021).
#
# Usage: Rscript kmetstat_counts.R <input_dir> <output_dir> <aligned_counts.tsv> <target> [<target> ...]
#   Samples are the *_R1_001.fastq.gz files in <input_dir> whose target
#   (second "_" field of the name) is one of the listed targets.
#   <aligned_counts.tsv>: 05_spikein/spikein_counts_raw.tsv from 03_align_spikein.sh
#   (uniquely aligned read pairs per sample, from bowtie2); if it does not exist, that column is NA.
#
# Outputs (<output_dir>):
#   kmetstat_barcode_counts.tsv  sample, read, ptm, barcode_id, barcode_seq, count, total_reads
#   kmetstat_ptm_summary.tsv     sample, target, ptm, count (A + B barcodes, R1 + R2),
#                                pct_of_barcode_reads (of all K-MetStat barcode reads in the sample;
#                                  EpiCypher's normalization for IgG),
#                                pct_of_on_target (relative to the antibody's own PTM; NA when the
#                                  target is not a panel PTM, e.g. IgG). EpiCypher considers an
#                                  antibody specific when every off-target PTM is < 20%.
#   kmetstat_sample_summary.tsv  sample, target, barcode_reads (R1 + R2), unique_aligned_reads
#                                (2 x uniquely aligned pairs, so reads are compared with reads, as in
#                                EpiCypher's analysis template), pct_barcode_of_aligned
#                                (EpiCypher's target range: 1-10%)
###############################################################################

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) {
  stop("Usage: Rscript kmetstat_counts.R <input_dir> <output_dir> <aligned_counts.tsv> <target> [<target> ...]")
}
input_dir   <- args[1]
output_dir  <- args[2]
aligned_tsv <- args[3]
targets     <- args[-(1:3)]
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

barcodes <- data.frame(
  barcode_id = c("Unmod_A", "Unmod_B",
                 "H3K4me1_A", "H3K4me1_B", "H3K4me2_A", "H3K4me2_B", "H3K4me3_A", "H3K4me3_B",
                 "H3K9me1_A", "H3K9me1_B", "H3K9me2_A", "H3K9me2_B", "H3K9me3_A", "H3K9me3_B",
                 "H3K27me1_A", "H3K27me1_B", "H3K27me2_A", "H3K27me2_B", "H3K27me3_A", "H3K27me3_B",
                 "H3K36me1_A", "H3K36me1_B", "H3K36me2_A", "H3K36me2_B", "H3K36me3_A", "H3K36me3_B",
                 "H4K20me1_A", "H4K20me1_B", "H4K20me2_A", "H4K20me2_B", "H4K20me3_A", "H4K20me3_B"),
  barcode_seq = c("TTCGCGCGTAACGACGTACCGT", "CGCGATACGACCGCGTTACGCG",
                  "CGACGTTAACGCGTTTCGTACG", "CGCGACTATCGCGCGTAACGCG",
                  "CCGTACGTCGTGTCGAACGACG", "CGATACGCGTTGGTACGCGTAA",
                  "TAGTTCGCGACACCGTTCGTCG", "TCGACGCGTAAACGGTACGTCG",
                  "TTATCGCGTCGCGACGGACGTA", "CGATCGTACGATAGCGTACCGA",
                  "CGCATATCGCGTCGTACGACCG", "ACGTTCGACCGCGGTCGTACGA",
                  "ACGATTCGACGATCGTCGACGA", "CGATAGTCGCGTCGCACGATCG",
                  "CGCCGATTACGTGTCGCGCGTA", "ATCGTACCGCGCGTATCGGTCG",
                  "CGTTCGAACGTTCGTCGACGAT", "TCGCGATTACGATGTCGCGCGA",
                  "ACGCGAATCGTCGACGCGTATA", "CGCGATATCACTCGACGCGATA",
                  "CGCGAAATTCGTATACGCGTCG", "CGCGATCGGTATCGGTACGCGC",
                  "GTGATATCGCGTTAACGTCGCG", "TATCGCGCGAAACGACCGTTCG",
                  "CCGCGCGTAATGCGCGACGTTA", "CCGCGATACGACTCGTTCGTCG",
                  "GTCGCGAACTATCGTCGATTCG", "CCGCGCGTATAGTCCGAGCGTA",
                  "CGATACGCCGATCGATCGTCGG", "CCGCGCGATAAGACGCGTAACG",
                  "CGATTCGACGGTCGCGACCGTA", "TTTCGACGCGTCGATTCGGCGA"),
  stringsAsFactors = FALSE
)
barcodes$ptm <- sub("_[AB]$", "", barcodes$barcode_id)

# Count reads containing each barcode; reads the FASTQ once, 1 million reads at a time
count_barcodes <- function(fastq, chunk_lines = 4e6) {
  counts <- setNames(numeric(nrow(barcodes)), barcodes$barcode_id)
  total  <- 0
  con <- gzfile(fastq, "r")
  on.exit(close(con))
  repeat {
    lines <- readLines(con, n = chunk_lines)
    if (length(lines) < 4) break   # end of file (or a truncated final record)
    seqs  <- lines[seq(2, length(lines), by = 4)]   # sequence line of each FASTQ record
    total <- total + length(seqs)
    for (i in seq_len(nrow(barcodes))) {
      counts[i] <- counts[i] + sum(grepl(barcodes$barcode_seq[i], seqs, fixed = TRUE))
    }
  }
  list(counts = counts, total = total)
}

r1_files <- list.files(input_dir, pattern = "_R1_001\\.fastq\\.gz$", full.names = TRUE)
samples  <- sub("_R1_001\\.fastq\\.gz$", "", basename(r1_files))
sample_targets <- vapply(strsplit(samples, "_"), function(x) x[2], character(1))
keep <- sample_targets %in% targets

if (!any(keep)) stop("No samples in ", input_dir, " with target in: ", paste(targets, collapse = " "))

results <- list()
for (k in which(keep)) {
  for (read in c("R1", "R2")) {
    fastq <- file.path(input_dir, paste0(samples[k], "_", read, "_001.fastq.gz"))
    if (!file.exists(fastq)) {
      warning("Missing ", basename(fastq), "; skipped")
      next
    }
    message("Counting barcodes: ", basename(fastq))
    res <- count_barcodes(fastq)
    results[[length(results) + 1]] <- data.frame(
      sample = samples[k], read = read, ptm = barcodes$ptm,
      barcode_id = barcodes$barcode_id, barcode_seq = barcodes$barcode_seq,
      count = res$counts, total_reads = res$total,
      stringsAsFactors = FALSE
    )
  }
}
counts_df <- do.call(rbind, results)
write.table(counts_df, file.path(output_dir, "kmetstat_barcode_counts.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

target_of <- function(s) vapply(strsplit(s, "_"), function(x) x[2], character(1))

# Per sample and PTM: A + B barcodes, R1 + R2
summary_df <- aggregate(count ~ sample + ptm, data = counts_df, FUN = sum)
summary_df$target <- target_of(summary_df$sample)
summary_df$pct_of_barcode_reads <- round(
  100 * summary_df$count / ave(summary_df$count, summary_df$sample, FUN = sum), 2)
on_target_count <- summary_df$count[match(paste(summary_df$sample, summary_df$target),
                                          paste(summary_df$sample, summary_df$ptm))]
summary_df$pct_of_on_target <- ifelse(!is.na(on_target_count) & on_target_count > 0,
                                      round(100 * summary_df$count / on_target_count, 2), NA)
summary_df <- summary_df[order(summary_df$sample, -summary_df$count),
                         c("sample", "target", "ptm", "count", "pct_of_barcode_reads", "pct_of_on_target")]
write.table(summary_df, file.path(output_dir, "kmetstat_ptm_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

# Per sample: total barcode reads (R1 + R2) as % of uniquely aligned reads (2 per aligned pair)
sample_df <- aggregate(count ~ sample, data = counts_df, FUN = sum)
names(sample_df)[2] <- "barcode_reads"
sample_df$target <- target_of(sample_df$sample)
sample_df$unique_aligned_reads <- NA
if (file.exists(aligned_tsv)) {
  aligned <- read.delim(aligned_tsv, stringsAsFactors = FALSE)
  sample_df$unique_aligned_reads <- 2 * aligned$target_unique[match(sample_df$sample, aligned$sample)]
} else {
  warning("Aligned read counts not found (", aligned_tsv, "); run 03_align_spikein.sh first for that column")
}
sample_df$pct_barcode_of_aligned <- round(100 * sample_df$barcode_reads / sample_df$unique_aligned_reads, 2)
sample_df <- sample_df[, c("sample", "target", "barcode_reads", "unique_aligned_reads", "pct_barcode_of_aligned")]
write.table(sample_df, file.path(output_dir, "kmetstat_sample_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

message("Wrote ", file.path(output_dir, "kmetstat_barcode_counts.tsv"))
message("Wrote ", file.path(output_dir, "kmetstat_ptm_summary.tsv"))
message("Wrote ", file.path(output_dir, "kmetstat_sample_summary.tsv"))
