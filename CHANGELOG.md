# Changelog

Newest first. Each entry lists what changed, why, and whether earlier outputs need to be regenerated.

## [0.1.0] - unreleased

### Change
- Scripts moved to `scripts/` (optional scripts in `scripts/Optional/`), renumbered 01–08, version suffixes removed.
- One conda environment (`envs/cutrun.yml`, pinned versions) replaces the CNR and DEEPTOOLS environments and `00_setup_conda_envs.sh`. The environment is given by full path in `config.json` (`conda_env`), so any conda installation works.
- R (`r-base`) is in the conda environment and is used by Picard, SEACR and the K-MetStat script; no separate R install or config path. `wget` added for HOMER's installer. `cutadapt` removed: Trim Galore 2.x does not use it.
- Genome assembly is a setting (`genome.assembly`); `mm10` is no longer hard-coded.
- Inputs go in `01_inputs/` (FASTQs or `.tar` archives, extracted automatically by 03).
- Spike-in scale factor changed to C / E. coli reads (C = smallest E. coli count), from min(E. coli fraction) / E. coli fraction.
- SEACR runs `norm` (unscaled bedGraphs) and `non` (spike-in-scaled bedGraphs) at the thresholds set in `config.json`.
- MACS3 enabled: narrow or broad per target (`config.json`), per replicate and pooled.
- ENCODE blacklist filtering: before SEACR (fragments) and after MACS3 (peaks).
- BigWigs: `--centerReads` for the targets listed in `bigwig_center_targets`; deduplicated BigWigs for controls by default, for targets with `Optional/04b_bw_dedup.sh`.
- Each target is paired with the control of the same group and replicate (any group prefix, with or without `_S#_L###` in the name).
- Every peak file gets a `.bed` and a HOMER `_anno.txt` (06); replicate union and pairwise intersect steps replaced by consensus peaks found in at least 2 replicates (07); HOMER motif analysis of consensus peaks added (08).
- Preflight check tests every path in `config.json`, blacklist chromosome naming, sample pairing and MACS3 peak-type settings.
- Scripts skip outputs that already exist, so a stopped run can be restarted.
- Samtools stats and Picard insert-size outputs moved to `03_align_<assembly>/stats/`.
- K-MetStat barcode counting rewritten in R (`Optional/kmetstat_counts.R`): each FASTQ is read once instead of once per barcode; adds a per-PTM summary (% of barcode reads, % of on-target PTM) and a per-sample summary (barcode reads as % of uniquely aligned reads).

### Reason
Make the pipeline usable by other lab members on their own computers, correct the spike-in scale factor (the previous formula left sequencing depth in the scaled signal), and produce analysis-ready peak sets.

### Rerun required
Yes. Output folder names, spike-in scale factors, blacklist filtering and peak sets all changed; rerun from `03_align_spikein.sh`.
