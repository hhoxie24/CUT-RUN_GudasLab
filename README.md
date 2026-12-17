# CUT&RUN Analysis Pipeline

A modular pipeline for CUT&RUN (Cleavage Under Targets & Release Using Nuclease) data analysis. Developed for paired-end Illumina sequencing data, adaptable to several reference genomes (developed using mm10), and generally able to run on a laptop with ≥12GB RAM.

## Test Data in Mice

- **Assay**: CUT&RUN with E. coli K-12 MG1655 spike-in DNA
- **Targets**: H3K4me3, RXRa, IgG (negative control)
- **Genome**: GRCm38/mm10
- **Sequencing**: PE50, Illumina TruSeq adapters

Download the test data from the v0.1.0 release into your project's input folder:
```bash
mkdir -p <project_dir>/01_inputs
cd <project_dir>/01_inputs
for s in test_H3K4me3_1_S3_L001 test_H3K4me3_2_S4_L001 test_IgG_1_S1_L001 test_IgG_2_S2_L001 test_Rxra_1_S5_L001 test_Rxra_2_S6_L001; do
  for r in R1 R2; do
    curl -L -O https://github.com/hhoxie24/CUT-RUN_GudasLab/releases/download/v0.1.0/${s}_${r}_001.fastq.gz
  done
done
```

## Pipeline Overview

```
scripts/01_preflight_check.sh   Check every path in config.json, the conda env, inputs and sample pairing
scripts/02_tar_fastq.sh         Extract .tar FASTQ archives in 01_inputs (run automatically by 03)
scripts/03_align_spikein.sh     Trim → Align (genome + E. coli) → MarkDup → QC → MAPQ filter → Spike-in table
scripts/04_bw_bg.sh             Spike-in and CPM BigWigs, SEACR bedGraphs; then runs 05
scripts/05_peakcall.sh          SEACR and MACS3 peak calling (per replicate and pooled)
scripts/06_annotate.sh          HOMER annotation of every peak file
scripts/07_consensus.sh         Consensus peaks (found in at least 2 replicates) + annotation
scripts/08_motifs.sh            HOMER known and de novo motif analysis of the consensus peaks

scripts/Optional/04b_bw_dedup.sh            Deduplicated BigWigs for target samples
scripts/Optional/SNAP_KMetStat_counts.sh    EpiCypher K-MetStat panel barcode counts (histone specificity QC)
scripts/Optional/kmetstat_counts.R          Barcode counting, run by SNAP_KMetStat_counts.sh
scripts/parse_config.sh                     Helper sourced by every script (reads config.json)
```

## Setup

Tested on macOS on Apple Silicon. Commands are run through the Terminal app (zsh).

### Before you start: command-line tools

Setup uses `git`, `curl`, `perl`, `make` and a C/C++ compiler (HOMER compiles its tools when it installs). On a Mac, install Apple’s Xcode Command Line Tools first; they include `git`, `make` and the compiler:

```bash
xcode-select --install
```

Then check that each tool prints a version:

```bash
git --version
curl --version
perl -v
make --version
```

On Linux, install any that are missing with the system package manager (e.g. `sudo apt install git curl build-essential` on Ubuntu).

### 1. Get the pipeline

```bash
git clone https://github.com/hhoxie24/CUT-RUN_GudasLab.git
cd CUT-RUN_GudasLab
```

### 2. Install conda and create the environment

All command-line tools except HOMER and SEACR are installed in one conda environment, defined in `envs/cutrun.yml`.

If you do not have conda yet, install Miniforge (it includes `conda` and `mamba`):

```bash
curl -L -O "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh"
bash Miniforge3-$(uname)-$(uname -m).sh
```

If you already have Anaconda or Miniconda, use that instead. Then create the environment:

```bash
conda env create -f envs/cutrun.yml
conda env list
```

`conda env list` shows the environment’s full path (e.g. `/Users/<you>/miniforge3/envs/cutrun`). It goes in `config.json` as `conda_env`. You do not need to activate the environment yourself; each script activates it.

### 3. R

Nothing to install for the pipeline: R (`r-base`) is in the `cutrun` environment, and the scripts use it for Picard’s insert-size plots, SEACR and the K-MetStat script.

A separate R installation (from CRAN, https://cran.r-project.org) with RStudio is still worth having for downstream analysis and visualization. The pipeline does not use it.

### 4. Install HOMER and its genome

Install HOMER manually, following HOMER’s installation guide (http://homer.ucsd.edu/homer/introduction/install.html). The commands below are the short version for mm10.

HOMER’s installer downloads with `wget`, which macOS does not include; it is in the `cutrun` environment, so activate that first. The installer also compiles HOMER, which needs the Command Line Tools above.

```bash
conda activate cutrun
mkdir -p ~/Homer && cd ~/Homer
curl -O http://homer.ucsd.edu/homer/configureHomer.pl
perl configureHomer.pl -install homer
perl configureHomer.pl -install mm10 mouse-o mouse-p
conda deactivate
```

Install the genome, organism and promoter packages for your species (for human: `hg38 human-o human-p`). `perl configureHomer.pl -list` shows all packages; installed ones are marked `+`. The genome name must match `genome.assembly` in `config.json`. The commands above use mm10, the genome of the test data.

`~/Homer/bin` goes in `config.json` as `tools.homer_bin`.

### 5. Download SEACR

Both files are needed, in the same folder:

```bash
mkdir -p ~/SEACR && cd ~/SEACR
curl -L -O https://raw.githubusercontent.com/FredHutch/SEACR/master/SEACR_1.3.sh
curl -L -O https://raw.githubusercontent.com/FredHutch/SEACR/master/SEACR_1.3.R
```

`~/SEACR/SEACR_1.3.sh` (full path) goes in `config.json` as `tools.seacr_script`.

### 6. Reference genomes and blacklist

**Bowtie2 indices.** Illumina iGenomes (https://support.illumina.com/sequencing/sequencing\_software/igenome.html) has ready-made reference downloads, including:

- Mouse: *Mus musculus*, UCSC mm10
- Human: *Homo sapiens*, UCSC hg38
- Spike-in: *Escherichia coli* K-12 MG1655, NCBI 2001-10-15

Each download is a `.tar.gz` archive. After extracting, the bowtie2 index is in `Sequence/Bowtie2Index/`, and the index “prefix” for `config.json` is the path up to and including `genome` (e.g. `.../Escherichia_coli_K_12_MG1655/NCBI/2001-10-15/Sequence/Bowtie2Index/genome`, not a file name with `.1.bt2`).

**Blacklist.** Download the ENCODE blacklist for your assembly (e.g. `mm10-blacklist.v2.bed.gz`) from the `lists/` folder of https://github.com/Boyle-Lab/Blacklist. Its chromosome names must match the genome index (UCSC-style `chr1`); the preflight check tests this. Set `"blacklist": ""` to run without one.

### 7. Configure `config.json`

```bash
cp config.json.example config.json
```

Edit `config.json`. Main settings:

| Setting | Description |
| --- | --- |
| `project_dir` | Folder for inputs and all outputs (keep it outside the repository folder) |
| `input_dir` | Subfolder of `project_dir` holding the FASTQs or `.tar` archives (default `01_inputs`) |
| `genome.assembly` | `mm10` or `hg38`; used for HOMER and MACS3 |
| `genome.bowtie2_index`, `genome.bowtie2_index_ecoli` | Bowtie2 index prefixes (step 6) |
| `genome.blacklist` | Blacklist BED file, or `""` |
| `tools.homer_bin`, `tools.homer_cpp` | HOMER folders (step 4) |
| `tools.seacr_script` | Full path to `SEACR_1.3.sh` (step 5) |
| `conda_env` | Full path of the `cutrun` environment (step 2) |
| `parameters.bigwig_center_targets` | Targets whose BigWigs use fragment centers (transcription factors) |
| `parameters.seacr_modes`, `seacr_thresholds` | SEACR settings run for every target (`norm non`, `stringent relaxed`) |
| `parameters.macs3_narrow_targets`, `macs3_broad_targets` | MACS3 peak type per target; targets in neither list are skipped by MACS3 |
| `parameters.consensus_min_replicates` | Replicates a region must appear in to be a consensus peak (default 2) |
| `parameters.homer_motif_targets` | Targets for motif analysis (empty = all) |
| `parameters.homer_motif_size`, `homer_motif_denovo` | Motif region size (bp) and whether to run de novo motif finding |
| `parameters.kmetstat_targets` | Targets spiked with the K-MetStat panel (optional script) |
| `cleanup.remove_tar_after_extract` | Delete `.tar` archives after extraction (default `false`) |
| `samples.control` | Control target name (default `IgG`) |

### 8. Add your FASTQs

Put paired FASTQ files (or `.tar` archives of them) in `<project_dir>/01_inputs/`. Archives are extracted automatically when script 03 runs.

File names must follow `<group>_<target>_<replicate>_..._R1_001.fastq.gz` / `_R2_001.fastq.gz`:

```
01_inputs/
  WT_H3K4me3_1_S3_L001_R1_001.fastq.gz
  WT_H3K4me3_1_S3_L001_R2_001.fastq.gz
  WT_IgG_1_S1_L001_R1_001.fastq.gz
  WT_IgG_1_S1_L001_R2_001.fastq.gz
  ...
```

The first three `_`-separated fields are read as group ID, target and replicate. Each target sample is paired with the control of the same biological group and replicate (e.g. `WT_H3K4me3_1` with `WT_IgG_1`), since each replicate is one tissue prep split across antibodies. Group IDs and target names can’t contain `_`.

## Running the Pipeline

From the repository folder:

```bash
zsh scripts/01_preflight_check.sh
caffeinate -i zsh scripts/03_align_spikein.sh
caffeinate -i zsh scripts/04_bw_bg.sh
zsh scripts/06_annotate.sh
zsh scripts/07_consensus.sh
zsh scripts/08_motifs.sh
```

- Fix every `FAIL` from the preflight check before running the pipeline.
- `caffeinate -i` keeps the Mac awake during long steps.
- `04_bw_bg.sh` runs `05_peakcall.sh` when it finishes.
- **Stop after 03 and check QC**: 03 ends by printing each sample’s duplicate rate. Review these and `multiqc_report.html` in the project folder. Deduplicated BigWigs for target samples can then be made with `zsh scripts/Optional/04b_bw_dedup.sh`.
- Every script writes a time-stamped log to the project folder and skips outputs that already exist, so a script that stops part-way can be re-run. To redo a step with different settings, delete its output folder first.

Optional K-MetStat barcode QC (histone samples spiked with the panel):

```bash
zsh scripts/Optional/SNAP_KMetStat_counts.sh
```

## Output Structure

```
<project_dir>/
├── 01_inputs/                FASTQs (and archives)
├── 02_trimmed/               Trim Galore output, FastQC reports
├── 03_align_<assembly>/      BAMs: markdup, mapq30 (duplicates kept), mapq30.dedup
│   ├── logs/                 bowtie2 logs (used for the spike-in table)
│   └── stats/                samtools stats; Picard insert-size metrics and histogram PDFs
├── 04_align_ecoli/           E. coli spike-in BAMs and bowtie2 logs
├── 05_spikein/               spikein_counts_raw.tsv, spikein_normalization.tsv
├── 07_bigwig/                Spike-in-scaled BigWigs (dedup/: deduplicated)
├── 07_bigwig_cpm/            CPM BigWigs (dedup/: deduplicated)
├── 08_peaks_macs3/           MACS3 output; <sample>_peaks.bed (blacklist-filtered) and _anno.txt
├── 09_peaks_seacr/           SEACR peaks (.bed) and _anno.txt; bedgraph/ inputs
├── 10_consensus/             Consensus peaks (.bed, _anno.txt) and consensus_summary.tsv
├── 11_motifs/                HOMER motif results per consensus set
├── qc_kmetstat/              K-MetStat barcode counts (optional script)
├── multiqc_report.html       QC report (trimming, alignment, insert sizes)
└── *.log                     One log per script run
```

## Key Design Aspects

### Alignment (script 03)

`--end-to-end --very-sensitive --dovetail --no-mixed --no-discordant -I 10 -X 700`. After trimming, reads should not contain adapter sequence, so local alignment (soft-clipping) is not needed. `--dovetail` is needed for CUT&RUN because fragments shorter than the read length produce mates that extend past each other. The E. coli spike-in alignment uses --no-overlap --no-dovetail instead of --dovetail (Zheng, Ahmad & Henikoff 2020).

### Duplicates (scripts 03–05)

Duplicates are marked but kept. MNase cuts at preferred positions, so identical fragments are not necessarily PCR duplicates. Peaks are called on non-deduplicated BAMs for both targets and controls; comparing non-deduplicated targets against deduplicated controls would create apparent enrichment wherever duplicates differ. Deduplicated BigWigs are made by default for the controls and, optionally (script 04b), for targets.

### Spike-in normalization (script 03, step 2)

Scale factor S = 10,000 / (uniquely aligned E. coli read pairs); spike-in coverage = raw coverage × S (Zheng, Ahmad & Henikoff 2020). Spike-in factors are only comparable within a run in which the same amount of E. coli DNA was added to every reaction.

### SEACR (scripts 04–05)

Fragment bedGraphs are made with `bedtools bamtobed -bedpe` and `genomecov -bg` (fragments < `fragment_max_size`). SEACR is run in two modes, set in `config.json`: `norm` on unscaled bedGraphs (SEACR scales the control to the target itself), and `non` on spike-in-scaled bedGraphs (no further scaling). Each is run at the thresholds listed in `seacr_threshold``s``.`

### MACS3 (script 05)

Paired-end mode (`-f BAMPE`), all duplicates kept, narrow or broad per target as set in `config.json`, for each replicate and for replicates pooled (pooled targets against the pooled controls of the same replicates). Move failed replicates out of `03_align_<assembly>/` before pooling.

### Blacklist (scripts 04–05)

Fragments overlapping blacklisted regions are removed before the SEACR bedGraphs are built, because SEACR sets its threshold from signal across the whole genome. MACS3 uses a local control background, so its peaks are blacklist-filtered after calling (`<sample>_peaks.bed`).

### BigWigs (script 04)

`--extendReads` (full fragments) for all samples; `--centerReads` is added for the targets in `bigwig_center_targets` (transcription factors), for which the fragment center marks the binding site. Histone marks use full fragments.

### Consensus peaks (script 07)

For each target and each peak set (MACS3 per replicate, each SEACR mode/threshold), replicate peaks are merged with `bedtools merge` and a region is kept if peaks from at least `consensus_min_replicates` replicates overlap it. Overlapping peaks are joined, so a consensus region spans all of its overlapping replicate peaks. 07 also records  the % of that sample's fragments overlapping its peaks (FRiP).

### Motifs (script 08)

HOMER `findMotifsGenome.pl` on each consensus set, centered and resized to `homer_motif_size` bp, against HOMER’s GC-matched genomic background. MEME Suite (<https://meme-suite.org/meme/>) is also an excellent complementary resource with a web UI and command line tools. Note that inputs for MEME tools require fasta inputs instead of bed, which can be made with bedtools:&#32;

```bash
bedtools getfasta -fi reference.fa -bed regions.bed -fo output.fa
```

### K-MetStat barcode QC (optional)

`kmetstat_counts.R` reads each FASTQ once and counts exact matches to the 32 EpiCypher SNAP-CUTANA K-MetStat Panel barcodes in R1 and R2. Run it after 03. It writes per-barcode counts and two summaries. Per PTM (A + B barcodes, R1 + R2): % of all barcode reads in the sample (EpiCypher’s normalization for IgG) and % of the antibody’s own PTM (EpiCypher considers an antibody specific when every off-target PTM is under 20%). Per sample: barcode reads (R1 + R2) as % of uniquely aligned reads from 03 (two per aligned pair, as in EpiCypher’s analysis template) (EpiCypher’s target range is 1–10%). Script adapted from EpiCypher’s (<https://www.epicypher.com/wp-content/uploads/2025/05/SNAP-CUTANA_K-MetStat_Panel_ShellScript.sh_.zip>; B. Venters, updated 10/2021).

## Conda Environment

One environment, `envs/cutrun.yml`:

| Tool | Version |
| --- | --- |
| python | 3.12 |
| bowtie2 | 2.5.5 |
| samtools | 1.24 |
| bedtools | 2.31.1 |
| picard | 3.5.0 (with openjdk 17) |
| trim-galore | 2.7.0 |
| macs3 | 3.1.0 |
| multiqc | 1.35 |
| deeptools | 4.0.0 |
| r-base | 4.6.2 |
| wget | not pinned (used only to install HOMER) |

samtools is pinned to 1.24 because deeptools 4.0.0 requires htslib 1.24. Outside conda: HOMER, SEACR 1.3.

The scripts set `PYTHONNOUSERSITE=1`, so Python packages installed with `pip install --user` (in `~/.local`) cannot replace the environment’s versions (e.g. an older pysam used by deeptools).

## Platform Notes

Tested on macOS 15 on Apple Silicon (M4 Pro MacBook Pro). Scripts use the performance-core count on Apple Silicon (`sysctl hw.perflevel0.logicalcpu`) and fall back to `nproc` or `hw.ncpu` elsewhere. The pinned versions were solved for macOS on Apple Silicon; on other systems, loosen version pins in `envs/cutrun.yml` if the environment does not solve.

## Planned Additions

- Differential binding analysis (DiffBind, R)
- MEME suite motif tools
- Motif spacing analysis for nuclear receptor response elements

## Acknowledgements

Code refactoring, documentation and review were assisted by Claude Opus 5.5 (Anthropic). All analytical decisions, parameter choices and interpretation of results were made and verified by the author.

## References

**Method**

- Skene PJ, Henikoff S. An efficient targeted nuclease strategy for high-resolution mapping of DNA binding sites. eLife. 2017;6:e21856. https://doi.org/10.7554/eLife.21856
- Meers MP, Bryson TD, Henikoff JG, Henikoff S. Improved CUT&RUN chromatin profiling tools. eLife. 2019;8:e46314. https://doi.org/10.7554/eLife.46314
- Amemiya HM, Kundaje A, Boyle AP. The ENCODE Blacklist: identification of problematic regions of the genome. Sci Rep. 2019;9:9354. https://doi.org/10.1038/s41598-019-45839-z
- EpiCypher SNAP-CUTANA K-MetStat Panel, catalog no. 19-1002. https://www.epicypher.com/19-1002
- Zheng Y, Ahmad K, Henikoff S. CUT&Tag Data Processing and Analysis Tutorial. protocols.io. 2020. https://dx.doi.org/10.17504/protocols.io.bjk2kkye

**Software**

- Bowtie2: Langmead B, Salzberg SL. Fast gapped-read alignment with Bowtie 2. Nat Methods. 2012;9(4):357–359. https://doi.org/10.1038/nmeth.1923
- samtools: Danecek P, Bonfield JK, Liddle J, Marshall J, Ohan V, Pollard MO, Whitwham A, Keane T, McCarthy SA, Davies RM, Li H. Twelve years of SAMtools and BCFtools. GigaScience. 2021;10(2):giab008. https://doi.org/10.1093/gigascience/giab008
- bedtools: Quinlan AR, Hall IM. BEDTools: a flexible suite of utilities for comparing genomic features. Bioinformatics. 2010;26(6):841–842. https://doi.org/10.1093/bioinformatics/btq033
- deepTools: Ramírez F, Ryan DP, Grüning B, Bhardwaj V, Kilpert F, Richter AS, Heyne S, Dündar F, Manke T. deepTools2: a next generation web server for deep-sequencing data analysis. Nucleic Acids Res. 2016;44(W1):W160–W165. https://doi.org/10.1093/nar/gkw257
- MACS3: Doherty P, Hu Q, Zhuang Z, Zhang H, Penikalapati SC, Liu S, Liu T. MACS3: a peak-calling platform for bulk and single-cell regulatory genomics. Genomics Proteomics Bioinformatics. 2026:qzag097. https://doi.org/10.1093/gpbjnl/qzag097
- SEACR: Meers MP, Tenenbaum D, Henikoff S. Peak calling by Sparse Enrichment Analysis for CUT&RUN chromatin profiling. Epigenetics Chromatin. 2019;12:42. https://doi.org/10.1186/s13072-019-0287-4
- HOMER: Heinz S, Benner C, Spann N, Bertolino E, Lin YC, Laslo P, Cheng JX, Murre C, Singh H, Glass CK. Simple combinations of lineage-determining transcription factors prime cis-regulatory elements required for macrophage and B cell identities. Mol Cell. 2010;38(4):576–589. https://doi.org/10.1016/j.molcel.2010.05.004
- Picard: Picard toolkit. Broad Institute; 2019. GitHub repository: https://broadinstitute.github.io/picard/ (RRID:SCR\_006525)
- Trim Galore: Krueger F. Trim Galore! Consistent adapter and quality trimming for FASTQ files. https://github.com/FelixKrueger/TrimGalore. https://doi.org/10.5281/zenodo.5127898
- MultiQC: Ewels P, Magnusson M, Lundin S, Käller M. MultiQC: summarize analysis results for multiple tools and samples in a single report. Bioinformatics. 2016;32(19):3047–3048. https://doi.org/10.1093/bioinformatics/btw354
- R: R Core Team. R: A Language and Environment for Statistical Computing. R Foundation for Statistical Computing, Vienna, Austria. Run `citation()` in R for the reference matching your version.

Tool documentation:&#32;

ENCODE Blacklist (https://github.com/Boyle-Lab/Blacklist).

## License

MIT (code only; see `LICENSE`).
