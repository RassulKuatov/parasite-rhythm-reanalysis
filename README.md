# Reanalysis of parasite time-course transcriptomes

Code and result tables for a reanalysis of published *Plasmodium* time-course
transcriptomes. The comparison of two lists of rhythmic genes is replaced by a
direct test of differential rhythmicity, and the dependence of the result on the
detection settings, the amplitude cutoff and the design is measured.

Repository: https://github.com/RassulKuatov/parasite-rhythm-reanalysis

Archived at Zenodo: https://doi.org/10.5281/zenodo.25701559

Preprint: https://doi.org/10.5281/zenodo.25703543

Author: Rassul Kuatov, independent researcher, Astana, Kazakhstan.
ORCID [0009-0004-2879-5316](https://orcid.org/0009-0004-2879-5316)

## What this repository reproduces

Every number and every panel in the paper. The inputs are the count and RPKM
tables deposited in NCBI GEO, plus one supplementary spreadsheet from a journal
(*T. brucei*, script 12). No raw reads are needed.

Script 10 compares every number quoted in the paper with the result tables and
prints `ALL NUMBERS MATCH` when they agree.

## Layout

```
code/        the scripts; run each one from inside this folder
data/        the downloaded input files (not stored here, see below)
metadata/    GSE145855_samples.csv, the sample table for GSE145855
results/     tables written by the scripts (the ones used in the paper are included)
figures/     figure1.png and figure1.pdf
```

Paths are relative, so run every script with `code/` as the working directory,
for example `cd code && Rscript 01_subudhi_matched.R`. In a notebook such as Google
Colab, create the same folders and set the working directory to `code/` first
(`setwd("code")` in R, `%cd code` in Python).

## Input data

Download these into `data/`. They are not stored here, because they already have
a permanent home.

| File | Source | Used by |
| --- | --- | --- |
| `GSE132625_Matched_mismatched_count.txt` | [GSE132625](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132625) | 00, 00b, 01, 04, 05, 07, 11 |
| `GSE132643_Pchabaudi_wild_sr10ko.counts.txt` | [GSE132643](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132643) | 02 |
| `GSE145855_PChabaudi_Ferreira_RPKM_All_203Samples.txt` | [GSE145855](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE145855) | 03, 05, 08 |
| `GSE284425_PB_1_RPKM.txt`, `GSE284425_PB_2_RPKM.txt` | [GSE284425](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE284425) | 09 |
| `41564_2017_BFnmicrobiol201732_MOESM9_ESM.xlsx` | supplementary table of Rijo-Ferreira et al. 2017, [Nat Microbiol 2:17032](https://doi.org/10.1038/nmicrobiol.2017.32), downloaded from the journal | 12 |

GSE132625 and GSE132643 are subseries of GSE132647.

`metadata/GSE145855_samples.csv` is included here rather than downloaded. It maps
each of the 203 sample columns to its sampling time, host genotype, light
condition and feeding regime, parsed from the GEO series matrix and the sample
titles.

## Order to run

| Script | What it does | Writes or prints | Used for |
| --- | --- | --- | --- |
| `00_metacycle_reproduction.R` | the detection rule of the original study (JTK_CYCLE and ARSER must both call a gene rhythmic), then the comparison of the two lists | `results/metacycle_rhythmic.csv` | Figure 1A, first bar (48.8%) |
| `00b_metacycle_sensitivity.R` | the same comparison under four detection settings: two normalisations, period fixed at 24 h or free in a 21 to 27 h window | `results/metacycle_sensitivity.csv` | range of the first bar, 47% to 55% |
| `01_subudhi_matched.R` | differential rhythmicity, matched against mismatched host | `results/subudhi_matched_result.csv` | Figure 1A third bar (7%), Figure 1C, phase and amplitude shift |
| `02_subudhi_sr10ko.R` | reference contrast with identical sampling: wild type against SR10 knockout | `results/subudhi_sr10ko_result.csv` | Figure 1C |
| `03_rijoferreira.R` | three host manipulations, and the resampling control | `results/rf_arrhythmic.csv`, `rf_longperiod.csv`, `rf_feeding.csv`, `rf_resampling.csv` | Figure 1B, Results |
| `04_thresholds.R` | the comparison of script 01 across false discovery rates and amplitude cutoffs | `results/threshold_sensitivity.csv` | Results |
| `05_power.R` | effect size detectable at 80% power for each design | `results/power_table.csv` | Figure 1D |
| `06_figure1.py` | builds Figure 1 from the tables | `figures/figure1.png`, `figures/figure1.pdf` | Figure 1 |
| `07_cosinor_ladder.py` | single-cosinor list comparison | printed | Figure 1A second bar (28.7%) |
| `08_periodogram.py` | free-running period of each group in GSE145855 | printed | Results |
| `09_bento.R` | *P. berghei* light-dark against constant darkness (GSE284425) | `results/bento_result.csv`, printed | Results |
| `10_check_numbers.py` | compares every number in the paper with the tables | printed | check |
| `11_phase_check.py` | phase shift from an independent cosinor fit, compared with script 01 | printed | check |
| `12_tbrucei_overlap.py` | overlap of the published lists of rhythmic genes for *T. brucei* | printed | Results |

Run 00 to 05, 09 and 00b before 06 and 10. Scripts 07, 08 and 12 are independent.
Script 11 needs the table written by script 01.

Time on two CPU cores: scripts 00 and 00b take about 7 minutes per setting (ARSER
is the slow step), 00b about 30 minutes in all; the others take under a minute
each. To run only some settings of 00b, give their numbers on the command line,
for example `Rscript 00b_metacycle_sensitivity.R 3 4`.

## Four things worth knowing before reading the code

**Nominal time comes from the rank of the sampling occasion.** In GSE132625 and
GSE132643 the real sampling times are not exact multiples of the nominal
interval. Rounding them collapses two distinct occasions into one, which leaves
10 time points instead of 11 and makes `meta2d` return nothing at all. Scripts 00
and 00b therefore derive nominal time from the rank of the occasion. For
`compareRhythms` the real sampling times are used.

**ARSER and JTK_CYCLE get differently shaped inputs.** ARSER returns nothing when
replicates are present, so it runs on replicate-averaged series, while JTK_CYCLE
runs on all samples.

**The amplitude cutoff defines the loss category.** In `compareRhythms` a gene
counts as rhythmic in a condition when its fitted amplitude exceeds
`amp_cutoff`, so the `loss` and `gain` categories are empty when the cutoff is 0.
That follows from the definition. Script 04 shows how the number of genes in
`loss` grows with the cutoff.

**`mod_sel` shares parameters within the `same` class.** For genes it classifies
as unchanged it fits one amplitude and one phase to both groups, so the phase
difference for those genes is exactly zero and the amplitude ratio exactly one by
construction. Phase statistics from `mod_sel` are therefore only meaningful over
`change` genes. The `voom` method used in scripts 01, 02 and 04 does not do
this.

Also note that `compareRhythms` reports phase in **radians**, not hours.

## Expected output

If everything ran correctly, these are the main lines.

```
00   rhythmic in matched 2820, in mismatched 1937, matched only 1376 (48.8%)
00b  rhythmic in matched / in mismatched / matched only (share lost):
     setting 1: 2820 / 1937 / 1376 (48.8%)     setting 2: 2487 / 1682 / 1371 (55.1%)
     setting 3: 2803 / 1998 / 1470 (52.4%)     setting 4: 3130 / 2233 / 1459 (46.6%)
01   same 617, change 3015, loss 264, gain 30; rhythmic in both 3550;
     median phase shift -5.33 h; median amplitude 2.08 -> 1.32 (ratio 0.64)
02   same 3797, change 350, loss 9, gain 1; rhythmic in both 3980;
     median phase shift -0.03 h; median amplitude 2.29 -> 1.80 (ratio 0.78)
03   arrhythmic : same 872, change 990, loss 1527, gain 2, arrhy 512
     long-period: same  98, change 3534, loss 274, gain 59, arrhy 548
     feeding    : same 4292, change 26, loss 74, gain 25, arrhy 286
     resampling : same median 27.9%, change 43.3%, loss 29.6%
04   at false discovery rate 0.05, loss is 0, 77, 264, 549, 882 genes at amplitude
     cutoffs 0, 0.25, 0.5, 0.75, 1.0
05   effect size r detectable at 80% power: matched 1.14, mismatched 1.04,
     wild type 0.60, arrhythmic 1.08, long-period 0.75, night-fed 0.93, spread-fed 0.96
07   matched 3284 rhythmic, matched only 943 (28.7%)
09   classified 2606 of 3584, unchanged 891 of 1054 (85%);
     cosinor lists at p < 0.05: different in 1001 of 1486 genes (67%); at FDR 0.05: none called rhythmic
10   ALL NUMBERS MATCH
11   median shift -5.31 h by the independent fit against -5.33 h from compareRhythms;
     the two agree to within 2 h for 86% of genes
12   1490 and 1092 genes, 247 shared, 2335 in the union
```

The `calcNormFactors has been renamed` and `voomLmFit is now recommended` messages
printed by recent versions of edgeR and limma are harmless.

## Software

R 4.3.3 and Python 3.13. The exact versions are in `SESSION_INFO.txt`.

R packages: `MetaCycle` 1.2.0, `compareRhythms` 1.5.3 (GitHub commit 4731362),
`limma` 4.1.5, `edgeR` 5.1.3, `CircaPower` 0.0.0.9000.

```r
install.packages(c("MetaCycle", "BiocManager", "remotes", "lme4"))
BiocManager::install(c("limma", "edgeR", "DESeq2", "SummarizedExperiment", "rain"))
remotes::install_github("bharathananth/compareRhythms")
remotes::install_github("circaPower/CircaPower")
```

`rain`, a dependency of `compareRhythms`, needs the GMP library. On Ubuntu or in
Google Colab, install it first:

```
apt-get update -qq && apt-get install -y -qq libgmp-dev
```

Python packages: `numpy`, `pandas`, `scipy`, `matplotlib`, and `openpyxl` for
script 12.

## Licence and citation

MIT. See `LICENSE`. To cite this repository, see `CITATION.cff`.
