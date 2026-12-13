# Pi-tracker

Protein-identity tracker (Pi-tracker/π-tracker) is a framework to trace the source and target characteristics of plasma proteins.

## Table of Contents

1. [Introduction](#1-introduction)
2. [Installation](#2-installation)
3. [Repository layout](#3-repository-layout)
4. [Quick tutorial](#4-quick-tutorial)
5. [Input formats](#5-input-formats)
6. [Parameters](#6-parameters)
7. [Expected output](#7-expected-output)
8. [Plotting results](#8-plotting-results)
9. [Combining PWAS and PWMR p-values (ACAT)](#9-combining-pwas-and-pwmr-p-values-acat)
10. [How it works](#10-how-it-works)
11. [Troubleshooting](#11-troubleshooting)
12. [Acknowledgements](#12-acknowledgements)
13. [Contact](#13-contact)

## 1. Introduction

Investigations of plasma proteins are emerging as a promising strategy for identifying biomarkers and druggable targets. However, challenges remain in tracking the source and molecular target of plasma proteins. Unravelling their tissue/cell-specific manifestations is critical for understanding disease etiology and guiding therapeutic development. Pi-tracker is a framework to trace the source and target characteristics of plasma proteins, which utilizes MR and PWAS by inferring the causal relationships between plasma proteins and other endophenotypes. It is developed and maintained by Yahui Wang at Zhuan Liao's Group.

In this tool, we:

- integrate MR and PWAS tools to trace the source and target characteristics of plasma proteins;
- utilize the `eQTL_to_TWAS` package to train eQTL weight models;
- enable parallel computation to train eQTL weight models / perform PWAS and colocalization analysis simultaneously for multiple genes;
- calculate an omnibus test P value using the aggregated Cauchy association test (ACAT-O);
- visualize the contribution of each source to plasma proteins across tissues/cell types.

## 2. Installation

Linux (tested on x86_64). The wrapper uses `system2()` to call `Rscript` and the GCTA binary, and expects a POSIX shell.

We recommend using mamba for installation:

```bash
mamba create -n Pi-tracker \
  r-coloc r::r-mad=0.8_2.1 dnachun::r-plink2r r-base r-optparse=1.7.3 \
  r-data.table=1.14.8 r-susieR=0.12.35 r-bigsnpr=1.12.2 r-remotes=2.4.2.1 \
  r-dplyr=1.1.3 r-fdrtool=1.2.17 r-rcolorbrewer=1.1_3 r-r.utils=2.12.2 \
  r-circlize bioconductor-complexheatmap
```

## 3. Repository layout

```text
.
├── Pi-tracker.R                       # the wrapper (single file, base R)
├── 1.LDref.txt                        # LD reference prefix (one chromosome)
├── 2.sources.txt                      # panel list (exposures)
├── 3.targets.txt                      # GWAS file list (outcomes)
├── eQTL-Catalogue_info.txt            # panel / target sample sizes
├── gtf/
│   └── Homo_sapiens.GRCh38.100.gtf.h.geneANNO   # 5-column gene annotation
├── weights/                           # FUSION weights (toy: 3 panels, chr12 gene)
│   ├── QTD000597.pos
│   ├── QTD000597/ENSG00000198178.RDat
│   └── ...
├── sources/                           # per-panel QTL summary stats for GSMR (toy)
├── LDref/chr12.{bed,bim,fam}          # toy EUR 1000G LD reference (chr12)
├── plots/
│   ├── plot_data.tsv                  # tidy PWAS/PWMR associations for plotting
│   └── plot_effects.R                 # unified chord and donut plotting script
├── ACAT_combine.R                     # combine PWAS and PWMR p-values (ACAT)
└── UKBPPP.CLEC4C.cis2Mb.plasma.input  # toy GWAS summary statistics
```

The bundled toy dataset is a single gene, **CLEC4C** (`ENSG00000198178`, chr12:7,729,415–7,751,605), three eQTL panels (`QTD000597`, `QTD000605`, `QTD000629`) and one GWAS file (`UKBPPP.CLEC4C.cis2Mb.plasma.input`, N = 46,663). It is small enough to run in a few seconds and is meant for smoke-testing an installation.

## 4. Quick tutorial

### Example

We identified the origin of 9 candidate plasma proteins using tissue eQTL from GTEx or TwinUK, and cell-type eQTL from OneK1K or Perez2022. These eQTL datasets were used as the exposures to perform MR by the GSMR method, and used as the input traits to build the PWAS prediction models by the `eQTL_to_TWAS` method. The pQTL data of plasma proteins from deCODE, UKB and OMICSCIENCE were used as the outcomes in MR or target traits in PWAS. Finally, we calculate an omnibus test P value using the aggregated Cauchy association test (ACAT-O) with MR and PWAS P values, which could possibly improve the power while still managing to control for type I error.

```bash
cd /path/to/pi-tracker

# 1. Make sure the Rscript used for FUSION has plink2R
export PATH=/path/to/conda/env/bin:$PATH   # env containing plink2R, optparse, data.table, coloc

# 2. Run both PWAS and GSMR for the toy gene
Rscript Pi-tracker.R \
  --mode both \
  --gene CLEC4C \
  --targetN 46663 \
  --outdir ./out \
  --fusion_script /path/to/FUSION.assoc_test.edit.R \
  --gcta /path/to/gcta-1.94.1
```

All other arguments fall back to the bundled toy files, so the command above is equivalent to spelling everything out:

```bash
Rscript Pi-tracker.R \
  --mode both \
  --gene CLEC4C \
  --targetN 46663 \
  --weight_dir ./weights \
  --outdir ./out \
  --gtf ./gtf/Homo_sapiens.GRCh38.100.gtf.h.geneANNO \
  --info eQTL-Catalogue_info.txt \
  --sources 2.sources.txt \
  --targets 3.targets.txt \
  --ldref 1.LDref.txt \
  --fusion_script /path/to/FUSION.assoc_test.edit.R \
  --gcta /path/to/gcta-1.94.1 \
  --gsmr_thread_num 10
```

Notes on the example:

- `--targetN 46663` is required here because `eQTL-Catalogue_info.txt` has no row whose first column equals the GWAS file name. If the info table does contain such a row, `--targetN` can be omitted.
- `--sourceN` is not needed because the info table supplies per-panel N (column 7).
- Use `--mode pwas` to run only FUSION, or `--mode gsmr` to run only GCTA (the latter needs no GTF and no weights).

Help:

```bash
Rscript Pi-tracker.R --help
```

## 5. Input formats

All files are tab-separated unless stated otherwise.

### 5.1 Gene annotation (`--gtf`)

Required, 5 columns, no header:

```text
CHROM  GeneStart  GeneEnd  TargetID         GeneName
12     7729415    7751605  ENSG00000198178  CLEC4C
```

- Column 1 = chromosome; column 4 = Ensembl ID; column 5 = gene symbol.
- `--geneNameType symbol` (default) matches `--gene` against column 5; `--geneNameType ensembl` (alias `ensg`) matches column 4.
- The chromosome is taken from column 1 unless `--chr` is given.

### 5.2 LD reference prefix (`--ldref`)

Required. Example:

```text
./LDref/chr12
```

- Only the **first line** is read.
- Trailing digits are stripped before the value is passed to FUSION as `--ref_ld_chr`, so `./LDref/chr12` becomes `./LDref/chr` and FUSION appends the chromosome itself (`./LDref/chr12.bed|bim|fam` must exist).
- Consequence: **all panels and GWAS files in one run must be on the same chromosome as the LD reference.**

### 5.3 Panel list (`--sources`)

Required. Example:

```text
QTD000597	./sources/CLEC4C.QTD000597.eqtl.gsmr.txt
```

- Column 1 = panel ID, used as the `PANEL` key in `weights/<panel>.pos`, in `eQTL-Catalogue_info.txt`, and as the GSMR **exposure** name.
- Column 2 = per-panel QTL summary statistics for GSMR.
- Every listed panel is attempted; a panel is skipped (with a message) if the gene is not present in `weights/<panel>.pos`.

### 5.4 GWAS list (`--targets`)

Required. Example:

```text
UKBPPP.CLEC4C	UKBPPP.CLEC4C.cis2Mb.plasma.input
```

- Column 1 = label, used by GSMR as the **outcome** name.
- Column 2 = path to the GWAS summary statistics (the same file is used by PWAS and GSMR).
- If a file is missing, it is skipped with a warning.

### 5.5 Sample-size table (`--info`)

Optional; a toy file is bundled. This is an eQTL Catalogue-style table with header; column 1 is the panel or GWAS file name and column 7 is the sample size:

```text
Phenotype  study_label  sample_group  tissue_id  tissue_label  condition_label  SampleSize  quant_method
QTD000597  Perez_2022   B             CL_0000236 B cell        naive            191         ge
```

- Per-panel N is read from column 7 and written to the `PANELN` file.
- Target N is read from column 7 by matching `basename(<gwas file>)`.
- If the file is absent (or `--info ""`), `--sourceN` and `--targetN` must be given.

### 5.6 FUSION weights (`--weight_dir`)

Required for PWAS. Example layout:

```text
weights/
├── QTD000597.pos                      # one list file per panel
├── QTD000605.pos
├── QTD000629.pos
├── QTD000597/ENSG00000198178.RDat     # weight RDat, one per gene
├── QTD000605/ENSG00000198178.RDat
└── QTD000629/ENSG00000198178.RDat
```

`<panel>.pos` (header required, FUSION format):

```text
PANEL      WGT                  ID                CHR  P0       P1       N
QTD000597  ENSG00000198178.RDat ENSG00000198178   12   7729415  7751605  191
```

The gene check is a word-boundary match of the Ensembl ID against the whole `.pos` file, so panels that do not profile the gene are skipped cleanly.

### 5.7 GWAS summary statistics

Example:

```text
SNP            A1  A2  freq         b       se       p        N
rs575273892    C   CA  0.0077341    -0.0295  0.04048  0.46616  46663
```

Required: `SNP`, `A1`, `A2`, `b`, `se` (`freq`, `p`, `N` recommended). A pre-existing `Z` column is dropped and recomputed as `b / se`.

## 6. Parameters

| Parameter | Default | Description |
| --- | --- | --- |
| `--mode` | `both` | `both`, `pwas` or `gsmr`. Selects which analyses run. |
| `--gene` | — (required) | Gene symbol or Ensembl ID depending on `--geneNameType`. Also used as the output sub-directory name and GSMR prefix. |
| `--geneNameType` | `symbol` | `symbol` matches GTF column 5; `ensembl`/`ensg` matches column 4. |
| `--chr` | from GTF | Chromosome. Overrides the chromosome derived from GTF column 1. |
| `--targetN` | from `--info` | GWAS sample size, passed to FUSION as `--GWASN`. Required for PWAS if the info table has no matching row. |
| `--sourceN` | from `--info` | QTL sample size used for every panel in `PANELN` when `--info` is unavailable. |
| `--weight_dir` | `./weights` | Directory containing `<panel>.pos` and `<panel>/<ENSG>.RDat`. |
| `--outdir` | `.` | Output directory (created if missing). |
| `--gtf` | `./gtf/Homo_sapiens.GRCh38.100.gtf.h.geneANNO` | 5-column gene annotation. |
| `--info` | `eQTL-Catalogue_info.txt` | Sample-size table; column 1 = name, column 7 = N. |
| `--sources` | `2.sources.txt` | Panel list (exposures). |
| `--targets` | `3.targets.txt` | GWAS file list (outcomes). |
| `--ldref` | `1.LDref.txt` | File whose first line is the per-chromosome PLINK prefix. |
| `--fusion_script` | `FUSION.assoc_test.edit.R` | Path to the FUSION association test script. |
| `--gcta` | `gcta-1.94.1` | GCTA executable (name on `PATH` or absolute path). |
| `--source_suffix` | `.onek1k` | Suffix appended to `<outdir>/<gene>` to form the GSMR output prefix. |
| `--gsmr_direction` | `0` | GCTA `--gsmr-direction`. |
| `--gsmr_effect_plot` | `TRUE` | Adds GCTA `--effect-plot` (writes `<prefix>.eff_plot.gz`). |
| `--gsmr_snp_min` | `2` | GCTA `--gsmr-snp-min`. |
| `--gsmr_heidi_thresh` | `0.05` | GCTA `--heidi-thresh`. |
| `--gsmr_gwas_thresh` | `0.01` | GCTA `--gwas-thresh`. |
| `--gsmr_clump_r2` | `0.05` | GCTA `--clump-r2`. |
| `--gsmr_thread_num` | `10` | GCTA `--thread-num`. |
| `--gsmr_diff_freq` | `1` | GCTA `--diff-freq`. |
| `--gsmr_maf` | `0.005` | GCTA `--maf`. |

FUSION is always called with `--coloc_P 0.01`.

## 7. Expected output

For the quick-start command above (`--gene CLEC4C --outdir ./out`):

```text
out/
├── CLEC4C/                                                   # PWAS results, one file per panel × GWAS
│   ├── QTD000597.UKBPPP.CLEC4C.cis2Mb.plasma.chr12.out
│   ├── QTD000605.UKBPPP.CLEC4C.cis2Mb.plasma.chr12.out
│   └── QTD000629.UKBPPP.CLEC4C.cis2Mb.plasma.chr12.out
├── tmp/CLEC4C/
│   ├── paneln.txt                                            # PANEL / N passed to FUSION
│   └── UKBPPP.CLEC4C.cis2Mb.plasma.input                     # GWAS copy with recomputed Z
├── CLEC4C.onek1k.gsmr                                        # GSMR estimates
├── CLEC4C.onek1k.log                                         # GCTA log
├── CLEC4C.onek1k.badsnps                                     # SNPs dropped by GSMR allele/frequency QC
├── CLEC4C.onek1k.pleio_snps                                  # SNPs removed by HEIDI-outlier
└── CLEC4C.onek1k.eff_plot.gz                                 # data for GSMR effect plots
```

PWAS file naming: `<panel>.<GWAS basename without its last extension>.chr<chr>.out` → `QTD000597.UKBPPP.CLEC4C.cis2Mb.plasma.chr12.out`.

The `<gene>` sub-directory is named with the literal `--gene` value, so running with `--gene ENSG00000198178` produces `out/ENSG00000198178/...` instead of `out/CLEC4C/...`.

These files are also the inputs of `ACAT_combine.R`, which merges the `top1` PWAS p-value with the GSMR p-value of each panel (Section 9).

### 7.1 PWAS output (`.out`)

One row per weight model (`top1`, `prscs`, `sbayesr`, `sbayesr_robust`, `susie`, `susie1`, `dbslmm`, `lassosum`, `ldpred2`):

| PANEL | FILE | ID | CHR | P0 | P1 | HSQ | NSNP | NWGT | MODEL | MODELCV.R2 | TWAS.Z | TWAS.P | TWAS.P.log10 | COLOC.PP0 | COLOC.PP1 | COLOC.PP2 | COLOC.PP3 | COLOC.PP4 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| QTD000605 | `./weights/QTD000605/ENSG00000198178.RDat` | ENSG00000198178 | 12 | 7729415 | 7751605 | 0 | 4768 | 27 | prscs | NA | 2.82 | 4.77e-03 | -2.32 | 0e+00 | 0e+00 | 7.91e-01 | 1.74e-01 | 3.4e-02 |

Key columns: `TWAS.Z` / `TWAS.P` (association), `COLOC.PP0`–`COLOC.PP4` (colocalization posteriors). Models with no usable weights report `NA`. `COLOC.PP*` values are identical across models in a file because they come from the locus-level colocalization step.

### 7.2 GSMR output (`.gsmr`)

| Exposure | Outcome | bxy | se | p | nsnp |
| --- | --- | --- | --- | --- | --- |
| QTD000597 | UKBPPP.CLEC4C | 0.01231 | 0.0065149 | 0.0588221 | 12 |
| QTD000605 | UKBPPP.CLEC4C | 0.0745103 | 0.0153516 | 1.21249e-06 | 6 |
| QTD000629 | UKBPPP.CLEC4C | -0.00948498 | 0.0216989 | 0.662026 | 3 |

`Exposure` comes from `--sources` column 1, `Outcome` from `--targets` column 1, and `nsnp` is the number of instruments left after clumping and HEIDI-outlier filtering. The toy run above is reproduced byte-for-byte and completes in a few seconds.

### 7.3 Console log

```text
PWAS[panel=QTD000605, target=UKBPPP.CLEC4C.cis2Mb.plasma]: Rscript ... 
...
GSMR: gcta-1.94.1 --mbfile ./LDref/chr12 --gsmr-file 2.sources.txt 3.targets.txt ...
All done. Output directory: ./out
```

Panels that do not contain the gene print `There is no CLEC4C (ENSG00000198178) in <panel>.` and are skipped without failing the run.

## 8. Plotting results

`plots/plot_effects.R` provides chord diagrams and donut plots for both PWAS and PWMR. It replaces the former analysis-specific and panel-specific plotting scripts. The script only visualises existing associations; it does not run FUSION or GSMR.

### 8.1 Plotting input

By default, the script reads `plots/plot_data.tsv` and the panel metadata in `eQTL-Catalogue_info.txt`. The bundled table contains the precomputed nine-candidate example dataset and is **not automatically regenerated** by `Pi-tracker.R`.

Each row is one usable panel–outcome association:

| Column(s) | Meaning |
| --- | --- |
| `analysis` | `pwas` or `pwmr` |
| `gene`, `gene_id` | Gene symbol and Ensembl gene ID |
| `panel` | eQTL Catalogue panel ID |
| `outcome` | Outcome label used in plot titles and file names |
| `effect`, `p` | `TWAS.Z`/`TWAS.P` for PWAS; `bxy`/`p` for PWMR |
| `se`, `nsnp` | PWMR standard error and instrument count; empty for PWAS |

Repeated headers, non-finite values and non-`top1` PWAS models have already been removed. No GTF or per-gene candidate list is needed for plotting. Panel groups are derived from metadata rows with `quant_method == "ge"`:

- `bulk`: GTEx and TwinsUK;
- `sc`: Perez_2022 and OneK1K.

### 8.2 Commands

Run from the repository root with the plotting packages listed in Section 2 installed:

```bash
# PWAS bulk: chord diagram plus one donut plot per study and outcome
Rscript plots/plot_effects.R \
  --analysis pwas --group bulk --gene CLEC4C --plot all

# PWMR single-cell: chord diagram only
Rscript plots/plot_effects.R \
  --analysis pwmr --group sc --gene ABO --plot chord

# PWAS single-cell: donut plots only, with a custom output directory
Rscript plots/plot_effects.R \
  --analysis pwas --group sc --gene CLEC4C --plot pie \
  --outdir plots/output/pwas-sc
```

Options:

| Parameter | Default | Description |
| --- | --- | --- |
| `--analysis` | — (required) | `pwas` or `pwmr` |
| `--group` | — (required) | `bulk` or `sc` |
| `--gene` | — (required) | Gene symbol as stored in `plot_data.tsv` |
| `--plot` | `all` | `all`, `chord` or `pie` |
| `--outdir` | `plots/output` | Output directory, created if necessary |
| `--data` | `plots/plot_data.tsv` | Alternative tidy association table |
| `--info` | `eQTL-Catalogue_info.txt` | Alternative panel metadata table |
| `--diam` | `10` | Chord diagram width and height in inches |

Run `Rscript plots/plot_effects.R --help` for the built-in usage summary.

### 8.3 Plotting output

Chord files are named `<gene>.<panel_group>.chord.<analysis>.pdf`, for example `CLEC4C.GTEx_TwinsUK.chord.pwas.pdf` or `ABO.Perez2022_OneK1K.chord.pwmr.pdf`. Link colour represents effect size and link width represents `-log10(P)`.

Donut files are named `<study>_<outcome>.<analysis>.donut.pdf`. One file is produced per study and outcome; slices show each panel's share of the total absolute effect size. All outputs are PDFs and existing files with the same names are overwritten.

## 9. Combining PWAS and PWMR p-values (ACAT)

`ACAT_combine.R` merges the two lines of evidence for the same gene in the same panel with the Aggregated Cauchy Association Test:

```text
T       = sum(w_i * cot(pi * p_i)) / sum(w_i)
p_ACAT  = 0.5 - atan(T) / pi
```

The method follows [ACAT](https://zaoqu-liu.github.io/SVG/reference/ACAT_combine.html) (Liu et al., *Am J Hum Genet* 2019). Inputs are the PWAS `.out` files written by Pi-tracker and the GSMR result file for the same gene, so no extra data are needed.

### 9.1 Command

```bash
Rscript ACAT_combine.R \
  --gene CLEC4C \
  --pwas out/CLEC4C \
  --gsmr out/CLEC4C.onek1k.gsmr \
  --out ACAT.CLEC4C.tsv
```

`--pwas` accepts either a directory (all `*.out` files in it are read) or a comma-separated list of `.out` files. Only `MODEL == "top1"` rows are used.

| Parameter | Default | Description |
| --- | --- | --- |
| `--gene` | — (required) | Gene symbol; also strips an optional `<gene>_` prefix from GSMR `Exposure` |
| `--pwas` | — (required) | PWAS output directory or comma-separated `.out` files |
| `--gsmr` | — (required) | GSMR result file (`Exposure`, `Outcome`, `bxy`, `se`, `p`, `nsnp`) |
| `--out` | `ACAT.<gene>.tsv` | Output table |
| `--w_pwas` | `1` | ACAT weight for PWAS evidence |
| `--w_gsmr` | `1` | ACAT weight for PWMR evidence |

Run `Rscript ACAT_combine.R --help` for the built-in usage summary.

### 9.2 Pairing and output

Rows are paired on the panel ID, so one output row is produced per panel and GWAS outcome. The output table has the columns `gene`, `gene_id`, `panel`, `outcome`, `pwas_p`, `pwas_log10p`, `pwas_z`, `gsmr_bxy`, `gsmr_se`, `gsmr_p`, `gsmr_nsnp`, `n_pvals`, `acat_p` and `acat_log10p`.

With the toy CLEC4C run, `ACAT.CLEC4C.tsv` contains:

| panel | PWAS p | GSMR p | ACAT p | log10(ACAT p) |
| --- | --- | --- | --- | --- |
| QTD000597 | 4.31e-01 | 5.88e-02 | 1.10e-01 | -0.960 |
| QTD000605 | < 1e-4541 | 1.21e-06 | ≈0 | -4540.79 |
| QTD000629 | < 1e-1089 | 6.62e-01 | ≈0 | -1088.98 |

Notes:

- PWAS `TWAS.P` can underflow to `0.00e+00` while `TWAS.P.log10` still holds the true magnitude. The script falls back to that column and accumulates in signed log space, so `acat_log10p` remains informative even when `acat_p` prints as `0`.
- ACAT is not a minimum-p rule: a near-null PWAS p can raise the combined p above the GSMR p (QTD000597), which is the expected behaviour of a valid combined test.
- The script only combines existing results; it does not re-run FUSION or GSMR.

## 10. How it works

1. `--gene` → chromosome (GTF column 1, unless `--chr`) and Ensembl ID (GTF column 4).
2. `PANELN` file: per-panel N from `--info` column 7 (looked up by panel name) or `--sourceN`.
3. For each GWAS file in `--targets` column 2:
   - target N from `--targetN` or `--info` (looked up by `basename()` of the file);
   - a copy of the sumstats with `Z = b / se` appended is written to `<outdir>/tmp/<gene>/<basename>`;
   - for each panel containing the gene:

     ```text
     Rscript <fusion_script> --sumstats <copy> --weights <panel>.pos
       --weights_dir <weight_dir>/<panel> --ref_ld_chr <prefix> --chr <chr>
       --coloc_P 0.01 --out <outdir>/<gene>/<panel>.<gwas>.chr<chr>.out
       --GWASN <target N> --PANELN <paneln.txt>
     ```

4. GSMR (unless `--mode pwas`):

   ```text
   gcta --mbfile <ldref> --gsmr-file <sources> <targets> --gsmr-direction 0 --out
     <outdir>/<gene><source_suffix> [--effect-plot] --gsmr-snp-min 2 --heidi-thresh 0.05
     --gwas-thresh 0.01 --clump-r2 0.05 --thread-num 10 --diff-freq 1 --maf 0.005
   ```

Everything runs sequentially, in the foreground; there is no scheduler/PBS support and no parallelisation inside the wrapper (GCTA itself is multi-threaded via `--gsmr_thread_num`).

## 11. Troubleshooting

| Message | Cause / fix |
| --- | --- |
| `Gene <X> not found in GTF (geneNameType=symbol)` | Symbol is not in GTF column 5; try `--geneNameType ensembl` and pass the Ensembl ID, or check the annotation build. |
| `Cannot determine chromosome ...; provide --chr` | GTF row has no chromosome; pass `--chr`. |
| `--sourceN is required when --info is not provided` | `--info` missing/empty and no `--sourceN`. |
| `No N found for panel '<panel>' in info file` | Panel ID in `--sources` column 1 is not present in `--info` column 1. |
| `No N for target '<file>'; provide --targetN` | Add a row keyed by the GWAS basename to `--info`, or pass `--targetN`. |
| `Column 'b' not found in GWAS file` | GWAS sumstats must contain `b` and `se`. |
| `There is no <gene> (<ENSG>) in <panel>.` | Panel does not profile this gene — informational, not an error. |
| `GSMR failed with status=...` | Usually `gcta` not found or LD reference prefix wrong; check `--gcta` and `--ldref`. |
| FUSION fails with `there is no package called 'plink2R'` | The `Rscript` on `PATH` (not just the one you invoked) lacks `plink2R`. Export the correct environment's `bin` first. |
| `GWAS file does not exist: ... ; skipping` | Path in `--targets` column 2 is wrong. |

Also note: `--outdir` and `<outdir>/tmp/<gene>` are created automatically, and existing outputs are overwritten on re-runs.

## 12. Acknowledgements

Pi-tracker is based on GCTA, FUSION, `eQTL_to_TWAS`, and ACAT-O. We really appreciate the authors of these tools.

Please cite the original methods when publishing results obtained with this wrapper.
