# Sex differences in the DRG response to nerve injury: bulk RNA-seq re-analysis

A reproducible bulk RNA-seq analysis in R (DESeq2 + clusterProfiler) of a public mouse
dataset: dorsal root ganglia from **female and male** mice, 24 h after **sciatic nerve
axotomy or sham surgery**.

The central question is whether the transcriptional response to injury depends on sex.
It is tested formally with a sex × condition interaction model, rather than by comparing
DEG lists from separate per-sex analyses.

## Data

| | |
|---|---|
| Source | GEO [GSE182318](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE182318) |
| Original study | Chernov AV & Shubayev VI (2021). Sexual dimorphism of early transcriptional reprogramming in dorsal root ganglia after peripheral nerve injury. *Front. Mol. Neurosci.* 14:779024. [doi:10.3389/fnmol.2021.779024](https://doi.org/10.3389/fnmol.2021.779024) |
| Design | 2 sexes × 2 conditions (sham, axotomy): 2 sham + 3 axotomy libraries per sex (10 in total; each pooled from 2 mice), ipsilateral L4–L5 DRG, 24 h post-surgery, C57BL/6J |
| Input used here | Authors' Salmon transcript quantifications (GENCODE M27), summarised to genes with `tximport`, plus the GEO series matrix for sample info, all downloaded by the notebook |

No data are stored in this repository. The notebook downloads everything on first run.

## Workflow

1. **Data import:** Salmon `quant.sf` files and sample info pulled from GEO in code, transcripts summarised to genes (`tximport`, length-scaled TPM), Ensembl IDs mapped to Entrez; sample annotation parsed and checked against the expected design
2. **QC:** expression filtering, library sizes, PCA, sample-distance heatmap, sex-label check with *Xist* and Y-linked genes
3. **Differential expression (DESeq2):** `~ sex + condition + sex:condition`, Wald tests, BH-adjusted p-values, `apeglm` log2FC shrinkage; protein-coding and lncRNA genes only
4. **Contrasts:** injury in females, injury in males, sex at baseline, and the sex × injury interaction
5. **Visualisation:** volcano plots, female-vs-male fold-change scatter, DEG overlap, interaction heatmap
6. **Functional analysis:** GO:BP over-representation with the tested-gene universe and redundancy reduction, plus GSEA on Wald statistics (including the interaction contrast)

### Analysis choices

- **One model with an interaction term** instead of subsetting by sex: shared dispersion estimates across all samples, and a direct statistical test of a sex-dependent response.
- **DEGs called on adjusted p-values** (padj < 0.05, |shrunken log2FC| > log2 1.5), not raw p-values.
- **Shrunken fold changes** for ranking and plotting, so noisy low-count genes don't dominate.
- **Correct background for ORA:** the genes actually tested, not the whole genome.
- **GSEA alongside ORA:** results don't depend on a single arbitrary cut-off.
- **Reproducibility:** no hard-coded paths (`here`), no manual file handling, fixed seed, `sessionInfo()` recorded.

Full rendered notebook: [`notebooks/drg_sex_injury_rnaseq.md`](notebooks/drg_sex_injury_rnaseq.md)

## How to run

```r
# 1. Open drg-rnaseq-sex-differences.Rproj in RStudio
# 2. Install packages (once)
source("R/setup.R")
# 3. Run notebooks/drg_sex_injury_rnaseq.Rmd chunk by chunk, or render both outputs:
rmarkdown::render("notebooks/drg_sex_injury_rnaseq.Rmd", output_format = "all")
```

Outputs go to `results/` (CSV tables) and `figures/` (PNG).

## Repository structure

```
├── notebooks/drg_sex_injury_rnaseq.Rmd   # the analysis
├── R/setup.R                             # package installation
├── results/                              # DE and enrichment tables (generated)
├── figures/                              # plots (generated)
└── data/                                 # downloaded GEO files (git-ignored)
```

## Author

Diana Rodrigues, PhD (Biomedicine). [ORCID 0000-0002-3568-8779](https://orcid.org/0000-0002-3568-8779)
