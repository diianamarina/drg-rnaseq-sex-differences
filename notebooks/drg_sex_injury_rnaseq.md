Sex differences in the DRG transcriptional response to nerve injury
================
Diana Rodrigues
2026-11-27

- [Question](#question)
- [1. Data download](#1-data-download)
  - [Sample metadata](#sample-metadata)
- [2. Quality control](#2-quality-control)
  - [Gene filtering](#gene-filtering)
  - [Library sizes](#library-sizes)
  - [DESeq2 object and variance-stabilised
    data](#deseq2-object-and-variance-stabilised-data)
  - [PCA](#pca)
  - [Sample-to-sample distances](#sample-to-sample-distances)
  - [Sex-label check](#sex-label-check)
- [3. Differential expression](#3-differential-expression)
  - [Model](#model)
  - [Contrasts](#contrasts)
  - [Summary](#summary)
  - [Volcano plots](#volcano-plots)
  - [Is the injury response shared between the
    sexes?](#is-the-injury-response-shared-between-the-sexes)
  - [Heatmap](#heatmap)
- [4. Functional analysis](#4-functional-analysis)
  - [GO over-representation (biological
    process)](#go-over-representation-biological-process)
  - [Gene set enrichment analysis
    (GSEA)](#gene-set-enrichment-analysis-gsea)
- [5. Interpretation](#5-interpretation)
- [Session info](#session-info)

# Question

Does peripheral nerve injury change gene expression in the dorsal root
ganglia (DRG) differently in females and males?

The data come from Chernov & Shubayev (2021), *Front. Mol. Neurosci.*
14:779024: L4–L5 DRG from female and male C57BL/6J mice, 24 h after
sciatic nerve axotomy or sham surgery (10 RNA-seq libraries, each pooled
from two animals; group sizes are printed below). That is a 2 × 2 design
(sex × condition), which lets us test the question directly with an
**interaction model** rather than by analysing each sex separately and
comparing lists.

**Analysis plan**

1.  Download Salmon quantifications and sample metadata directly from
    GEO (fully reproducible)
2.  QC: library size, PCA, sample distances, and a check that the sex
    labels match sex-chromosome gene expression
3.  DESeq2 with `~ sex + condition + sex:condition`; fold-change
    shrinkage (`ashr`)
4.  Contrasts: injury effect in females, injury effect in males, sex
    difference at baseline, and the sex × injury interaction
5.  Functional analysis: GO over-representation (with the correct gene
    universe) and GSEA

``` r
suppressPackageStartupMessages({
  library(here)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(tibble)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
  library(RColorBrewer)
  library(DESeq2)
  library(tximport)
  library(clusterProfiler)
  library(enrichplot)
  library(org.Mm.eg.db)
})

theme_set(theme_bw(base_size = 11))
set.seed(42)

# Bioconductor packages hide some dplyr functions; make sure the dplyr versions are used
select   <- dplyr::select
rename   <- dplyr::rename
slice    <- dplyr::slice
count    <- dplyr::count
filter   <- dplyr::filter
mutate   <- dplyr::mutate
arrange  <- dplyr::arrange
distinct <- dplyr::distinct
desc     <- dplyr::desc
```

``` r
GSE     <- "GSE182318"
PADJ    <- 0.05        # FDR cut-off (Benjamini-Hochberg)
LFC_MIN <- log2(1.5)   # minimum |shrunken log2FC| to call a gene a DEG

group_colours <- c(female_sham = "#F4A6A6", female_axotomy = "#C0392B",
                   male_sham   = "#A9C8E8", male_axotomy   = "#1F5F99")

for (d in c("data", "results", "figures")) dir.create(here(d), showWarnings = FALSE)
```

# 1. Data download

The authors deposited Salmon transcript quantifications (`quant.sf`,
GENCODE M27) for each sample in `GSE182318_RAW.tar`. The notebook
downloads the archive, sums transcripts to genes with `tximport`, and
uses `countsFromAbundance = "lengthScaledTPM"`. That gives gene-level
counts corrected for transcript length differences between samples,
which can go straight into `DESeqDataSetFromMatrix`. Files are cached in
`data/` (git-ignored).

``` r
options(timeout = 900)

tar_url  <- paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/", substr(GSE, 1, 6), "nnn/",
                   GSE, "/suppl/", GSE, "_RAW.tar")
tar_file <- here("data", paste0(GSE, "_RAW.tar"))
raw_dir  <- here("data", "raw")

if (!file.exists(tar_file)) download.file(tar_url, tar_file, mode = "wb")
quant_files <- untar(tar_file, list = TRUE)
quant_files <- quant_files[grepl("quant\\.sf(\\.gz)?$", quant_files)]
if (!all(file.exists(file.path(raw_dir, quant_files)))) {
  untar(tar_file, files = quant_files, exdir = raw_dir)
}

quant_paths <- file.path(raw_dir, quant_files)
names(quant_paths) <- sub("_.*$", "", quant_files)      # GSM accession = sample ID
quant_paths
```

    ##                                                                                          GSM5526699 
    ## "/Users/diana/Desktop/DATA/drg-rnaseq-sex-differences/data/raw/GSM5526699_GE22.M27.P07.quant.sf.gz" 
    ##                                                                                          GSM5526700 
    ## "/Users/diana/Desktop/DATA/drg-rnaseq-sex-differences/data/raw/GSM5526700_GE22.M27.P09.quant.sf.gz" 
    ##                                                                                          GSM5526701 
    ## "/Users/diana/Desktop/DATA/drg-rnaseq-sex-differences/data/raw/GSM5526701_GE22.M27.P10.quant.sf.gz" 
    ##                                                                                          GSM5526702 
    ## "/Users/diana/Desktop/DATA/drg-rnaseq-sex-differences/data/raw/GSM5526702_GE22.M27.P12.quant.sf.gz" 
    ##                                                                                          GSM5526703 
    ## "/Users/diana/Desktop/DATA/drg-rnaseq-sex-differences/data/raw/GSM5526703_GE22.M27.P25.quant.sf.gz" 
    ##                                                                                          GSM5526704 
    ## "/Users/diana/Desktop/DATA/drg-rnaseq-sex-differences/data/raw/GSM5526704_GE22.M27.P26.quant.sf.gz" 
    ##                                                                                          GSM5526705 
    ## "/Users/diana/Desktop/DATA/drg-rnaseq-sex-differences/data/raw/GSM5526705_GE22.M27.P27.quant.sf.gz" 
    ##                                                                                          GSM5526706 
    ## "/Users/diana/Desktop/DATA/drg-rnaseq-sex-differences/data/raw/GSM5526706_GE22.M27.P28.quant.sf.gz" 
    ##                                                                                          GSM5526707 
    ## "/Users/diana/Desktop/DATA/drg-rnaseq-sex-differences/data/raw/GSM5526707_GE22.M27.P29.quant.sf.gz" 
    ##                                                                                          GSM5526708 
    ## "/Users/diana/Desktop/DATA/drg-rnaseq-sex-differences/data/raw/GSM5526708_GE22.M27.P30.quant.sf.gz"

``` r
# GENCODE transcript names hold: transcript | gene | ... | symbol | length | biotype |
tx_names <- read_tsv(quant_paths[1], show_col_types = FALSE)$Name
tx_info  <- do.call(rbind, strsplit(tx_names, "|", fixed = TRUE))[, c(1, 2, 6, 8)]
colnames(tx_info) <- c("tx", "gene_version", "symbol", "tx_type")

tx2gene <- tibble(Name   = tx_names,
                  GeneID = sub("\\..*$", "", tx_info[, "gene_version"]))   # drop version

txi <- tximport(quant_paths, type = "salmon", tx2gene = tx2gene,
                countsFromAbundance = "lengthScaledTPM")

count_mat <- txi$counts
dim(count_mat)
```

    ## [1] 54309    10

``` r
# Gene annotation: symbol from GENCODE, Entrez ID (needed for GO analysis) from org.Mm.eg.db
annot <- tibble(GeneID = sub("\\..*$", "", tx_info[, "gene_version"]),
                symbol = tx_info[, "symbol"]) |>
  distinct(GeneID, .keep_all = TRUE)

# Flag genes with at least one protein-coding or lncRNA transcript. Pseudogenes, rRNA and
# snRNA (e.g. Rn18s, U6) are mostly technical noise in poly(A) bulk RNA-seq.
gene_ok <- tapply(tx_info[, "tx_type"] %in% c("protein_coding", "lncRNA"), tx2gene$GeneID, any)
annot$biotype_ok <- unname(gene_ok[annot$GeneID])
annot$entrez <- unname(mapIds(org.Mm.eg.db, keys = annot$GeneID, keytype = "ENSEMBL",
                       column = "ENTREZID", multiVals = "first"))
cat("Genes with an Entrez ID:", sum(!is.na(annot$entrez)), "of", nrow(annot), "\n")
```

    ## Genes with an Entrez ID: 32606 of 54309

## Sample metadata

Sex and condition are parsed from the GEO sample titles and
characteristics only (not the protocol text, which mentions both “sham”
and “axotomy” for every sample). The `stopifnot` checks stop the
notebook if the parsing does not give the expected design.

``` r
# Sample info from the GEO series matrix file (plain text, no GEOquery needed)
sm_url  <- paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/", substr(GSE, 1, 6), "nnn/",
                  GSE, "/matrix/", GSE, "_series_matrix.txt.gz")
sm_file <- here("data", basename(sm_url))
if (!file.exists(sm_file)) download.file(sm_url, sm_file, mode = "wb")

sm     <- readLines(gzfile(sm_file))
sm     <- sm[startsWith(sm, "!Sample_")]
fields <- lapply(strsplit(sm, "\t", fixed = TRUE), function(x) gsub('^"|"$', "", x))
keys   <- vapply(fields, `[`, character(1), 1)

# Values for one field; fields that span several lines (characteristics) are pasted together
sample_field <- function(key) {
  rows <- fields[keys == key]
  if (length(rows) == 0) return(NA_character_)
  apply(do.call(cbind, lapply(rows, `[`, -1)), 1, paste, collapse = " | ")
}

pd <- data.frame(geo_accession   = sample_field("!Sample_geo_accession"),
                 title           = sample_field("!Sample_title"),
                 source_name     = sample_field("!Sample_source_name_ch1"),
                 characteristics = sample_field("!Sample_characteristics_ch1"))
pd
```

    ##    geo_accession                              title                     source_name
    ## 1     GSM5526699         female_left_DRG_sham_rep_1 ipsilateral Dorsal Root Ganglia
    ## 2     GSM5526700         female_left_DRG_sham_rep_2 ipsilateral Dorsal Root Ganglia
    ## 3     GSM5526701           male_left_DRG_sham_rep_1 ipsilateral Dorsal Root Ganglia
    ## 4     GSM5526702           male_left_DRG_sham_rep_2 ipsilateral Dorsal Root Ganglia
    ## 5     GSM5526703 female_left_DRG_Day1_axotomy_rep_1 ipsilateral Dorsal Root Ganglia
    ## 6     GSM5526704 female_left_DRG_Day1_axotomy_rep_2 ipsilateral Dorsal Root Ganglia
    ## 7     GSM5526705 female_left_DRG_Day1_axotomy_rep_3 ipsilateral Dorsal Root Ganglia
    ## 8     GSM5526706   male_left_DRG_Day1_axotomy_rep_1 ipsilateral Dorsal Root Ganglia
    ## 9     GSM5526707   male_left_DRG_Day1_axotomy_rep_2 ipsilateral Dorsal Root Ganglia
    ## 10    GSM5526708   male_left_DRG_Day1_axotomy_rep_3 ipsilateral Dorsal Root Ganglia
    ##                                                                             characteristics
    ## 1     tissue: Dorsal root ganglia | Sex: female | strain: C57BL/6 | treatment: sham surgery
    ## 2     tissue: Dorsal root ganglia | Sex: female | strain: C57BL/6 | treatment: sham surgery
    ## 3       tissue: Dorsal root ganglia | Sex: male | strain: C57BL/6 | treatment: sham surgery
    ## 4       tissue: Dorsal root ganglia | Sex: male | strain: C57BL/6 | treatment: sham surgery
    ## 5  tissue: Dorsal root ganglia | Sex: female | strain: C57BL/6 | treatment: axotomy surgery
    ## 6  tissue: Dorsal root ganglia | Sex: female | strain: C57BL/6 | treatment: axotomy surgery
    ## 7  tissue: Dorsal root ganglia | Sex: female | strain: C57BL/6 | treatment: axotomy surgery
    ## 8    tissue: Dorsal root ganglia | Sex: male | strain: C57BL/6 | treatment: axotomy surgery
    ## 9    tissue: Dorsal root ganglia | Sex: male | strain: C57BL/6 | treatment: axotomy surgery
    ## 10   tissue: Dorsal root ganglia | Sex: male | strain: C57BL/6 | treatment: axotomy surgery

``` r
sample_text <- paste(pd$title, pd$source_name, pd$characteristics, sep = " | ")

meta <- tibble(sample = pd$geo_accession, title = pd$title, text = sample_text) |>
  mutate(
    sex = case_when(grepl("\\bfemale\\b", text, ignore.case = TRUE, perl = TRUE) ~ "female",
                    grepl("\\bmale\\b",   text, ignore.case = TRUE, perl = TRUE) ~ "male"),
    condition = case_when(grepl("sham", text, ignore.case = TRUE) ~ "sham",
                          grepl("axotom|transect|injur|\\bPNI\\b|\\bcut\\b", text,
                                ignore.case = TRUE, perl = TRUE) ~ "axotomy")
  ) |>
  filter(sample %in% colnames(count_mat))

# Keep DRG samples only, in case the series also contains other tissues
is_drg <- grepl("DRG|dorsal root", meta$text, ignore.case = TRUE)
if (any(is_drg) && !all(is_drg)) meta <- meta[is_drg, ]

meta |> select(sample, title, sex, condition)
```

    ## # A tibble: 10 × 4
    ##    sample     title                              sex    condition
    ##    <chr>      <chr>                              <chr>  <chr>    
    ##  1 GSM5526699 female_left_DRG_sham_rep_1         female sham     
    ##  2 GSM5526700 female_left_DRG_sham_rep_2         female sham     
    ##  3 GSM5526701 male_left_DRG_sham_rep_1           male   sham     
    ##  4 GSM5526702 male_left_DRG_sham_rep_2           male   sham     
    ##  5 GSM5526703 female_left_DRG_Day1_axotomy_rep_1 female axotomy  
    ##  6 GSM5526704 female_left_DRG_Day1_axotomy_rep_2 female axotomy  
    ##  7 GSM5526705 female_left_DRG_Day1_axotomy_rep_3 female axotomy  
    ##  8 GSM5526706 male_left_DRG_Day1_axotomy_rep_1   male   axotomy  
    ##  9 GSM5526707 male_left_DRG_Day1_axotomy_rep_2   male   axotomy  
    ## 10 GSM5526708 male_left_DRG_Day1_axotomy_rep_3   male   axotomy

``` r
stopifnot("Could not parse sex for every sample"       = !anyNA(meta$sex),
          "Could not parse condition for every sample" = !anyNA(meta$condition))

meta <- meta |>
  mutate(sex       = factor(sex, levels = c("female", "male")),
         condition = factor(condition, levels = c("sham", "axotomy")),
         group     = factor(paste(sex, condition, sep = "_"), levels = names(group_colours))) |>
  arrange(group) |>
  select(-text)

table(meta$sex, meta$condition)
```

    ##         
    ##          sham axotomy
    ##   female    2       3
    ##   male      2       3

``` r
count_mat <- count_mat[, meta$sample]
```

# 2. Quality control

## Gene filtering

Keep protein-coding and lncRNA genes with at least 10 counts in at least
as many samples as the smallest group. This removes genes that cannot
reach significance anyway, without biasing towards a group.

``` r
min_n <- min(table(meta$group))
keep  <- rowSums(count_mat >= 10) >= min_n &
         rownames(count_mat) %in% annot$GeneID[annot$biotype_ok]
count_mat_f <- round(count_mat[keep, ])
cat("Genes before filtering:", nrow(count_mat), "\nGenes after filtering: ", nrow(count_mat_f), "\n")
```

    ## Genes before filtering: 54309 
    ## Genes after filtering:  19088

## Library sizes

``` r
tibble(sample = colnames(count_mat_f), reads = colSums(count_mat_f) / 1e6) |>
  left_join(meta, by = "sample") |>
  ggplot(aes(x = reorder(sample, as.integer(group)), y = reads, fill = group)) +
  geom_col() +
  scale_fill_manual(values = group_colours) +
  labs(x = NULL, y = "Assigned reads (millions)", fill = NULL,
       title = "Library size per sample") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
```

![](../figures/library-size-1.png)<!-- -->

## DESeq2 object and variance-stabilised data

``` r
col_data <- as.data.frame(meta)
rownames(col_data) <- col_data$sample

dds <- DESeqDataSetFromMatrix(countData = count_mat_f,
                              colData   = col_data,
                              design    = ~ sex + condition + sex:condition)

rowData(dds)$symbol <- annot$symbol[match(rownames(dds), annot$GeneID)]

# blind = TRUE for QC: the transformation does not "know" the groups
vsd_qc <- vst(dds, blind = TRUE)
```

## PCA

``` r
pca <- plotPCA(vsd_qc, intgroup = c("sex", "condition"), returnData = TRUE)
pv  <- round(100 * attr(pca, "percentVar"))

ggplot(pca, aes(PC1, PC2, colour = condition, shape = sex)) +
  geom_point(size = 4) +
  geom_text_repel(aes(label = name), size = 3, colour = "grey30") +
  scale_colour_manual(values = c(sham = "grey55", axotomy = "black")) +
  labs(x = paste0("PC1 (", pv[1], "%)"), y = paste0("PC2 (", pv[2], "%)"),
       title = "PCA of the 500 most variable genes (VST)")
```

![](../figures/pca-1.png)<!-- -->

**What to look for:** samples should group by condition on one axis and
possibly by sex on another. A sample far from its own group is a
candidate outlier. It is only removed with a stated reason (failed
library, wrong sex label), not just because it sits apart.

## Sample-to-sample distances

``` r
d <- dist(t(assay(vsd_qc)))
ann <- data.frame(group = meta$group, row.names = meta$sample)

pheatmap(as.matrix(d),
         clustering_distance_rows = d, clustering_distance_cols = d,
         annotation_col = ann, annotation_row = ann,
         annotation_colors = list(group = group_colours),
         color = colorRampPalette(rev(brewer.pal(9, "Blues")))(100),
         show_colnames = FALSE, main = "Euclidean distance between samples (VST)")
```

![](../figures/sample-distances-1.png)<!-- -->

## Sex-label check

A cheap check that catches sample swaps: *Xist* should be high only in
females, and Y-chromosome genes only in males.

``` r
sex_genes <- c("Xist", "Ddx3y", "Kdm5d", "Uty", "Eif2s3y")
idx <- match(sex_genes, rowData(dds)$symbol)
idx <- idx[!is.na(idx)]

assay(vsd_qc)[idx, , drop = FALSE] |>
  as.data.frame() |>
  mutate(gene = rowData(dds)$symbol[idx]) |>
  pivot_longer(-gene, names_to = "sample", values_to = "vst") |>
  left_join(meta, by = "sample") |>
  ggplot(aes(sex, vst, colour = sex)) +
  geom_jitter(width = 0.15, size = 2.5) +
  facet_wrap(~ gene, nrow = 1) +
  scale_colour_manual(values = c(female = "#C0392B", male = "#1F5F99")) +
  labs(x = NULL, y = "Expression (VST)", title = "Sex-chromosome genes match the sex labels?") +
  theme(legend.position = "none")
```

![](../figures/sex-check-1.png)<!-- -->

# 3. Differential expression

## Model

`~ sex + condition + sex:condition`, with female and sham as reference
levels:

| Coefficient | Meaning |
|----|----|
| `condition_axotomy_vs_sham` | injury effect **in females** |
| `condition_axotomy_vs_sham` + `sexmale.conditionaxotomy` | injury effect **in males** (obtained by refitting with male as reference, see below) |
| `sex_male_vs_female` | sex difference **in sham** animals |
| `sexmale.conditionaxotomy` | **interaction**: how much the injury effect differs between males and females |

Fitting one model on all 12 samples gives better dispersion estimates
than splitting by sex, and the interaction term is the formal test of
“is the response sex-dependent?”. Comparing separate per-sex DEG lists
cannot answer that: a gene can be significant in one sex and just miss
the cut-off in the other without the responses really being different.

``` r
dds <- DESeq(dds)
resultsNames(dds)
```

    ## [1] "Intercept"                 "sex_male_vs_female"        "condition_axotomy_vs_sham" "sexmale.conditionaxotomy"

``` r
coef_sex <- "sex_male_vs_female"
coef_inj <- "condition_axotomy_vs_sham"
coef_int <- "sexmale.conditionaxotomy"
stopifnot(all(c(coef_sex, coef_inj, coef_int) %in% resultsNames(dds)))

plotDispEsts(dds, main = "Dispersion estimates")
```

![](../figures/deseq-1.png)<!-- -->

## Contrasts

Log2 fold changes are shrunk with `apeglm`, which pulls noisy fold
changes (low counts, or zeros in one group) towards zero. Ranking and
plotting use the shrunken values; significance comes from the Wald test,
adjusted with Benjamini-Hochberg (`padj`).

`apeglm` works on single model coefficients, so the injury effect in
males is taken from the same model refitted with male as the reference
sex. That is mathematically the same contrast as
`condition_axotomy_vs_sham + sexmale.conditionaxotomy`.

``` r
# Same model, male as reference sex: its condition coefficient = injury effect in males
dds_mref <- dds
dds_mref$sex <- relevel(dds_mref$sex, ref = "male")
dds_mref <- DESeq(dds_mref, quiet = TRUE)
stopifnot(coef_inj %in% resultsNames(dds_mref))

contrasts <- list(
  injury_female = list(dds = dds,      coef = coef_inj),
  injury_male   = list(dds = dds_mref, coef = coef_inj),
  sex_in_sham   = list(dds = dds,      coef = coef_sex),
  interaction   = list(dds = dds,      coef = coef_int)
)

run_contrast <- function(dds, coef) {
  res <- results(dds, name = coef, alpha = PADJ)
  shr <- lfcShrink(dds, coef = coef, type = "apeglm", quiet = TRUE)
  tibble(GeneID     = rownames(res),
         symbol     = rowData(dds)$symbol,
         entrez     = annot$entrez[match(rownames(res), annot$GeneID)],
         baseMean   = res$baseMean,
         log2FC     = shr$log2FoldChange,
         log2FC_mle = res$log2FoldChange,
         stat       = res$stat,
         pvalue     = res$pvalue,
         padj       = res$padj) |>
    mutate(direction = case_when(!is.na(padj) & padj < PADJ & log2FC >  LFC_MIN ~ "up",
                                 !is.na(padj) & padj < PADJ & log2FC < -LFC_MIN ~ "down",
                                 TRUE ~ "ns")) |>
    arrange(padj)
}

res_list <- lapply(contrasts, function(cn) run_contrast(cn$dds, cn$coef))

for (nm in names(res_list)) {
  write_csv(res_list[[nm]], here("results", paste0("DESeq2_", nm, ".csv")))
}
```

## Summary

``` r
deg_summary <- bind_rows(lapply(names(res_list), function(nm) {
  res_list[[nm]] |> count(direction) |> mutate(contrast = nm)
})) |>
  pivot_wider(names_from = direction, values_from = n, values_fill = 0) |>
  select(contrast, any_of(c("up", "down", "ns")))

deg_summary
```

    ## # A tibble: 4 × 4
    ##   contrast         up  down    ns
    ##   <chr>         <int> <int> <int>
    ## 1 injury_female   584   409 18095
    ## 2 injury_male    1467  1213 16408
    ## 3 sex_in_sham       7     4 19077
    ## 4 interaction     170    13 18905

``` r
write_csv(deg_summary, here("results", "DEG_summary.csv"))
```

## Volcano plots

``` r
volcano_plot <- function(res, title, n_label = 10) {
  res <- filter(res, !is.na(padj))
  to_label <- res |>
    filter(direction != "ns") |>
    group_by(direction) |>
    slice_min(padj, n = n_label, with_ties = FALSE) |>
    pull(GeneID)

  ggplot(res, aes(log2FC, -log10(padj), colour = direction)) +
    geom_point(alpha = 0.6, size = 1.2) +
    geom_vline(xintercept = c(-LFC_MIN, LFC_MIN), linetype = "dashed", colour = "grey60") +
    geom_hline(yintercept = -log10(PADJ), linetype = "dashed", colour = "grey60") +
    geom_text_repel(data = filter(res, GeneID %in% to_label), aes(label = symbol),
                    size = 3, colour = "black", max.overlaps = Inf, box.padding = 0.4) +
    scale_colour_manual(values = c(up = "#C0392B", down = "#1F5F99", ns = "grey75")) +
    labs(title = title, x = "Shrunken log2 fold change", y = "-log10 adjusted p-value",
         colour = NULL) +
    theme(legend.position = "top")
}
```

``` r
volcano_plot(res_list$injury_female, "Axotomy vs sham: females")
```

![](../figures/volcano-injury-female-1.png)<!-- -->

``` r
volcano_plot(res_list$injury_male, "Axotomy vs sham: males")
```

![](../figures/volcano-injury-male-1.png)<!-- -->

``` r
volcano_plot(res_list$interaction, "Sex × injury interaction (male response − female response)")
```

![](../figures/volcano-interaction-1.png)<!-- -->

## Is the injury response shared between the sexes?

Each point is a gene: its injury log2FC in females (x) against males
(y). Genes on the diagonal respond the same in both sexes; genes
highlighted have a significant interaction.

``` r
lfc_cmp <- res_list$injury_female |>
  select(GeneID, symbol, lfc_female = log2FC) |>
  inner_join(select(res_list$injury_male, GeneID, lfc_male = log2FC), by = "GeneID") |>
  inner_join(select(res_list$interaction, GeneID, padj_int = padj), by = "GeneID") |>
  mutate(interaction = !is.na(padj_int) & padj_int < PADJ)

ggplot(lfc_cmp, aes(lfc_female, lfc_male)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
  geom_point(data = filter(lfc_cmp, !interaction), colour = "grey75", size = 0.8, alpha = 0.6) +
  geom_point(data = filter(lfc_cmp, interaction), colour = "#8E44AD", size = 1.8) +
  geom_text_repel(data = slice_min(filter(lfc_cmp, interaction), padj_int, n = 15),
                  aes(label = symbol), size = 3, max.overlaps = Inf) +
  coord_equal() +
  labs(x = "Injury log2FC, females", y = "Injury log2FC, males",
       title = "Injury response in females vs males",
       subtitle = paste0("Purple: significant sex × injury interaction (padj < ", PADJ, ")"))
```

![](../figures/lfc-scatter-1.png)<!-- -->

``` r
cat("Correlation of injury log2FC between sexes (Spearman):",
    round(cor(lfc_cmp$lfc_female, lfc_cmp$lfc_male, method = "spearman", use = "complete.obs"), 2), "\n")
```

    ## Correlation of injury log2FC between sexes (Spearman): 0.68

``` r
deg_f <- res_list$injury_female |> filter(direction != "ns") |> select(GeneID, dir_f = direction)
deg_m <- res_list$injury_male   |> filter(direction != "ns") |> select(GeneID, dir_m = direction)

full_join(deg_f, deg_m, by = "GeneID") |>
  mutate(category = case_when(is.na(dir_m)  ~ "female only",
                              is.na(dir_f)  ~ "male only",
                              dir_f == dir_m ~ "both, same direction",
                              TRUE           ~ "both, opposite direction")) |>
  count(category) |>
  ggplot(aes(reorder(category, n), n)) +
  geom_col(fill = "grey40") +
  geom_text(aes(label = n), hjust = -0.2) +
  coord_flip() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = "Number of DEGs", title = "Overlap of injury DEGs between sexes")
```

![](../figures/overlap-1.png)<!-- -->

**Caveat:** “female only” and “male only” are descriptive. Only the
interaction test says whether a gene’s response truly differs between
sexes.

## Heatmap

Top genes by interaction p-value, z-scored per gene. VST with
`blind = FALSE` here, since this is for display after the model has been
fitted.

``` r
vsd <- vst(dds, blind = FALSE)

top_int <- res_list$interaction |>
  filter(!is.na(padj)) |>
  slice_min(pvalue, n = 40, with_ties = FALSE)

mat <- assay(vsd)[top_int$GeneID, meta$sample]
mat <- t(scale(t(mat)))
rownames(mat) <- top_int$symbol

n_sig <- sum(top_int$padj < PADJ)
pheatmap(mat,
         cluster_cols = FALSE, cluster_rows = TRUE,
         annotation_col = data.frame(group = meta$group, row.names = meta$sample),
         annotation_colors = list(group = group_colours),
         color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
         breaks = seq(-2.5, 2.5, length.out = 101),
         show_colnames = FALSE, fontsize_row = 8,
         main = paste0("Top 40 genes by interaction p-value (", n_sig, " with padj < ", PADJ, ")"))
```

![](../figures/heatmap-1.png)<!-- -->

# 4. Functional analysis

## GO over-representation (biological process)

The gene universe is the set of genes actually tested (non-NA `padj`),
**not** the whole genome. Using the whole genome as background inflates
enrichment for tissue-expressed pathways, a common mistake.

``` r
universe <- unique(na.omit(unlist(lapply(res_list[c("injury_female", "injury_male")],
                                         function(r) r$entrez[!is.na(r$padj)]))))

gene_sets <- list(
  female_up   = res_list$injury_female |> filter(direction == "up")   |> pull(entrez) |> na.omit() |> as.character(),
  female_down = res_list$injury_female |> filter(direction == "down") |> pull(entrez) |> na.omit() |> as.character(),
  male_up     = res_list$injury_male   |> filter(direction == "up")   |> pull(entrez) |> na.omit() |> as.character(),
  male_down   = res_list$injury_male   |> filter(direction == "down") |> pull(entrez) |> na.omit() |> as.character()
)
gene_sets <- gene_sets[lengths(gene_sets) >= 10]
lengths(gene_sets)
```

    ##   female_up female_down     male_up   male_down 
    ##         551         386        1386        1140

``` r
ora <- compareCluster(geneClusters = gene_sets, fun = "enrichGO",
                      OrgDb = org.Mm.eg.db, keyType = "ENTREZID", ont = "BP",
                      universe = universe, pvalueCutoff = 0.05, qvalueCutoff = 0.2,
                      readable = TRUE)

if (!is.null(ora) && nrow(as.data.frame(ora)) > 0) {
  ora <- clusterProfiler::simplify(ora, cutoff = 0.7)   # collapse redundant GO terms
  write_csv(as.data.frame(ora), here("results", "GO_ORA_injury_by_sex.csv"))
}
```

``` r
if (!is.null(ora) && nrow(as.data.frame(ora)) > 0) {
  dotplot(ora, showCategory = 8) +
    ggtitle("GO biological process: injury DEGs by sex and direction") +
    theme(axis.text.y = element_text(size = 8))
}
```

![](../figures/ora-dotplot-1.png)<!-- -->

## Gene set enrichment analysis (GSEA)

ORA depends on an arbitrary DEG cut-off. GSEA uses every tested gene,
ranked by the Wald statistic, so it can pick up pathways where many
genes move a little. Running it on the interaction contrast asks which
pathways respond differently in males and females.

``` r
run_gsea <- function(res) {
  r <- res |>
    filter(!is.na(stat), !is.na(entrez)) |>
    group_by(entrez) |> slice_max(abs(stat), n = 1, with_ties = FALSE) |> ungroup()
  gl <- sort(setNames(r$stat, r$entrez), decreasing = TRUE)
  gseGO(geneList = gl, OrgDb = org.Mm.eg.db, keyType = "ENTREZID", ont = "BP",
        minGSSize = 15, maxGSSize = 500, pvalueCutoff = 0.05, eps = 0,
        seed = TRUE, verbose = FALSE) |>
    setReadable(OrgDb = org.Mm.eg.db, keyType = "ENTREZID")
}

gsea_list <- lapply(res_list[c("injury_female", "injury_male", "interaction")], run_gsea)

for (nm in names(gsea_list)) {
  write_csv(as.data.frame(gsea_list[[nm]]), here("results", paste0("GSEA_GO_BP_", nm, ".csv")))
}
sapply(gsea_list, function(g) nrow(as.data.frame(g)))
```

    ## injury_female   injury_male   interaction 
    ##           665          1237          1261

``` r
for (nm in names(gsea_list)) {
  g <- gsea_list[[nm]]
  if (nrow(as.data.frame(g)) == 0) { message("No significant gene sets for ", nm); next }
  print(
    dotplot(g, showCategory = 8, split = ".sign") +
      facet_grid(. ~ .sign) +
      ggtitle(paste("GSEA GO:BP:", nm)) +
      theme(axis.text.y = element_text(size = 8))
  )
}
```

![](../figures/gsea-dotplots-1.png)<!-- -->![](../figures/gsea-dotplots-2.png)<!-- -->![](../figures/gsea-dotplots-3.png)<!-- -->

``` r
g <- gsea_list$interaction
if (nrow(as.data.frame(g)) > 0) {
  gseaplot2(g, geneSetID = 1, title = as.data.frame(g)$Description[1])
}
```

![](../figures/gsea-running-score-1.png)<!-- -->

# 5. Interpretation

**Injury has a strong effect in both sexes.** Axotomy is the main source
of variation in the data (PC1, 50%), and classic nerve-injury genes such
as *Atf3*, *Sprr1a*, *Npy*, *Gal* and *Sox11* are upregulated in females
and males.

**The core response is shared, but larger in males.** Males have more
injury DEGs than females (2,680 vs 993), and 738 genes change in the
same direction in both sexes. Injury fold changes are well correlated
between sexes (Spearman ρ = 0.68). In both sexes, GSEA shows translation
and ribosome biogenesis going up and synapse and membrane-potential
programmes going down, which fits a neuronal switch from signalling to
regeneration.

**Some genes respond differently by sex.** 183 genes have a significant
sex × injury interaction. Most of these respond more strongly in males,
especially extracellular matrix genes (*Col1a1*, *Col1a2*, *Col6a1*),
which go up after injury in males but slightly down in females. GSEA on
the interaction points the same way: ECM and adaptive immune pathways
are more induced in males.

**Limitations** - Small groups: 2 sham and 3 axotomy libraries per sex.
Sham groups are especially thin, so the higher DEG count in males may
partly reflect variability rather than biology. - One time point (24 h),
so this captures only the very early response. - Bulk tissue: changes in
cell composition (e.g. immune cell infiltration) look the same as
changes in gene expression.

# Session info

``` r
sessionInfo()
```

    ## R version 4.4.1 (2024-06-14)
    ## Platform: aarch64-apple-darwin20
    ## Running under: macOS 27.2.1
    ## 
    ## Matrix products: default
    ## BLAS:   /System/Library/Frameworks/Accelerate.framework/Versions/A/Frameworks/vecLib.framework/Versions/A/libBLAS.dylib 
    ## LAPACK: /Library/Frameworks/R.framework/Versions/4.4-arm64/Resources/lib/libRlapack.dylib;  LAPACK version 3.12.0
    ## 
    ## locale:
    ## [1] en_US.UTF-8/en_US.UTF-8/en_US.UTF-8/C/en_US.UTF-8/en_US.UTF-8
    ## 
    ## time zone: Europe/Lisbon
    ## tzcode source: internal
    ## 
    ## attached base packages:
    ## [1] stats4    stats     graphics  grDevices utils     datasets  methods   base     
    ## 
    ## other attached packages:
    ##  [1] org.Mm.eg.db_3.20.0         AnnotationDbi_1.68.0        enrichplot_1.26.6           clusterProfiler_4.14.6     
    ##  [5] tximport_1.34.0             DESeq2_1.46.0               SummarizedExperiment_1.36.0 Biobase_2.66.0             
    ##  [9] MatrixGenerics_1.18.1       matrixStats_1.5.0           GenomicRanges_1.58.0        GenomeInfoDb_1.42.3        
    ## [13] IRanges_2.40.1              S4Vectors_0.44.0            BiocGenerics_0.52.0         RColorBrewer_1.1-3         
    ## [17] pheatmap_1.0.13             ggrepel_0.9.8               ggplot2_4.0.2               tibble_3.3.1               
    ## [21] readr_2.2.0                 tidyr_1.3.2                 dplyr_1.2.0                 here_1.0.2                 
    ## 
    ## loaded via a namespace (and not attached):
    ##   [1] rstudioapi_0.19.0       jsonlite_2.0.0          magrittr_2.0.5          ggtangle_0.1.5          farver_2.1.2           
    ##   [6] rmarkdown_2.32          fs_2.1.0                zlibbioc_1.52.0         vctrs_0.7.3             memoise_2.0.1          
    ##  [11] ggtree_3.14.0           htmltools_0.5.9         S4Arrays_1.6.0          SparseArray_1.6.2       gridGraphics_0.5-1     
    ##  [16] sass_0.4.10             bslib_0.12.0            plyr_1.8.9              cachem_1.1.0            igraph_2.2.2           
    ##  [21] lifecycle_1.0.5         pkgconfig_2.0.3         Matrix_1.7-5            R6_2.6.1                fastmap_1.2.0          
    ##  [26] gson_0.2.2              GenomeInfoDbData_1.2.13 digest_0.6.39           numDeriv_2016.8-1.1     aplot_0.3.2            
    ##  [31] colorspace_2.1-4        patchwork_1.3.2         rprojroot_2.1.1         RSQLite_3.53.3          labeling_0.4.3         
    ##  [36] httr_1.4.9              abind_1.4-8             compiler_4.4.1          bit64_4.8.6             withr_3.0.3            
    ##  [41] S7_0.2.1                BiocParallel_1.40.2     DBI_1.3.0               R.utils_2.13.0          MASS_7.3-66            
    ##  [46] rappdirs_0.3.4          DelayedArray_0.32.0     tools_4.4.1             otel_0.3.0              ape_5.8-1              
    ##  [51] R.oo_1.27.1             glue_1.8.1              nlme_3.1-168            GOSemSim_2.32.0         grid_4.4.1             
    ##  [56] reshape2_1.4.5          fgsea_1.32.4            generics_0.1.4          gtable_0.3.6            tzdb_0.5.0             
    ##  [61] R.methodsS3_1.8.2       data.table_1.18.6.1     hms_1.1.4               utf8_1.2.6              XVector_0.46.0         
    ##  [66] pillar_1.11.1           stringr_1.6.0           yulab.utils_0.2.6       emdbook_1.3.14          vroom_1.7.1            
    ##  [71] splines_4.4.1           treeio_1.30.0           lattice_0.23-1          bit_4.6.0               tidyselect_1.2.1       
    ##  [76] GO.db_3.20.0            locfit_1.5-9.12         Biostrings_2.74.1       knitr_1.52              xfun_0.62              
    ##  [81] stringi_1.8.9           UCSC.utils_1.2.0        lazyeval_0.2.3          ggfun_0.2.2             yaml_2.3.12            
    ##  [86] evaluate_1.0.5          codetools_0.2-20        bbmle_1.0.26            qvalue_2.38.0           ggplotify_0.1.4        
    ##  [91] cli_3.6.6               jquerylib_0.1.4         dichromat_2.0-1         Rcpp_1.1.2              coda_0.19-4.1          
    ##  [96] png_0.1-9               bdsmatrix_1.3-7         parallel_4.4.1          blob_1.3.0              DOSE_4.0.1             
    ## [101] mvtnorm_1.3-6           apeglm_1.28.0           tidytree_0.4.9          scales_1.4.0            purrr_1.2.2            
    ## [106] crayon_1.5.3            rlang_1.3.0             cowplot_1.2.0           fastmatch_1.1-8         KEGGREST_1.46.0
