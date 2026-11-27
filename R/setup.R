# Install everything the notebook needs. Run once:
#   source("R/setup.R")
# Optional (recommended for a portfolio repo): after the notebook runs cleanly,
# run renv::init() and commit renv.lock so others get the exact same versions.

cran_pkgs <- c("BiocManager", "here", "dplyr", "tidyr", "readr", "tibble",
               "ggplot2", "ggrepel", "pheatmap", "RColorBrewer",
               "rmarkdown", "knitr")
bioc_pkgs <- c("DESeq2", "tximport", "apeglm", "clusterProfiler", "enrichplot", "org.Mm.eg.db")

new_cran <- setdiff(cran_pkgs, rownames(installed.packages()))
if (length(new_cran)) install.packages(new_cran)

new_bioc <- setdiff(bioc_pkgs, rownames(installed.packages()))
if (length(new_bioc)) BiocManager::install(new_bioc, update = FALSE, ask = FALSE)

message("All packages installed.")
