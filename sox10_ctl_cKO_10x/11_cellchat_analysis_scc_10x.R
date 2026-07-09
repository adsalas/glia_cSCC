######  Cellchat analysis using as relevant genes the DE genes retrieved by the scvi pipeline   ##########

# Load the libraries ----
library(SingleCellExperiment)
library(CellChat)
library(dplyr)

options(stringsAsFactors = FALSE)

# Define the directories ----
pathObjects = "path/to/objects/" # where objects are to be saved

# Import the objects ----
scc.sce <- readRDS(paste0(pathObjects, "sce.sox10.scc.scvi.RDS"))


# Filter out cell populations with less than 10 cells in at least one group ----
coldata <- colData(scc.sce) %>% as.data.frame()
cell.freq <- table(scc.sce$cell.ann.collapsed, scc.sce$condition) %>% as.data.frame()
colnames(cell.freq) <- c('cluster','group', 'frequency')
clust.keep.1 <- cell.freq %>% filter(group == "CTRL" & frequency > 10) %>% pull(cluster)
clust.keep.2 <- cell.freq %>% filter(group == "Glia cKO" & frequency > 10) %>% pull(cluster)
clust.keep <- intersect(clust.keep.1, clust.keep.2)
cells.keep <- coldata %>% filter(cell.ann.collapsed %in% clust.keep) %>% rownames()
coldata <- coldata[cells.keep, ]

scc.sce <- scc.sce[ , cells.keep]
scc.sce$cell.ann.collapsed <- droplevels(scc.sce$cell.ann.collapsed)
scc.sce$cell.ann.collapsed %>% levels()

gc()


# CellChat analysis with the collapsed cluster annotations ----
## CTL samples ----
# Subset the sce object ----
my.cells <- coldata %>% filter(condition == "CTRL") %>% rownames()
scc.sce.sub <- scc.sce[ , my.cells]
## Create the cellchat Object ----
# Using the clusters partition for the CellChat
cellchat <- createCellChat(object = scc.sce.sub, group.by = "cell.ann.collapsed")

rm(scc.sce.sub)
gc()

# Remove unused levels
cellchat@idents <- droplevels(cellchat@idents, exclude = setdiff(levels(cellchat@idents),unique(cellchat@idents)))
cellchat@meta$cell.ann.collapsed <- droplevels(cellchat@meta$cell.ann.collapsed, exclude = setdiff(levels(cellchat@meta$cell.ann.collapsed),unique(cellchat@meta$cell.ann.collapsed)))
levels(cellchat@idents)
# Set the ligand-receptor interaction database
CellChatDB <-  CellChatDB.mouse 
# Use all CellChatDB for cell-cell communication analysis
CellChatDB.use <- CellChatDB
# Set the used database in the object
cellchat@DB <- CellChatDB.use

# rm(scc.sce)
gc()

# Preprocessing of the object
# Subset the expression data of signaling genes for saving computation cost
cellchat <- subsetData(cellchat)


# Import the output from scvi DGE analysis ----
deg_scvi <- read.csv(paste0(pathObjects, "dge_sox10_CTL_samples_scvi_fdr_05.csv"))
# Rename the column with the gene names
colnames(deg_scvi)[1] <- "genes"
deg_scvi %>% head()

# Assign the features based on the DGE output from scvi
# Retrieving only up-regulated genes
my.degs <- deg_scvi %>% filter(is_de_fdr_0.05 == "True" & lfc_mean > 0) %>% pull(genes) %>% unique()
my.degs %>% length()
# Change the ensembl IDs to Symbol
genes.df <- rowData(scc.sce) %>% as.data.frame()
rownames(genes.df) <-  genes.df$ID
genes.df <- genes.df[my.degs, ]
my.degs <- genes.df$Symbol

# Transferring the gene names from the scvi DGE output to the features slot
cellchat@var.features <- list(features= my.degs)
cellchat@var.features

# Run this after adding the features in the cellchat object
cellchat <- identifyOverExpressedInteractions(cellchat)

# Infer cell-cell communication network
# Compute the communication probability and infer cellular communication network
cellchat <- computeCommunProb(cellchat, 
                              population.size = TRUE # for unsorted single-cell transcriptomes
                              )
# Filter out the cell-cell communication if there are only few number of cells in certain cell groups
cellchat <- filterCommunication(cellchat, min.cells = 10)
# Infer the cell-cell communication at a signaling pathway level
cellchat <- computeCommunProbPathway(cellchat)
# Calculate the aggregated cell-cell communication network
cellchat <- aggregateNet(cellchat) 
# Compute the network centrality scores
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")

gc()

# Save the cellchat object
# saveRDS(cellchat, paste0(pathObjects, "cellchat_10x_scc_wt_final_ann.RDS"))
saveRDS(cellchat, paste0(pathObjects, "cellchat_10x_scc_CTL_collapsed_ann.RDS"))

rm(cellchat)
gc()


## cKO samples ----
# Subset the sce object ----
my.cells <- coldata %>% filter(condition == "Glia cKO") %>% rownames()
scc.sce.sub <- scc.sce[ , my.cells]
## Create the cellchat Object ----
# Using the clusters partition for the CellChat
cellchat <- createCellChat(object = scc.sce.sub, group.by = "cell.ann.collapsed")

rm(scc.sce.sub, scc.sce)
gc()

# Remove unused levels
cellchat@idents <- droplevels(cellchat@idents, exclude = setdiff(levels(cellchat@idents),unique(cellchat@idents)))
cellchat@meta$cell.ann.collapsed <- droplevels(cellchat@meta$cell.ann.collapsed, exclude = setdiff(levels(cellchat@meta$cell.ann.collapsed),unique(cellchat@meta$cell.ann.collapsed)))
levels(cellchat@idents)
# Set the ligand-receptor interaction database
CellChatDB <-  CellChatDB.mouse 
# Use all CellChatDB for cell-cell communication analysis
CellChatDB.use <- CellChatDB
# Set the used database in the object
cellchat@DB <- CellChatDB.use

gc()

# Preprocessing of the object
# Subset the expression data of signaling genes for saving computation cost
cellchat <- subsetData(cellchat)


# Import the output from scvi DGE analysis ----
deg_scvi <- read.csv(paste0(pathObjects, "dge_sox10_cKO_samples_scvi_fdr_05.csv"))
# Rename the column with the gene names
colnames(deg_scvi)[1] <- "genes"
deg_scvi %>% head()

# Assign the features based on the DGE output from scvi
# Retrieving only up-regulated genes
my.degs <- deg_scvi %>% filter(is_de_fdr_0.05 == "True" & lfc_mean > 0) %>% pull(genes) %>% unique()
my.degs %>% length()
# Change the ensembl IDs to Symbol
genes.df <- rowData(scc.sce) %>% as.data.frame()
rownames(genes.df) <-  genes.df$ID
genes.df <- genes.df[my.degs, ]
my.degs <- genes.df$Symbol

# Transferring the gene names from the scvi DGE output to the features slot
cellchat@var.features <- list(features= my.degs)
cellchat@var.features

# Run this after adding the features in the cellchat object
cellchat <- identifyOverExpressedInteractions(cellchat)

# Infer cell-cell communication network
# Compute the communication probability and infer cellular communication network
cellchat <- computeCommunProb(cellchat, 
                              population.size = TRUE # for unsorted single-cell transcriptomes
)
# Filter out the cell-cell communication if there are only few number of cells in certain cell groups
cellchat <- filterCommunication(cellchat, min.cells = 10)
# Infer the cell-cell communication at a signaling pathway level
cellchat <- computeCommunProbPathway(cellchat)
# Calculate the aggregated cell-cell communication network
cellchat <- aggregateNet(cellchat) 
# Compute the network centrality scores
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")

gc()

# Save the cellchat object
# saveRDS(cellchat, paste0(pathObjects, "cellchat_10x_scc_wt_final_ann.RDS"))
saveRDS(cellchat, paste0(pathObjects, "cellchat_10x_scc_cKO_collapsed_ann.RDS"))

rm(cellchat)
gc()

# # Retrieve the session info
# sessionInfo()
# 
# R version 4.2.3 (2023-03-15)
# Platform: x86_64-conda-linux-gnu (64-bit)
# Running under: Ubuntu 24.04.4 LTS
# 
# Matrix products: default
# BLAS/LAPACK: /home/adrsal/data/conda/envs/Seurat_4.2/lib/libopenblasp-r0.3.25.so
# 
# Random number generation:
#   RNG:     Mersenne-Twister
# Normal:  Inversion
# Sample:  Rounding
# 
# locale:
#   [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8
# [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8
# [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C
# [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C
# 
# attached base packages:
#   [1] stats4    stats     graphics  grDevices utils     datasets  methods
# [8] base
# 
# other attached packages:
#   [1] CellChat_1.6.1              ggplot2_3.5.1
# [3] igraph_2.0.3                dplyr_1.1.4
# [5] SingleCellExperiment_1.20.1 SummarizedExperiment_1.28.0
# [7] Biobase_2.58.0              GenomicRanges_1.50.0
# [9] GenomeInfoDb_1.34.9         IRanges_2.32.0
# [11] S4Vectors_0.36.0            BiocGenerics_0.44.0
# [13] MatrixGenerics_1.10.0       matrixStats_1.1.0
# 
# loaded via a namespace (and not attached):
#   [1] bitops_1.0-7           doParallel_1.0.17      RColorBrewer_1.1-3
# [4] tools_4.2.3            backports_1.5.0        irlba_2.3.5.1
# [7] utf8_1.2.4             R6_2.5.1               colorspace_2.1-0
# [10] GetoptLong_1.0.5       withr_3.0.0            tidyselect_1.2.1
# [13] compiler_4.2.3         cli_3.6.3              BiocNeighbors_1.16.0
# [16] network_1.19.0         DelayedArray_0.24.0    scales_1.3.0
# [19] pbapply_1.7-2          NMF_0.28               systemfonts_1.1.0
# [22] stringr_1.5.1          digest_0.6.36          svglite_2.1.3
# [25] XVector_0.38.0         pkgconfig_2.0.3        parallelly_1.37.1
# [28] rlang_1.1.4            GlobalOptions_0.1.2    FNN_1.1.4
# [31] shape_1.4.6.1          generics_0.1.3         jsonlite_1.8.8
# [34] statnet.common_4.11.0  BiocParallel_1.32.5    car_3.1-3
# [37] RCurl_1.98-1.14        magrittr_2.0.3         ggnetwork_0.5.13
# [40] GenomeInfoDbData_1.2.9 Formula_1.2-5          patchwork_1.2.0
# [43] Matrix_1.6-5           Rcpp_1.0.12            munsell_0.5.1
# [46] fansi_1.0.6            abind_1.4-5            reticulate_1.38.0
# [49] lifecycle_1.0.4        stringi_1.8.4          ggalluvial_0.12.5
# [52] carData_3.0-5          zlibbioc_1.44.0        plyr_1.8.9
# [55] grid_4.2.3             parallel_4.2.3         listenv_0.9.1
# [58] ggrepel_0.9.5          crayon_1.5.3           lattice_0.22-6
# [61] cowplot_1.1.3          circlize_0.4.16        sna_2.8
# [64] ComplexHeatmap_2.14.0  pillar_1.9.0           ggpubr_0.6.0
# [67] rjson_0.2.23           ggsignif_0.6.4         rngtools_1.5.2
# [70] future.apply_1.11.2    reshape2_1.4.4         codetools_0.2-20
# [73] glue_1.7.0             BiocManager_1.30.25    png_0.1-8
# [76] vctrs_0.6.5            foreach_1.5.2          gtable_0.3.5
# [79] purrr_1.0.2            tidyr_1.3.1            clue_0.3-66
# [82] future_1.33.2          gridBase_0.4-7         broom_1.0.7
# [85] RSpectra_0.16-2        coda_0.19-4.1          rstatix_0.7.2
# [88] tibble_3.2.1           iterators_1.0.14       registry_0.5-1
# [91] cluster_2.1.6          globals_0.16.3

