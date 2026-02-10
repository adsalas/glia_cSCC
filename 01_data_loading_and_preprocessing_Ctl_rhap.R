########   Data loading and pre-processing  ##########

# Load the libraries ----
library(scater)
library(DropletUtils)
library(dplyr)
library(BiocParallel)

# Define the directories ----
pathData = "path/to/data/" # where data is located
pathObjects = "path/to/objects/" # where objects are to be saved


# Read the files in ----
ctl.data <- read10xCounts(paste0(pathData,"357151_1-CTL_D5_RSEC_MolsPerCell_MEX/", 
                          sample.names = "rhapsody_SOX10WT_UV", col.names=TRUE))

# Format the cell and gene names ----
# Change the colnames
colnames(ctl.data) <- paste0(ctl.data$Sample, "_", ctl.data$Barcode)
colnames(ctl.data@assays@data$counts) <- colnames(ctl.data)
# Change the row names from Ensembl Id to Symbol
rownames(ctl.data) <- rowData(ctl.data)$Symbol
rownames(ctl.data@assays@data$counts) <- rowData(ctl.data)$Symbol
ctl.data@assays@data$counts[1:10, 1:5]

# Perform QC ----
# Estimate the number of genes detected and mitochondrial percentage
ctl.data <- addPerCellQC(ctl.data,
                   percent.top = 100, 
                   subsets = list(Mito = grep("^mt-", rowData(ctl.data)$Symbol)))

# Perform dataset specific cells filtering ----
# Check for the distribution of the mitochondrial percentage in each sample
plot(ctl.data$subsets_Mito_percent, ctl.data$sum, main= unique(ctl.data$Sample))
abline(v = 25, col= "blue", lwd= 2)

# Check for the min and max features detected in each sample
hist(ctl.data$detected, breaks = 1000, main= unique(ctl.data$Sample))
abline(v = 300, col= "blue", lwd= 2)
abline(v = 5000, col= "purple", lwd= 2)

# Identify the cells that pass the filtering
ctl.data$passed <- FALSE

ctl.data[ , ctl.data$subsets_Mito_percent < 25 & ctl.data$detected < 5000]$passed <- TRUE

# Filter the dataset based on max number of features and mitochondrial genes percentage
ctl.data <- ctl.data[ , colData(ctl.data)$passed]
# Filter the dataset by min number of features
ctl.data$keep <- ctl.data$detected > 300

# NOTES:
#      Processing of the sample was performed together with a cKO sample in case
#      they will be used for comparative analysis in the future. For this the 
#      pre-processing included:
#           1. selecting the shared genes between the 2 samples
#           2. filtering the objects based on the set of shared genes
#           3. combining the filtered objects and selecting the genes to be
#              kept based on their expression in at least 2 cells
# 
#     For the current analysis only the ctl sample is used, so we provide the 
#     set of genes that were kept in the combined analysis so that the ctl 
#     sample can be filtered using those genes. If processed alone, the set of
#     remaining genes differ slightly but considerably
# 
#     The cKO sample was also filtered based on sample specific parameters 
#     (number of detected genes and mitochondrial percentage) before being
#     combined with the ctl
# 
#     For completeness we add below the code used for pre-processing and
#     filtering the combined object after subseting each sample by the common genes
# 
# # Filter the data based on the shared genes between samples
# ctl.data.ft <- ctl.data[rowData(ctl.data)$Symbol %in% common.genes, ]
# ctl.data.ft %>% dim()
# ko.data.ft <- ko.data[rowData(ko.data)$Symbol %in% common.genes, ]
# ko.data.ft %>% dim()
# 
# # Combine the datasets
# data.comb <- cbind(
#   ctl.data.ft,
#   ko.data.ft
# )
# 
# data.comb
# 
# # Perform further filtering
# # Set the seed and BiocParallel parameters
# set.seed(123)
# bpp <- MulticoreParam(16)
# 
# # Filter the combined datasets based on max number of features and mitochondrial genes percentage
# data.comb <- data.comb[ , colData(data.comb)$passed]
# # Filtering the combined dataset by min number of features
# data.comb$keep <- data.comb$detected > 300 
# Remove genes expressed in less than X number of cells
# keep_feature <- nexprs(
#   data.comb[,colData(data.comb)$keep], 
#   byrow = TRUE, 
#   detection_limit = 1, 
#   BPPARAM = bpp
# ) >= 2
# 
# rowData(data.comb)$use <- keep_feature
# 
# Filter the dataset
# rhap.scc <- data.comb[rowData(data.comb)$use, colData(data.comb)$keep]

# Import the set of genes kept after filtering
genes.kept <- readRDS(paste0(pathObjects, "scc_rhap_genes_for_integration.RDS"))
genes.kept %>% length()

# Filter the dataset
ctl.data <- ctl.data[genes.kept, colData(ctl.data)$keep]
rhap.scc <- ctl.data

# Add the metadata (possible co-variables to correct for) ----
# Adding the information to the object
colData(rhap.scc)
rhap.scc$Processing_batch <- "C"
rhap.scc$Location <- "CollabLab"

colData(rhap.scc)

# Save the pre-processed base SingleCellExperiment object
saveRDS(rhap.scc, paste0(pathObjects, "sce_rhap_scc_ctl.RDS"))


# Session info
# sessionInfo()
# 
# R version 4.2.3 (2023-03-15)
# Platform: x86_64-apple-darwin13.4.0 (64-bit)
# Running under: macOS 15.1.1
# 
# Matrix products: default
# LAPACK: /Users/asalas/opt/anaconda3/envs/r_env/lib/libopenblasp-r0.3.23.dylib
# 
# locale:
#   [1] en_US.UTF-8/en_US.UTF-8/en_US.UTF-8/C/en_US.UTF-8/en_US.UTF-8
# 
# attached base packages:
#   [1] stats4    stats     graphics  grDevices utils     datasets  methods   base     
# 
# other attached packages:
#   [1] BiocParallel_1.32.6         dplyr_1.1.4                 DropletUtils_1.18.1         scater_1.26.1               ggplot2_3.5.1               scuttle_1.8.4              
# [7] SingleCellExperiment_1.20.1 SummarizedExperiment_1.28.0 Biobase_2.58.0              GenomicRanges_1.50.2        GenomeInfoDb_1.34.9         IRanges_2.32.0             
# [13] S4Vectors_0.36.2            BiocGenerics_0.44.0         MatrixGenerics_1.10.0       matrixStats_1.4.1          
# 
# loaded via a namespace (and not attached):
#   [1] locfit_1.5-9.10           ggrepel_0.9.6             Rcpp_1.0.13               rsvd_1.0.5                lattice_0.22-6            utf8_1.2.4               
# [7] R6_2.5.1                  pillar_1.9.0              sparseMatrixStats_1.10.0  zlibbioc_1.44.0           rlang_1.1.4               rstudioapi_0.17.1        
# [13] irlba_2.3.5.1             R.oo_1.26.0               R.utils_2.12.3            Matrix_1.6-1              BiocNeighbors_1.16.0      RCurl_1.98-1.16          
# [19] munsell_0.5.1             beachmat_2.14.2           DelayedArray_0.24.0       HDF5Array_1.26.0          compiler_4.2.3            vipor_0.4.7              
# [25] BiocSingular_1.14.0       pkgconfig_2.0.3           ggbeeswarm_0.7.2          tidyselect_1.2.1          tibble_3.2.1              gridExtra_2.3            
# [31] GenomeInfoDbData_1.2.9    edgeR_3.40.2              codetools_0.2-20          fansi_1.0.6               viridisLite_0.4.2         withr_3.0.1              
# [37] R.methodsS3_1.8.2         bitops_1.0-9              rhdf5filters_1.10.1       grid_4.2.3                gtable_0.3.5              lifecycle_1.0.4          
# [43] magrittr_2.0.3            dqrng_0.4.1               scales_1.3.0              ScaledMatrix_1.6.0        cli_3.6.3                 XVector_0.38.0           
# [49] viridis_0.6.5             limma_3.54.2              DelayedMatrixStats_1.20.0 generics_0.1.3            vctrs_0.6.5               Rhdf5lib_1.20.0          
# [55] tools_4.2.3               glue_1.8.0                beeswarm_0.4.0            parallel_4.2.3            colorspace_2.1-1          rhdf5_2.42.1 





