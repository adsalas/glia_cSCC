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
m2 <- read10xCounts(paste0(pathData, "o25223_1_2-20_BB2679_SOX10WT_UV/filtered_feature_bc_matrix/", 
                    sample.names = "BB2679_SOX10WT_UV", col.names=TRUE))
m4 <- read10xCounts(paste0(pathData,"o25223_1_4-22_SD4044_SOX10WT_UV/filtered_feature_bc_matrix/", 
                    sample.names = "SD4044_SOX10WT_UV", col.names=TRUE))

# Format the cell and gene names ----
# Change the colnames
colnames(m2) <- paste0(m2$Sample, "_", m2$Barcode)
colnames(m2@assays@data$counts) <- colnames(m2)
colnames(m4) <- paste0(m4$Sample, "_", m4$Barcode)
colnames(m4@assays@data$counts) <- colnames(m4)
# Change the row names from Ensembl Id to Symbol
rownames(m2) <- rowData(m2)$Symbol
rownames(m2@assays@data$counts) <- rowData(m2)$Symbol
rownames(m4) <- rowData(m4)$Symbol
rownames(m4@assays@data$counts) <- rowData(m4)$Symbol

# Perform QC ----
# Estimate the number of genes detected and mitochondrial percentage
m2 <- addPerCellQC(m2,
                   percent.top = 100, 
                   subsets = list(Mito = grep("^mt-", rowData(m2)$Symbol)))
m4 <- addPerCellQC(m4,
                   percent.top = 100, 
                   subsets = list(Mito = grep("^mt-", rowData(m4)$Symbol)))

# Perform dataset specific cells filtering ----
# Check for the distribution of the mitochondrial percentage in each sample
plot(m2$subsets_Mito_percent, m2$sum, main= unique(m2$Sample))
abline(v = 20, col= "blue", lwd= 2)
plot(m4$subsets_Mito_percent, m4$sum, main= unique(m4$Sample))
abline(v = 20, col= "blue", lwd= 2)

# Check for the min and max features detected in each sample
hist(m2$detected, breaks = 1000, main= unique(m2$Sample))
abline(v = 300, col= "blue", lwd= 2)
abline(v = 6000, col= "purple", lwd= 2)
hist(m4$detected, breaks = 1000, main= unique(m4$Sample))
abline(v = 300, col= "blue", lwd= 2)
abline(v = 7500, col= "purple", lwd= 2)

# Identify the cells that pass the filtering
m2$passed <- FALSE
m4$passed <- FALSE

m2[ , m2$subsets_Mito_percent < 20 & m2$detected < 6000]$passed <- TRUE
m4[ , m4$subsets_Mito_percent < 20 & m4$detected < 7500]$passed <- TRUE

# Combine the datasets
data.comb <- cbind(
  m2,
  m4
)

data.comb

# Filter the dataset based on max number of features and mitochondrial genes percentage
data.comb <- data.comb[ , colData(data.comb)$passed]
# Filter the dataset by min number of features
data.comb$keep <- data.comb$detected > 300

# NOTES:
#      Processing of the samples was performed together with 2 cKO samples in case
#      they will be used for comparative analysis in the future. For this the 
#      pre-processing included:
#           1. combining the filtered objects and selecting the genes to be
#              kept based on their expression in at least 2 cells
# 
#     For the current analysis only the ctl samples are used, so we provide the 
#     set of genes that were kept in the combined analysis so that the ctl 
#     samples can be filtered using those genes. If processed alone, the set of
#     remaining genes differ slightly but considerably
# 
#     The cKO samples were also filtered based on sample specific parameters 
#     (number of detected genes and mitochondrial percentage) before being
#     combined with the ctl
# 
#     For completeness we add below the code used for pre-processing and
#     filtering the combined object
# 

# # Combine the datasets
# data.comb <- cbind(
#   m1, 
#   m2, 
#   m3, 
#   m4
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
# # Remove genes expressed in less than X number of cells
# keep_feature <- nexprs(
#   data.comb[,colData(data.comb)$keep], 
#   byrow = TRUE, 
#   detection_limit = 1, 
#   BPPARAM = bpp
# ) >= 2
# 
# rowData(data.comb)$use <- keep_feature
# 
# Save the genes information for the filtering
# saveRDS(rowData(data.comb), paste0(pathObjects,"scc_10x_genes_for_integration.RDS"))
# 
# # Filter the dataset
# sce.SCC <- data.comb[rowData(data.comb)$use, colData(data.comb)$keep]
# sce.SCC

# Import the set of genes kept after filtering
genes.kept <- readRDS(paste0(pathObjects,"scc_10x_genes_for_integration.RDS"))
genes.kept %>% head()
# Check the rowData of the current unfiltered object
data.comb.genes <- data.comb %>% rowData()
data.comb.genes %>% head()
# Confirm the data matches in dimensions and the genes match in order
genes.kept %>% dim()
data.comb.genes %>% dim()
all(genes.kept$ID == data.comb.genes$ID)

# Filter the dataset
sce.SCC <- data.comb[genes.kept$use, colData(data.comb)$keep]
sce.SCC


# Add the metadata (possible co-variables to correct for) ----
# Import the metadata
metadata <- readxl::read_xlsx(paste0(pathData,"metadata_10x_ctl.xlsx"))
# Adding the information to the object
colData(sce.SCC)
sce.SCC$Processing_batch <- "NA"
sce.SCC$Location <- "NA"
metadata
colData(sce.SCC)[grep(metadata$Sample[1], colData(sce.SCC)$Sample, value = F), ]$Processing_batch <- metadata$Processing_batch[1]
colData(sce.SCC)[grep(metadata$Sample[1], colData(sce.SCC)$Sample, value = F), ]$Location <- metadata$Location[1]
colData(sce.SCC)[grep(metadata$Sample[2], colData(sce.SCC)$Sample, value = F), ]$Processing_batch <- metadata$Processing_batch[2]
colData(sce.SCC)[grep(metadata$Sample[2], colData(sce.SCC)$Sample, value = F), ]$Location <- metadata$Location[2]

colData(sce.SCC)

# Save the pre-processed base SingleCellExperiment object
saveRDS(sce.SCC, paste0(pathObjects, "sce_10x_scc_ctl.RDS"))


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
# [7] R6_2.5.1                  cellranger_1.1.0          pillar_1.9.0              sparseMatrixStats_1.10.0  zlibbioc_1.44.0           rlang_1.1.4              
# [13] readxl_1.4.3              rstudioapi_0.17.1         irlba_2.3.5.1             R.oo_1.26.0               R.utils_2.12.3            Matrix_1.6-1             
# [19] BiocNeighbors_1.16.0      RCurl_1.98-1.16           munsell_0.5.1             beachmat_2.14.2           DelayedArray_0.24.0       HDF5Array_1.26.0         
# [25] compiler_4.2.3            vipor_0.4.7               BiocSingular_1.14.0       pkgconfig_2.0.3           ggbeeswarm_0.7.2          tidyselect_1.2.1         
# [31] tibble_3.2.1              gridExtra_2.3             GenomeInfoDbData_1.2.9    edgeR_3.40.2              codetools_0.2-20          fansi_1.0.6              
# [37] viridisLite_0.4.2         withr_3.0.1               R.methodsS3_1.8.2         bitops_1.0-9              rhdf5filters_1.10.1       grid_4.2.3               
# [43] gtable_0.3.5              lifecycle_1.0.4           magrittr_2.0.3            dqrng_0.4.1               scales_1.3.0              ScaledMatrix_1.6.0       
# [49] cli_3.6.3                 XVector_0.38.0            viridis_0.6.5             limma_3.54.2              DelayedMatrixStats_1.20.0 generics_0.1.3           
# [55] vctrs_0.6.5               Rhdf5lib_1.20.0           tools_4.2.3               glue_1.8.0                beeswarm_0.4.0            parallel_4.2.3           
# [61] rhdf5_2.42.1              colorspace_2.1-1  


