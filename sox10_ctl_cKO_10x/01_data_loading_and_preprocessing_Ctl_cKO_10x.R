########   Data loading and pre-processing  ##########


# Load the libraries ----
library(scater)
library(scDblFinder)
library(DropletUtils)
library(BiocParallel)

# Define the directories ----
pathData = "path/to/data/" # where input data has been stored
pathObjects = "path/to/objects/" # where objects are to be saved


# Read the files in ----
m1 <- read10xCounts(paste0(pathData, "o25223_1_1-19_BB2655_SOX10cKO_UV/filtered_feature_bc_matrix/"), 
                    sample.names = "BB2655_SOX10cKO_UV", col.names=TRUE)
m2 <- read10xCounts(paste0(pathData, "o25223_1_2-20_BB2679_SOX10WT_UV/filtered_feature_bc_matrix/"), 
                    sample.names = "BB2679_SOX10WT_UV", col.names=TRUE)
m3 <- read10xCounts(paste0(pathData, "o25223_1_3-21_BB2757_SOX10cKO_UV/filtered_feature_bc_matrix/"), 
                    sample.names = "BB2757_SOX10cKO_UV", col.names=TRUE)
m4 <- read10xCounts(paste0(pathData, "o25223_1_4-22_SD4044_SOX10WT_UV/filtered_feature_bc_matrix/"), 
                    sample.names = "SD4044_SOX10WT_UV", col.names=TRUE)

# Format the cell and gene names ----
# Change the colnames
colnames(m1) <- paste0(m1$Sample, "_", m1$Barcode)
colnames(m1@assays@data$counts) <- colnames(m1)
colnames(m2) <- paste0(m2$Sample, "_", m2$Barcode)
colnames(m2@assays@data$counts) <- colnames(m2)
colnames(m3) <- paste0(m3$Sample, "_", m3$Barcode)
colnames(m3@assays@data$counts) <- colnames(m3)
colnames(m4) <- paste0(m4$Sample, "_", m4$Barcode)
colnames(m4@assays@data$counts) <- colnames(m4)
# Change the row names from Ensembl Id to Symbol
rownames(m1) <- rowData(m1)$Symbol
rownames(m1@assays@data$counts) <- rowData(m1)$Symbol
rownames(m2) <- rowData(m2)$Symbol
rownames(m2@assays@data$counts) <- rowData(m2)$Symbol
rownames(m3) <- rowData(m3)$Symbol
rownames(m3@assays@data$counts) <- rowData(m3)$Symbol
rownames(m4) <- rowData(m4)$Symbol
rownames(m4@assays@data$counts) <- rowData(m4)$Symbol

# Perform QC ----
# Estimate the number of genes detected and mitochondrial percentage
m1 <- addPerCellQC(m1,
                   percent.top = 100, 
                   subsets = list(Mito = grep("^mt-", rowData(m1)$Symbol)))
m2 <- addPerCellQC(m2,
                   percent.top = 100, 
                   subsets = list(Mito = grep("^mt-", rowData(m2)$Symbol)))
m3 <- addPerCellQC(m3,
                   percent.top = 100, 
                   subsets = list(Mito = grep("^mt-", rowData(m3)$Symbol)))
m4 <- addPerCellQC(m4,
                   percent.top = 100, 
                   subsets = list(Mito = grep("^mt-", rowData(m4)$Symbol)))

# Perform dataset specific cells filtering ----
mcols(m1)$use <- NULL
mcols(m2)$use <- NULL
mcols(m3)$use <- NULL
mcols(m4)$use <- NULL

# Check for the distribution of the mitochondrial percentage in each sample
plot(m1$subsets_Mito_percent, m1$sum, main= unique(m1$Sample))
abline(v = 15, col= "blue", lwd= 2)
plot(m2$subsets_Mito_percent, m2$sum, main= unique(m2$Sample))
abline(v = 20, col= "blue", lwd= 2)
plot(m3$subsets_Mito_percent, m3$sum, main= unique(m3$Sample))
abline(v = 15, col= "blue", lwd= 2)
plot(m4$subsets_Mito_percent, m4$sum, main= unique(m4$Sample))
abline(v = 20, col= "blue", lwd= 2)

# Check for the min and max features detected in each sample
hist(m1$detected, breaks = 1000, main= unique(m1$Sample))
abline(v = 300, col= "blue", lwd= 2)
abline(v = 6500, col= "purple", lwd= 2)
hist(m2$detected, breaks = 1000, main= unique(m2$Sample))
abline(v = 300, col= "blue", lwd= 2)
abline(v = 6000, col= "purple", lwd= 2)
hist(m3$detected, breaks = 1000, main= unique(m3$Sample))
abline(v = 300, col= "blue", lwd= 2)
abline(v = 7500, col= "purple", lwd= 2)
hist(m4$detected, breaks = 1000, main= unique(m4$Sample))
abline(v = 300, col= "blue", lwd= 2)
abline(v = 7500, col= "purple", lwd= 2)

# Identify the cells that pass the filtering
m1$passed <- FALSE
m2$passed <- FALSE
m3$passed <- FALSE
m4$passed <- FALSE

m1[ , m1$subsets_Mito_percent < 15 & m1$detected < 6500]$passed <- TRUE
m2[ , m2$subsets_Mito_percent < 20 & m2$detected < 6000]$passed <- TRUE
m3[ , m3$subsets_Mito_percent < 15 & m3$detected < 7500]$passed <- TRUE
m4[ , m4$subsets_Mito_percent < 20 & m4$detected < 7500]$passed <- TRUE

# Combine the datasets
m.all <- cbind(
  m1, 
  m2, 
  m3, 
  m4
)

m.all

# Perform the doublet finding
# Set the multicore parameter
bpp <- MulticoreParam(16)
# Find the doublets
m.all <- scDblFinder(m.all, 
                     samples = "Sample", 
                     BPPARAM = bpp)

# Filter the combined datasets based on max number of features and mitochondrial genes percentage
m.all <- m.all[ , colData(m.all)$passed]
# Filter the combined dataset by min number of features and status (singlet)
m.all$keep <- m.all$detected > 300 & m.all$scDblFinder.class == "singlet"
# Remove genes expressed in less than X number of cells
keep_feature <- nexprs(
  m.all[,colData(m.all)$keep], 
  byrow = TRUE, 
  detection_limit = 1, 
  BPPARAM = bpp 
) >= 2

rowData(m.all)$use <- keep_feature

sce.SCC <- m.all[rowData(m.all)$use, colData(m.all)$keep]
sce.SCC

# IMPORTANT NOTES:
#               1. The doublet finder step showed above and performed as part of the data pre-processing, 
#               internally performs a random generation of artificial doublets and therefore the retrieved results 
#               for example in the "scDblFinder.class" column will slightly differ in each run. When the analysis was
#               initially performed we did not set the "RNGseed" parameter in the MulticoreParam() function, and 
#               therefore the values obtained with any new runs of scDblFinder() unfortunately will not match the 
#               original results. In any case we add the steps in here so that the used analysis pipeline is complete. 
#               2. In order to provide the same base used as input for the scvi tools we include in the github two .txt
#               files containing the cell names and gene names kept in the combined object so that they can be used to
#               retrieve the set of observations and features as derived from our initial analysis.

# # Export the cells names and gene names kept in the combined object
# write.table(colnames(sce.SCC), paste0(pathObjects, "scc_10x_cells_kept.txt"))
# write.table(rownames(sce.SCC), paste0(pathObjects, "scc_10x_genes_kept.txt"))


# Add the metadata (possible co-variables to correct for) ----
# Import the metadata
metadata <- readxl::read_xlsx(paste0(pathData, "metadata.xlsx"))

# Create a dataframe to add the metadata per entry present in the sce object
my.metadata <- as.data.frame(sce.SCC$Sample)
colnames(my.metadata) <- "Sample"
my.metadata$Sample <- sapply(strsplit(my.metadata$Sample, "_"), function(x) x[1])
my.metadata <- left_join(my.metadata, metadata, by="Sample")

# Adding the information to the object
sce.SCC$Processing_batch <- my.metadata$Processing_batch
sce.SCC$Location <- my.metadata$Location

# Define the condition annotation
scc.sce$condition <- "CTRL"
colData(scc.sce)[grep("cKO", scc.sce$Sample, value = F), ]$condition <- "Glia cKO"

# Check the metadata
colData(sce.SCC)

# Save the pre-processed base SingleCellExperiment object
# saveRDS(sce.SCC, paste0(pathObjects, "sce.sox10.scc.RDS"))


# Retrieve the Session info
# sessionInfo()

# R version 4.2.3 (2023-03-15)
# Platform: x86_64-apple-darwin13.4.0 (64-bit)
# Running under: macOS Ventura 13.3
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
#   [1] BiocParallel_1.32.5         DropletUtils_1.18.1         scDblFinder_1.12.0          scater_1.26.0               ggplot2_3.4.2               scuttle_1.8.0              
# [7] SingleCellExperiment_1.20.0 SummarizedExperiment_1.28.0 Biobase_2.58.0              GenomicRanges_1.50.0        GenomeInfoDb_1.34.9         IRanges_2.32.0             
# [13] S4Vectors_0.36.0            BiocGenerics_0.44.0         MatrixGenerics_1.10.0       matrixStats_1.0.0          
# 
# loaded via a namespace (and not attached):
#   [1] viridis_0.6.3             edgeR_3.40.0              BiocSingular_1.14.0       jsonlite_1.8.5            viridisLite_0.4.2         R.utils_2.12.2            DelayedMatrixStats_1.20.0
# [8] statmod_1.5.0             dqrng_0.3.0               GenomeInfoDbData_1.2.9    vipor_0.4.5               cellranger_1.1.0          Rsamtools_2.14.0          yaml_2.3.7               
# [15] ggrepel_0.9.3             pillar_1.9.0              lattice_0.21-8            glue_1.6.2                limma_3.54.0              beachmat_2.14.0           XVector_0.38.0           
# [22] colorspace_2.1-0          R.oo_1.25.0               Matrix_1.5-4.1            XML_3.99-0.14             pkgconfig_2.0.3           zlibbioc_1.44.0           scales_1.2.1             
# [29] HDF5Array_1.26.0          ScaledMatrix_1.6.0        tibble_3.2.1              xgboost_1.7.4.1           withr_2.5.0               cli_3.6.1                 magrittr_2.0.3           
# [36] crayon_1.5.2              readxl_1.4.2              R.methodsS3_1.8.2         fansi_1.0.4               MASS_7.3-60               bluster_1.8.0             beeswarm_0.4.0           
# [43] data.table_1.14.8         tools_4.2.3               BiocIO_1.8.0              lifecycle_1.0.3           Rhdf5lib_1.20.0           munsell_0.5.0             locfit_1.5-9.8           
# [50] cluster_2.1.4             DelayedArray_0.24.0       irlba_2.3.5.1             Biostrings_2.66.0         compiler_4.2.3            rsvd_1.0.5                rlang_1.1.1              
# [57] rhdf5_2.42.1              grid_4.2.3                RCurl_1.98-1.12           rhdf5filters_1.10.1       BiocNeighbors_1.16.0      rjson_0.2.21              igraph_1.4.3             
# [64] bitops_1.0-7              restfulr_0.0.15           gtable_0.3.3              codetools_0.2-19          R6_2.5.1                  GenomicAlignments_1.34.0  gridExtra_2.3            
# [71] rtracklayer_1.58.0        utf8_1.2.3                metapod_1.6.0             ggbeeswarm_0.7.2          parallel_4.2.3            Rcpp_1.0.10               scran_1.26.0             
# [78] vctrs_0.6.3               sparseMatrixStats_1.10.0

