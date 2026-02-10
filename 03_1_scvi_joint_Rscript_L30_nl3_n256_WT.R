
# SCVI analysis script

# Setting up the environment and configuration ----
reticulate::use_condaenv("scvi-tools-gpu")
reticulate::py_config()

# Load the libraries ----
library(SingleCellExperiment)
library(zellkonverter)
library(Matrix)
library(reticulate)

# Define the directories ----
pathObjects = "path/to/objects/" # where objects are to be saved
pathScripts = "path/to/scripts/" # where scripts are saved

# Load and format the input dataset ----
#   Preparing the input for scvi tools
# Import the object
sce.SCC <- readRDS(paste0(pathObjects, "sce_SCC_full.RDS"))
# Convert the sce to the anndata format
sce_SCC_adata <- SCE2AnnData(sce.SCC)

# Run the python script from inside R console using reticulate ----
source_python(paste0(pathScripts,'scvi_joint_python_script_L30_nl3_n256_WT.py'))

# Transferring the scvi outputs to the SCE object ----
# Import the scvi output into R
adata_scvi <- py_to_r(x = py$adata)
# Retrieve the layers of interest
layers.scvi <- py_get_attr(py$adata, "layers")
dim(layers.scvi["scvi_normalized"])
scvi.norm <- as.data.frame(layers.scvi["scvi_normalized"])

# Obtain the names of the genes kept by the scvi-tools after filtering with scanpy
vars.scvi <- adata_scvi$var_names
genes.kept <- vars.scvi$values
# Check if all genes match with the original object
if (length(rownames(sce.SCC)) != length(genes.kept)) {
  # Subset the sce object to include only the kept genes (rows) if needed
  sce.SCC <- sce.SCC[genes.kept, ]
  sce.SCC
}

# Format the data to be transferred to the sce object
# NOTE: remember that the matrix is transposed (genes and cells are in the opposite location)
rownames(scvi.norm) <- colnames(sce.SCC)
scvi.norm[1:5, 1:5]

colnames(scvi.norm) <- vars.scvi$values
scvi.norm[1:5, 1:5]
# Store the normalized counts in the sce object
sce.SCC@assays@data$scvi_normalized <- t(scvi.norm)
sce.SCC@assays@data$scvi_normalized[1:5, 1:5]
# Check that the row names are the same in the object between different slots
all(rownames(sce.SCC@assays@data$scvi_normalized) == rownames(rowData(sce.SCC)))
# Retrieve the results of the dimensionality reduction
tsne.scvi <- as.data.frame(adata_scvi$obsm["X_tsne"])
dim(tsne.scvi)
X.scvi <- as.data.frame(adata_scvi$obsm["X_scVI"])
dim(X.scvi)
X.pca <- as.data.frame(adata_scvi$obsm["X_pca"])
dim(X.pca)
# Transfer the results of the dimensionality reduction to the object
reducedDim(sce.SCC, "tsne.scvi") <- tsne.scvi
reducedDim(sce.SCC, "X.scvi") <- X.scvi
reducedDim(sce.SCC, "X.pca") <- X.pca

# Extract the results of the leiden clustering
leiden.scVI08 <- as.data.frame(adata_scvi$obs["leiden_scVI_res08"])
# Transfer the results from the leiden clustering to the sce object
sce.SCC$leiden.scVI08 <- leiden.scVI08$leiden_scVI_res08
# Check that the information has been added
colData(sce.SCC)
# Save the object
saveRDS(sce.SCC, paste0(pathObjects,"mSCC_wt_joint_scvi.RDS"))

# # Retrieve the session information 
# sessionInfo()

# R version 4.4.2 (2024-10-31)
# Platform: x86_64-conda-linux-gnu
# Running under: Ubuntu 20.04.6 LTS
# 
# Matrix products: default
# BLAS/LAPACK: /data/adrsal/conda/envs/scvi-tools-gpu/lib/libopenblasp-r0.3.29.so;  LAPACK version 3.12.0
# 
# locale:
#   [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8
# [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8
# [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C
# [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C
# 
# time zone: Europe/Zurich
# tzcode source: system (glibc)
# 
# attached base packages:
#   [1] stats4    stats     graphics  grDevices utils     datasets  methods
# [8] base
# 
# other attached packages:
#   [1] reticulate_1.40.0           Matrix_1.7-2
# [3] zellkonverter_1.16.0        SingleCellExperiment_1.28.0
# [5] SummarizedExperiment_1.36.0 Biobase_2.66.0
# [7] GenomicRanges_1.58.0        GenomeInfoDb_1.42.0
# [9] IRanges_2.40.0              S4Vectors_0.44.0
# [11] BiocGenerics_0.52.0         MatrixGenerics_1.18.0
# [13] matrixStats_1.5.0
# 
# loaded via a namespace (and not attached):
#   [1] jsonlite_1.9.0          compiler_4.4.2          crayon_1.5.3
# [4] filelock_1.0.3          Rcpp_1.0.14             parallel_4.4.2
# [7] png_0.1-8               lattice_0.22-6          R6_2.6.1
# [10] XVector_0.46.0          S4Arrays_1.6.0          DelayedArray_0.32.0
# [13] GenomeInfoDbData_1.2.13 pillar_1.10.1           rlang_1.1.5
# [16] dir.expiry_1.14.0       SparseArray_1.6.0       cli_3.6.4
# [19] withr_3.0.2             zlibbioc_1.52.0         grid_4.4.2
# [22] basilisk_1.18.0         rappdirs_0.3.3          lifecycle_1.0.4
# [25] vctrs_0.6.5             glue_1.8.0              abind_1.4-5
# [28] httr_1.4.7              basilisk.utils_1.18.0   tools_4.4.2
# [31] UCSC.utils_1.2.0


