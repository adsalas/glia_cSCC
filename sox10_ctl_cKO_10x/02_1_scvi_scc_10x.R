
# SCVI analysis script for 10x CTRL and Glia cKO datasets

### Setting up the environment and configuration
reticulate::use_condaenv("DGMs")
reticulate::py_config()

# Load the libraries ----
library(SingleCellExperiment)
library(zellkonverter)
library(Matrix)
library(reticulate)

# Define the directories ----
pathScripts = "path/to/scripts/" # where scripts are stored
pathObjects = "path/to/objects/" # where objects are to be saved

# Load and format the input dataset ----
#   Preparing the input for scvi tools
# Import the object
scc.sce <- readRDS(paste0(pathObjects, "sce.sox10.scc.RDS"))

# Convert the sce to the anndata format
scc_adata <- SCE2AnnData(scc.sce)

# Run the python script from inside R console using reticulate ----
source_python(paste0(pathScripts, '02_2_scvi_scc_10x_python_script.py'))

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
if (all(rownames(scc.sce) == genes.kept) == FALSE) {
  # Subset the sce object to include only the kept genes (rows) if needed
  scc.sce <- scc.sce[genes.kept, ]
  scc.sce
}

# Format the data to be transferred to the sce object
# NOTE: remember that the matrix is transposed (genes and cells are in the opposite location)
rownames(scvi.norm) <- colnames(scc.sce)
scvi.norm[1:5, 1:5]

colnames(scvi.norm) <- vars.scvi$values
scvi.norm[1:5, 1:5]
# Store the normalized counts in the sce object
scc.sce@assays@data$scvi_normalized <- t(scvi.norm)
scc.sce@assays@data$scvi_normalized[1:5, 1:5]
# Check that the row names are the same in the object between different slots
all(rownames(scc.sce@assays@data$scvi_normalized) == rownames(rowData(scc.sce)))
# Check the reduced dimensions 
plot(adata_scvi$obsm["X_tsne"])
# Retrieve the results of the dimensionality reduction
tsne.scvi <- as.data.frame(adata_scvi$obsm["X_tsne"])
dim(tsne.scvi)
X.scvi <- as.data.frame(adata_scvi$obsm["X_scVI"])
dim(X.scvi)
X.pca <- as.data.frame(adata_scvi$obsm["X_pca"])
dim(X.pca)
# Transfer the results of the dimensionality reduction to the object
reducedDim(scc.sce, "tsne.scvi") <- tsne.scvi
reducedDim(scc.sce, "X.scvi") <- X.scvi
reducedDim(scc.sce, "X.pca") <- X.pca

# Extract the results of the leiden clustering
leiden.scVI08 <- as.data.frame(adata_scvi$obs["leiden_scVI_res08"])
# Transfer the results from the leiden clustering to the sce object
scc.sce$leiden.scVI08 <- leiden.scVI08$leiden_scVI_res08
# Check that the information has been added
colData(scc.sce)
# Save the object
saveRDS(scc.sce, paste0(pathObjects,"sce.sox10.scc.scvi.RDS"))

# # Retrieve the session information
# sessionInfo()
#
# R version 4.1.3 (2022-03-10)
# Platform: x86_64-apple-darwin13.4.0 (64-bit)
# Running under: macOS 13.3
# 
# Matrix products: default
# LAPACK: /Users/asalas/opt/anaconda3/envs/DGMs/lib/libopenblasp-r0.3.20.dylib
# 
# locale:
# [1] en_US.UTF-8/en_US.UTF-8/en_US.UTF-8/C/en_US.UTF-8/en_US.UTF-8
# 
# attached base packages:
# [1] stats4    stats     graphics  grDevices utils     datasets  methods   base     
# 
# other attached packages:
#  [1] Matrix_1.4-1                zellkonverter_1.4.0         SingleCellExperiment_1.16.0 SummarizedExperiment_1.24.0
#  [5] Biobase_2.54.0              GenomicRanges_1.46.1        GenomeInfoDb_1.30.1         IRanges_2.28.0             
#  [9] S4Vectors_0.32.4            BiocGenerics_0.40.0         MatrixGenerics_1.6.0        matrixStats_0.62.0         
# 
# loaded via a namespace (and not attached):
#  [1] Rcpp_1.0.8.3           knitr_1.39             XVector_0.34.0         zlibbioc_1.40.0        here_1.0.1            
#  [6] lattice_0.20-45        tools_4.1.3            parallel_4.1.3         grid_4.1.3             xfun_0.30             
# [11] png_0.1-7              basilisk_1.6.0         rprojroot_2.0.3        dir.expiry_1.2.0       GenomeInfoDbData_1.2.7
# [16] basilisk.utils_1.6.0   bitops_1.0-7           RCurl_1.98-1.6         DelayedArray_0.20.0    compiler_4.1.3        
# [21] filelock_1.0.2         reticulate_1.24        jsonlite_1.8.0

