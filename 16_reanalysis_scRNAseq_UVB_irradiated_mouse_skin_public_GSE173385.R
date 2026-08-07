
# Analysis of UVB irradiated mouse skin scRNAseq datasets from GSE173385

# Load the libraries ----
library(Seurat) # Seurat 4.2.0
library(dplyr)

options(stringsAsFactors = FALSE)

# Define the directories ----
pathScripts = "path/to/scripts/"
pathData = 'path/to/GSE173385_RAW/'
pathObjects = "path/to/objects/"

# Load scripts ----
source(paste0(pathScripts, "scPalette_function.R"))

# Import the objects ----
my.mtx <- read.table(paste0(pathData, "GSM5266943_UV_matrix.tsv"))

# Inspect the contents
my.mtx[1:10, 1:5]
my.mtx %>% dim()

# Initialize the Seurat object with the raw (non-normalized data).
seu.skin.uvb <- CreateSeuratObject(counts = my.mtx, project = "UVB_skin", min.cells = 3, min.features = 200)
seu.skin.uvb

# Check the distribution of number of genes (nFeature) expressed by cells to define a minimum cut off
hist(seu.skin.uvb@meta.data$nFeature_RNA, breaks = 500)

# Compute the percentage of mitochondrial genes
seu.skin.uvb[["percent.mt"]] <- PercentageFeatureSet(seu.skin.uvb, pattern = "^mt-")
# Check the distribution of mitochondrial genes
hist(seu.skin.uvb@meta.data$percent.mt, breaks = 500)

# Make other exploraroty plots
plot1 <- FeatureScatter(seu.skin.uvb, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(seu.skin.uvb, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot1 + plot2
# Filter the cells based on specific criteria
seu.skin.uvb <- subset(seu.skin.uvb, subset =  nFeature_RNA > 200 & percent.mt < 10)
seu.skin.uvb

# Perform data normalization
seu.skin.uvb <- NormalizeData(seu.skin.uvb, 
                              normalization.method = "LogNormalize", 
                              scale.factor = 10000)

# Identify HVGs
seu.skin.uvb <- FindVariableFeatures(seu.skin.uvb, 
                                     selection.method = "vst", 
                                     nfeatures = 2000)


# Perform scaling
all.genes <- rownames(seu.skin.uvb)
seu.skin.uvb <- ScaleData(seu.skin.uvb, 
                          features = all.genes)

# Perform linear dimensionality reduction
seu.skin.uvb <- RunPCA(seu.skin.uvb, 
                       features = VariableFeatures(object = seu.skin.uvb))

# Examine and visualize PCA results
print(seu.skin.uvb[["pca"]], dims = 1:5, nfeatures = 5)
VizDimLoadings(seu.skin.uvb, dims = 1:2, reduction = "pca")

DimPlot(seu.skin.uvb, reduction = "pca")

DimHeatmap(seu.skin.uvb, dims = 1:20, cells = 500, balanced = TRUE)

# Deterrmine the dimensionality of the data
ElbowPlot(seu.skin.uvb, ndims = 30)

# Perform clustering
seu.skin.uvb <- FindNeighbors(seu.skin.uvb, 
                              dims = 1:20) 

seu.skin.uvb <- FindClusters(seu.skin.uvb, 
                             resolution = 0.3)

# Perform non linear dimensionality reduction
seu.skin.uvb <- RunUMAP(seu.skin.uvb, 
                        dims = 1:20)

# Plot the low dimensional representation
# Define the colors
my.cl <- Idents(seu.skin.uvb) %>% unique()
my.col <- scPalette(length(my.cl))

DimPlot(seu.skin.uvb, 
        reduction = "umap", 
        cols = my.col,
        label = T,
        label.box = T)

# Identify the putative Macrophages cluster
# Check the expression of classic macrophage markers
p1 <- DimPlot(seu.skin.uvb, 
              reduction = "umap", 
              cols = my.col,
              label = T,
              label.box = T)

p2 <- FeaturePlot(seu.skin.uvb,
                  features = c("Adgre1","Cd68", "Itgam", "Csf1r"))

p1 + p2

# NOTE:
#      The expression pattern indicates cluster #4 is likely to represent the Macrophages, 
#      therefore that will be the cluster of interest for the decoupleR pathways analysis


# Save the object
saveRDS(seu.skin.uvb, paste0(pathObjects, "seu.skin.uvb.RDS"))

# # Retrieve the R session information
# sessionInfo()
# 
# R version 4.2.3 (2023-03-15)
# Platform: x86_64-apple-darwin13.4.0 (64-bit)
# Running under: macOS 26.2
# 
# Matrix products: default
# LAPACK: /Users/asalas/opt/anaconda3/envs/Seurat_4.2/lib/libopenblasp-r0.3.24.dylib
# 
# locale:
#   [1] C.UTF-8/C.UTF-8/C.UTF-8/C/C.UTF-8/C.UTF-8
# 
# attached base packages:
#   [1] stats     graphics  grDevices utils     datasets  methods   base     
# 
# other attached packages:
#   [1] dplyr_1.1.4        SeuratObject_4.1.3 Seurat_4.2.0      
# 
# loaded via a namespace (and not attached):
#   [1] nlme_3.1-166          matrixStats_1.4.1     spatstat.sparse_3.1-0 RcppAnnoy_0.0.22     
# [5] RColorBrewer_1.1-3    httr_1.4.7            sctransform_0.4.1     tools_4.2.3          
# [9] utf8_1.2.4            R6_2.5.1              irlba_2.3.5.1         rpart_4.1.23         
# [13] KernSmooth_2.23-24    rgeos_0.6-4           uwot_0.2.2            mgcv_1.9-1           
# [17] lazyeval_0.2.2        colorspace_2.1-1      withr_3.0.1           sp_2.1-4             
# [21] tidyselect_1.2.1      gridExtra_2.3         compiler_4.2.3        progressr_0.14.0     
# [25] cli_3.6.3             plotly_4.10.4         labeling_0.4.3        scales_1.3.0         
# [29] lmtest_0.9-40         spatstat.data_3.1-2   ggridges_0.5.6        pbapply_1.7-2        
# [33] goftest_1.2-3         stringr_1.5.1         digest_0.6.37         spatstat.utils_3.1-0 
# [37] pkgconfig_2.0.3       htmltools_0.5.8.1     parallelly_1.38.0     fastmap_1.2.0        
# [41] htmlwidgets_1.6.4     rlang_1.1.4           shiny_1.9.1           farver_2.1.2         
# [45] generics_0.1.3        zoo_1.8-12            jsonlite_1.8.9        spatstat.random_3.2-3
# [49] ica_1.0-3             magrittr_2.0.3        patchwork_1.3.0       Matrix_1.6-1         
# [53] Rcpp_1.0.13           munsell_0.5.1         fansi_1.0.6           abind_1.4-8          
# [57] reticulate_1.39.0     lifecycle_1.0.4       stringi_1.8.4         MASS_7.3-60          
# [61] Rtsne_0.17            plyr_1.8.9            grid_4.2.3            parallel_4.2.3       
# [65] listenv_0.9.1         promises_1.3.0        ggrepel_0.9.6         deldir_2.0-4         
# [69] miniUI_0.1.1.1        lattice_0.22-6        cowplot_1.1.3         splines_4.2.3        
# [73] tensor_1.5            pillar_1.9.0          igraph_2.0.3          spatstat.geom_3.2-9  
# [77] pkgload_1.3.3         future.apply_1.11.2   reshape2_1.4.4        codetools_0.2-20     
# [81] leiden_0.4.3.1        glue_1.8.0            data.table_1.16.2     png_0.1-8            
# [85] vctrs_0.6.5           httpuv_1.6.15         polyclip_1.10-7       gtable_0.3.5         
# [89] RANN_2.6.2            purrr_1.0.2           spatstat.core_2.4-4   tidyr_1.3.1          
# [93] scattermore_1.2       future_1.34.0         ggplot2_3.5.1         mime_0.12            
# [97] xtable_1.8-4          later_1.3.2           survival_3.7-0        viridisLite_0.4.2    
# [101] tibble_3.2.1          cluster_2.1.6         globals_0.16.3        fitdistrplus_1.2-1   
# [105] ROCR_1.0-11 


