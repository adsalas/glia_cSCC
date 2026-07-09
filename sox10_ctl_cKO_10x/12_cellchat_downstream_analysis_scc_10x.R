####   CELLCHAT ANALYSES SCC GLIA #######

# Load the libraries ----
library(SingleCellExperiment)
library(scater)
library(CellChat)
library(patchwork)
library(Seurat)
options(stringsAsFactors = FALSE)


# Define the directories ----
pathScripts = "path/to/scripts/" 
pathOutput = "path/to/output/" # where figures are to be saved
pathObjects = "path/to/objects/" # where objects are to be saved

# Load scripts
source(paste0(pathScripts, "scPalette_function.R"))

# Import the objects ----
cellchat_ctl <- readRDS(paste0(pathObjects, "cellchat_10x_scc_CTL_collapsed_ann.RDS"))
cellchat_ko <- readRDS(paste0(pathObjects, "cellchat_10x_scc_cKO_collapsed_ann.RDS"))

# Comparative analysis between the 2 conditions ----
# Create a combined object
object.main <- list("CTRL" = cellchat_ctl, "Glia cKO" = cellchat_ko)
rm(cellchat_ctl, cellchat_ko)
gc()

# Merge the datasets
cellchat.main <- mergeCellChat(object.main, add.names = names(object.main))
cellchat.main


# Circle plots comparative interaction strength overall communication network ----
# Define the order of the clusters for the subsequent plotting
object.main[[1]]@idents %>% levels()

cluster.order <- c(
  "Endothelial",
  "Erythrocytes",
  "T-cells", 
  "Glia",                 
  "Kera",
  "Lymphatic Endothelial",
  "Macs",
  "Melanocytes",
  "Muscle",
  "Myofibs",
  "Neut",
  "Fibs"
)

cluster.order


# CTRL ----
# Define the matrix
mat <- object.main[[1]]@net$weight
mat2 <- mat
# Arrange the matrix in the desired order
mat2 <- mat2[cluster.order, cluster.order]
matCTRL <- mat2


# cKO ----
# Define the matrix
mat <- object.main[[2]]@net$weight
mat2 <- mat
# Arrange the matrix in the desired order
mat2 <- mat2[cluster.order, cluster.order]
matcKO <- mat2

# Combining the plots ----
# Define the colors
my.col.cc <- scPalette(32)
# Create a list with the matrices
mat.list <- list(matCTRL, matcKO)
# Define the max weight
weight.max <- getMaxWeight(object.main, attribute = c("idents","weight"))

# Export the plot
somePDFPath = paste0(pathOutput, "cellchat/CirclePlot_Interactions_Strength_Overall_CTRL_vs_cKO_OUT.pdf")
pdf(file=somePDFPath, height = 4, width = 7.5)
par(mfrow = c(1,2), xpd=TRUE)
for (i in 1:length(object.main)) {
  netVisual_circle(mat.list[[i]], 
                   weight.scale = T, 
                   color.use = my.col.cc,
                   label.edge= F, 
                   edge.weight.max = weight.max[2],
                   edge.width.max = 12, 
                   vertex.label.cex = 0.7,
                   title.name = paste0("Strength of interactions - ", 
                                       unique(object.main[[i]]@meta$condition)))
}

dev.off()

# # Retrieve the session info
# sessionInfo()
# 
# R version 4.1.2 (2021-11-01)
# Platform: x86_64-apple-darwin13.4.0 (64-bit)
# Running under: macOS 26.2
# 
# Matrix products: default
# LAPACK: /Users/asalas/opt/anaconda3/envs/Seurat/lib/libopenblasp-r0.3.18.dylib
# 
# locale:
#   [1] C.UTF-8/C.UTF-8/C.UTF-8/C/C.UTF-8/C.UTF-8
# 
# attached base packages:
#   [1] stats4    stats     graphics  grDevices utils     datasets  methods   base     
# 
# other attached packages:
#   [1] sp_1.5-0                    SeuratObject_4.1.2          Seurat_4.2.0                patchwork_1.1.2            
# [5] CellChat_1.5.0              igraph_1.3.5                dplyr_1.0.10                scater_1.22.0              
# [9] ggplot2_3.3.6               scuttle_1.4.0               SingleCellExperiment_1.16.0 SummarizedExperiment_1.24.0
# [13] Biobase_2.54.0              GenomicRanges_1.46.1        GenomeInfoDb_1.30.1         IRanges_2.28.0             
# [17] S4Vectors_0.32.4            BiocGenerics_0.40.0         MatrixGenerics_1.6.0        matrixStats_0.62.0         
# 
# loaded via a namespace (and not attached):
#   [1] utf8_1.2.2                reticulate_1.26           tidyselect_1.1.2          htmlwidgets_1.5.4        
# [5] grid_4.1.2                BiocParallel_1.28.3       Rtsne_0.16                munsell_0.5.0            
# [9] ScaledMatrix_1.2.0        codetools_0.2-18          ica_1.0-3                 future_1.28.0            
# [13] miniUI_0.1.2              withr_3.0.2               spatstat.random_2.2-0     colorspace_2.0-3         
# [17] progressr_0.11.0          ggalluvial_0.12.3         rstudioapi_0.14           ROCR_1.0-11              
# [21] ggsignif_0.6.3            tensor_1.5                listenv_0.8.0             NMF_0.24.0               
# [25] GenomeInfoDbData_1.2.7    polyclip_1.10-0           coda_0.19-4               parallelly_1.32.1        
# [29] vctrs_0.4.1               generics_0.1.3            R6_2.6.1                  doParallel_1.0.17        
# [33] ggbeeswarm_0.6.0          clue_0.3-61               rsvd_1.0.5                bitops_1.0-7             
# [37] spatstat.utils_2.3-1      DelayedArray_0.20.0       assertthat_0.2.1          promises_1.2.0.1         
# [41] scales_1.2.1              rgeos_0.5-9               beeswarm_0.4.0            gtable_0.3.1             
# [45] beachmat_2.10.0           globals_0.16.1            goftest_1.2-3             rlang_1.1.2              
# [49] systemfonts_1.0.4         GlobalOptions_0.1.2       splines_4.1.2             rstatix_0.7.0            
# [53] lazyeval_0.2.2            spatstat.geom_2.4-0       broom_1.0.1               reshape2_1.4.4           
# [57] abind_1.4-5               backports_1.4.1           httpuv_1.6.6              tools_4.1.2              
# [61] gridBase_0.4-7            statnet.common_4.7.0      ellipsis_0.3.2            spatstat.core_2.4-4      
# [65] RColorBrewer_1.1-3        ggridges_0.5.3            Rcpp_1.0.9                plyr_1.8.7               
# [69] sparseMatrixStats_1.6.0   zlibbioc_1.40.0           purrr_0.3.4               RCurl_1.98-1.8           
# [73] rpart_4.1.16              deldir_1.0-6              ggpubr_0.4.0              pbapply_1.5-0            
# [77] GetoptLong_1.0.5          viridis_0.6.2             cowplot_1.1.1             zoo_1.8-11               
# [81] ggrepel_0.9.1             cluster_2.1.4             magrittr_2.0.3            data.table_1.14.2        
# [85] RSpectra_0.16-1           sna_2.7                   scattermore_0.8           circlize_0.4.16          
# [89] lmtest_0.9-40             RANN_2.6.1                fitdistrplus_1.1-8        mime_0.12                
# [93] xtable_1.8-4              gridExtra_2.3             shape_1.4.6               compiler_4.1.2           
# [97] tibble_3.1.8              KernSmooth_2.23-20        crayon_1.5.1              htmltools_0.5.3          
# [101] mgcv_1.8-40               later_1.3.0               tidyr_1.2.1               DBI_1.1.3                
# [105] ComplexHeatmap_2.13.2     MASS_7.3-58.1             Matrix_1.5-1              car_3.1-0                
# [109] cli_3.4.1                 parallel_4.1.2            pkgconfig_2.0.3           registry_0.5-1           
# [113] plotly_4.10.0             spatstat.sparse_2.1-1     foreach_1.5.2             svglite_2.1.0            
# [117] vipor_0.4.5               rngtools_1.5.2            pkgmaker_0.32.2           XVector_0.34.0           
# [121] stringr_1.4.1             digest_0.6.29             sctransform_0.3.5         RcppAnnoy_0.0.19         
# [125] spatstat.data_2.2-0       leiden_0.4.3              uwot_0.1.14               DelayedMatrixStats_1.16.0
# [129] shiny_1.7.2               rjson_0.2.21              nlme_3.1-159              lifecycle_1.0.4          
# [133] jsonlite_1.8.0            carData_3.0-5             network_1.17.2            BiocNeighbors_1.12.0     
# [137] viridisLite_0.4.1         fansi_1.0.3               pillar_1.8.1              lattice_0.20-45          
# [141] fastmap_1.1.0             httr_1.4.4                survival_3.4-0            glue_1.6.2               
# [145] FNN_1.1.3.1               png_0.1-7                 iterators_1.0.14          stringi_1.7.6            
# [149] BiocSingular_1.10.0       irlba_2.3.5               future.apply_1.9.1    


