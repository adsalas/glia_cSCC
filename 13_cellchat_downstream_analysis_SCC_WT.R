
# Cellchat outputs downstream analysis

# Load the libraries ----
library(CellChat)

options(stringsAsFactors = FALSE)

# Define the directories ----
pathScripts = "path/to/scripts/"
pathOutput = '/scratch/projects/scc_initiation/joint_analysis_WT/results/cellchat/' # where figures are to be saved
pathObjects = "/scratch/projects/scc_initiation/joint_analysis_WT/objects/" # where objects are to be saved

# Load scripts
source(paste0(pathScripts, "scPalette_function.R"))

# Import the objects ----
cellchat <- readRDS(paste0(pathObjects, "cellchat_scc_wt_final_ann.RDS"))

# Analysis of TAGs outgoing signaling ----
# Define the colors to be used for all plots
my.col.cc <- scPalette(32)
# Retrieve the signaling strengths
mat <- cellchat@net$weight
# Create a matrix to store only the signaling strengths of interest
matCTL <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
# Assign the values for the cluster of interest 
my.cl <- "TAGs" 

matCTL[my.cl, ] <- mat[my.cl, ]
matCTL

# Define the order of the clusters
new.order <- c("Basophils",
               "Erythrocytes",         
               "DCs",
               "Endothelial",
               "Fibs",
               "Kera",
               "Langerhans",
               "Lymphatic Endothelial",
               "Macs",
               "Mast cells",
               "Melanocytes",
               "Mono",                 
               "mSC",
               "Muscle",
               "Myofibs",
               "Neut",                 
               "T-cells",
               "TAGs" )

# Set the order in the matrix
matCTL <- matCTL[new.order, new.order]

# Make and export the plot
somePDFPath = paste0(pathOutput, "cellchat_TAGs_outgoing_interactions.pdf")
pdf(file=somePDFPath, height = 4.5, width = 5)
netVisual_circle(matCTL, 
                 weight.scale = T,
                 color.use = my.col.cc,
                 label.edge= F, 
                 edge.width.max = 12,
                 vertex.label.cex = 0.4,
                 title.name = "TAGs interactions strength - outgoing"
)

dev.off()

# Retrieve the session info
# sessionInfo()
# 
# R version 4.2.3 (2023-03-15)
# Platform: x86_64-conda-linux-gnu (64-bit)
# Running under: Ubuntu 24.04.3 LTS
# 
# Matrix products: default
# BLAS/LAPACK: /home/adrsal/data/conda/envs/Seurat_4.2/lib/libopenblasp-r0.3.28.so
# 
# locale:
#   [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8
# [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8
# [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C
# [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C
# 
# attached base packages:
#   [1] grid      stats4    stats     graphics  grDevices utils     datasets
# [8] methods   base
# 
# other attached packages:
#   [1] circlize_0.4.16             ComplexHeatmap_2.14.0
# [3] SeuratObject_5.0.2          Seurat_4.2.0
# [5] patchwork_1.2.0             CellChat_1.6.1
# [7] igraph_2.0.3                dplyr_1.1.4
# [9] scater_1.26.1               ggplot2_3.5.1
# [11] scuttle_1.8.4               SingleCellExperiment_1.20.0
# [13] SummarizedExperiment_1.28.0 Biobase_2.58.0
# [15] GenomicRanges_1.50.0        GenomeInfoDb_1.34.9
# [17] IRanges_2.32.0              S4Vectors_0.36.0
# [19] BiocGenerics_0.44.0         MatrixGenerics_1.10.0
# [21] matrixStats_1.1.0
# 
# loaded via a namespace (and not attached):
#   [1] utf8_1.2.4                reticulate_1.38.0
# [3] tidyselect_1.2.1          htmlwidgets_1.6.4
# [5] BiocParallel_1.32.5       Rtsne_0.17
# [7] munsell_0.5.1             ScaledMatrix_1.6.0
# [9] codetools_0.2-20          ica_1.0-3
# [11] future_1.33.2             miniUI_0.1.1.1
# [13] withr_3.0.0               spatstat.random_3.2-3
# [15] colorspace_2.1-0          progressr_0.14.0
# [17] ggalluvial_0.12.5         ROCR_1.0-11
# [19] ggsignif_0.6.4            tensor_1.5
# [21] listenv_0.9.1             NMF_0.28                 
# [23] GenomeInfoDbData_1.2.9    polyclip_1.10-6          
# [25] coda_0.19-4.1             parallelly_1.37.1        
# [27] vctrs_0.6.5               generics_0.1.3           
# [29] R6_2.5.1                  doParallel_1.0.17        
# [31] ggbeeswarm_0.7.2          clue_0.3-66              
# [33] rsvd_1.0.5                bitops_1.0-7             
# [35] spatstat.utils_3.1-0      DelayedArray_0.24.0      
# [37] promises_1.3.0            scales_1.3.0             
# [39] beeswarm_0.4.0            gtable_0.3.5             
# [41] beachmat_2.14.0           globals_0.16.3           
# [43] goftest_1.2-3             spam_2.10-0              
# [45] rlang_1.1.4               systemfonts_1.1.0 
# [47] GlobalOptions_0.1.2       splines_4.2.3
# [49] rstatix_0.7.2             lazyeval_0.2.2
# [51] spatstat.geom_3.2-9       broom_1.0.7
# [53] BiocManager_1.30.25       reshape2_1.4.4
# [55] abind_1.4-5               ggnetwork_0.5.13
# [57] backports_1.5.0           httpuv_1.6.15
# [59] tools_4.2.3               gridBase_0.4-7
# [61] statnet.common_4.11.0     spatstat.core_2.4-4
# [63] RColorBrewer_1.1-3        ggridges_0.5.6
# [65] Rcpp_1.0.12               plyr_1.8.9
# [67] sparseMatrixStats_1.10.0  zlibbioc_1.44.0
# [69] purrr_1.0.2               RCurl_1.98-1.14
# [71] rpart_4.1.23              deldir_2.0-4
# [73] ggpubr_0.6.0              pbapply_1.7-2
# [75] GetoptLong_1.0.5          viridis_0.6.5
# [77] cowplot_1.1.3             zoo_1.8-12
# [79] ggrepel_0.9.5             cluster_2.1.6
# [81] magrittr_2.0.3            data.table_1.15.4
# [83] RSpectra_0.16-2           sna_2.8
# [85] scattermore_1.2           lmtest_0.9-40
# [87] RANN_2.6.1                fitdistrplus_1.1-11
# [89] mime_0.12                 xtable_1.8-4
# [91] gridExtra_2.3             shape_1.4.6.1
# [93] compiler_4.2.3            tibble_3.2.1
# [95] KernSmooth_2.23-24        crayon_1.5.3
# [97] htmltools_0.5.8.1         mgcv_1.9-1
# [99] later_1.3.2               Formula_1.2-5
# [101] tidyr_1.3.1               MASS_7.3-60.0.1
# [103] Matrix_1.6-5              car_3.1-3
# [105] cli_3.6.3                 parallel_4.2.3
# [107] dotCall64_1.1-1           pkgconfig_2.0.3
# [109] registry_0.5-1            sp_2.1-4
# [111] plotly_4.10.4             spatstat.sparse_3.1-0
# [113] foreach_1.5.2             svglite_2.1.3
# [115] vipor_0.4.7               rngtools_1.5.2
# [117] XVector_0.38.0            stringr_1.5.1
# [119] digest_0.6.36             sctransform_0.4.1
# [121] RcppAnnoy_0.0.22          spatstat.data_3.1-2
# [123] leiden_0.4.3.1            uwot_0.1.16
# [125] DelayedMatrixStats_1.20.0 shiny_1.8.1.1
# [127] rjson_0.2.23              nlme_3.1-165
# [129] lifecycle_1.0.4           jsonlite_1.8.8
# [131] carData_3.0-5             network_1.19.0
# [133] BiocNeighbors_1.16.0      viridisLite_0.4.2
# [135] fansi_1.0.6               pillar_1.9.0
# [137] lattice_0.22-6            fastmap_1.2.0
# [139] httr_1.4.7                survival_3.7-0
# [141] glue_1.7.0                FNN_1.1.4
# [143] png_0.1-8                 iterators_1.0.14
# [145] stringi_1.8.4             BiocSingular_1.14.0
# [147] irlba_2.3.5.1             future.apply_1.11.2


