
# Load the libraries ----
library(Seurat)
library(SingleCellExperiment)
library(dplyr)
library(ComplexHeatmap)
library(circlize)
library(SingleR)

# Define the directories ----
pathOutput = "/scratch/projects/scc_initiation/results/joint_analysis_WT/annotation/" # where figures are to be saved
pathObjects = "/scratch/projects/scc_initiation/results/joint_analysis_WT/objects/" # where objects are to be saved

# Performing cell annotation refinement with singleR ----
# Import the scc WT object
scc.sce <- readRDS(paste0(pathObjects, "mSCC_wt_joint_scvi.RDS")) 

# Subset the sce object
glia.cl <- "Glia"
my.glia <- colData(scc.sce)[scc.sce$ann_collapsed == glia.cl, ] %>% rownames()
scc.wt.glia.sce <- scc.sce[ , my.glia]

# Retrieve the reference dataset
# Import the Kastriti's object
kastriti.SCs.seu <- readRDS(paste0(pathObjects, "Kastriti_mSCs_data.RDS"))
# Check the low dimensional representation of the data
DimPlot(kastriti.SCs.seu)
# Convert to sce
kastriti.SCs.sce <- as.SingleCellExperiment(kastriti.SCs.seu)


# Perform the annotation of the cells in the glia cluster with the kastriti dataset ----
pred.scc.wt <- SingleR(test = scc.wt.glia.sce,
                              de.method = 'wilcox',
                              ref = kastriti.SCs.sce,
                              assay.type.test=1,
                              labels = kastriti.SCs.sce$milestones2
)

unique(pred.scc.wt$pruned.labels)

# Examine the scores for the annotations
plotScoreHeatmap(pred.scc.wt, 
                 cluster_rows = T, 
                 normalize = T # T is the default and it normalizes the values to lie between  [0,1]
                 )

# Transfer the SingleR predicted annotations to the sce object
# Check the cells order
all(pred.scc.wt@rownames == colnames(scc.wt.glia.sce))
# Transfer the predicted annotations
scc.wt.glia.sce$kastriti_ann <- factor(pred.scc.wt$labels, levels = c("nmSC",
                                                                             "SC",
                                                                             "mSC",
                                                                             "tSC",
                                                                             "late_NCC1",
                                                                             "NCC1",
                                                                             "NCC2",
                                                                             "SCP"))


# Make a heatmap with the scores and the genes of interest ----
## Scores heatmap
# Retrieve the scores as a table
scores <- pred.scc.wt$scores %>% as.data.frame()
scores
rownames(scores) <- pred.scc.wt@rownames
scores %>% head()
t(scores)[1:10, 1:5]
scores <- t(scores)

all(colnames(scores) == colnames(scc.wt.glia.sce))

# Rescale the values per cell to fit the range [0,1] (as done by default in singleR plotting)
# Define the values range per column
maxs <- apply(scores, 2, max)
mins <- apply(scores, 2, min)
# Scale the values per column
scores.norm <- scale(scores, center = mins, scale = maxs - mins)


# Define the annotations
metadata <- colData(scc.wt.glia.sce)
sample <- metadata$Sample
names(sample) <- rownames(metadata)

annotation.df <- as.data.frame(metadata$kastriti_ann)
colnames(annotation.df) <- "kastriti_ann"
rownames(annotation.df) <- rownames(metadata)

# Filter the data and annotations
# Filtered annotations
annotation.df$kastriti_ann %>% unique()
annotation <- annotation.df[annotation.df$kastriti_ann %in% c("nmSC","SC","mSC"), ]

# Redefine the annotation for the TAGs
annotation <- as.character(annotation)
annotation[annotation %in% c("nmSC","SC")] <- "TAGs"
names(annotation) <- rownames(annotation.df)[annotation.df$kastriti_ann %in% c("nmSC","SC","mSC")]

# Filter the scores to keep the cells of interest
scores.norm %>% dim()
scores.norm <- scores.norm[ , names(annotation)]
scores.norm %>% dim()

# Annotations
column_ha <- HeatmapAnnotation(annotation = annotation,
                               col = list(annotation = c("TAGs" = "lightblue",
                                                "mSC" = "gray50"
                                                )
                               ))


# Define the color space for the heatmap with the scores
cor_start = 0
cor_end = 1 # The score now ranges between [0,1]
n_break = 50
col_fun = circlize::colorRamp2(seq(cor_start,
                                   cor_end,
                                   length.out = n_break),
                               viridis::viridis(n_break))

# Define the legend parameters format
legend_param <- list(title = "score", # name
                     at = c(0, 1), # positions for the labels
                     labels = c("low", "high") # labels at defined positions
                     )

# Plot the heatmap
set.seed(1234)
heatm.scores <- Heatmap(scores.norm, 
                          show_row_names = T, 
                          show_column_names = F, 
                          name = "score", 
                          row_title_gp = gpar(fontsize = 8.5),
                          col = col_fun,
                          cluster_rows = T,
                          row_names_gp = gpar(fontsize = 7),
                          cluster_columns = F,
                          border = T, 
                        heatmap_legend_param = legend_param,
                          column_split = annotation,
                          column_title = NULL,
                          top_annotation = column_ha,
                          use_raster = T
) 

heatm.scores

## Heatmap genes of interest
# Define the genes set of interest
genes.oi <- c("Ngfr", 
              "Sox2",
              "Mbp"
)

# Define the data
data <- logcounts(scc.wt.glia.sce)
data %>% dim()
data[1:5 , 1:10]

# Filter the data to keep the cells of interest
data <- data[ , names(annotation)]
data %>% dim()
data[1:5 , 1:10]


# Filter the data using the genes of interest
# Check if all the genes can be found in the dataset
table(genes.oi %in% rownames(data))
data.zsc <- data[genes.oi, ]
data.zsc %>% dim()
# Compute z-score normalization
data.zsc <- t(as.data.frame((scale(t(data.zsc)))))
# Check for NA entries and remove them
is.na(data.zsc) %>% table()
is.na(rowSums(data.zsc)) %>% table()
data.zsc <- data.zsc[!is.na(rowSums(data.zsc)), ]
data.zsc %>% dim()

# Plot the heatmap
set.seed(1234)
heatm.genes.oi <- Heatmap(data.zsc, 
                          show_row_names = T, 
                          show_column_names = F, 
                          name = "zscore", 
                          row_title_gp = gpar(fontsize = 8.5),
                          cluster_rows = T,
                          row_names_gp = gpar(fontsize = 7),
                          cluster_columns = F,
                          border = T,
                          column_title = NULL,
                          use_raster = T
) 

heatm.genes.oi

# Export the plot
somePDFPath = paste0(pathOutput, "scc_WT_joint_singleR_heatmap_kastriti_predictions.pdf")
pdf(file=somePDFPath, height = 3, width = 6.5)
heatm.scores %v% heatm.genes.oi
dev.off()


# Transferring the annotations to the sce object ----
# Retrieve the coldata
scc.coldata <- colData(scc.sce)
# Check the new glia predicted annotations based on Kastriti's data
scc.wt.glia.sce$kastriti_ann %>% table()
# Create a new column to store the updated annotation
scc.coldata$ann_2 <- as.character(scc.coldata$ann_collapsed)
scc.coldata[colnames(scc.wt.glia.sce), ]$ann_2 <- as.character(scc.wt.glia.sce$kastriti_ann)
# Inspect the updated annotations
scc.coldata
scc.coldata[colnames(scc.wt.glia.sce), ]
scc.coldata$ann_2 %>% table()
# Define the TAGs cluster
scc.coldata$ann_3 <- as.character(scc.coldata$ann_2)
scc.coldata[scc.coldata$ann_2 %in% c("SC", "nmSC"), ]$ann_3 <- "TAGs"
scc.coldata$ann_3 %>% table()

# Export the new annotations
saveRDS(scc.coldata, paste0(pathObjects, "scc_wt_joint_coldata.RDS"))
# Export the annotations as csv to add them to the anndata object
write.csv(as.data.frame(scc.coldata), paste0(pathObjects, "scc_wt_joint_coldata.csv"))

# Transfer the annotations
# Check that cells order matches
all(rownames(scc.coldata) == colnames(scc.sce))
# Transfer the annotations
scc.sce$ann_2 <- as.factor(scc.coldata$ann_2)
scc.sce$ann_3 <- as.factor(scc.coldata$ann_3)
scc.sce$ann_2 %>% levels()
scc.sce$ann_3 %>% levels()

# Export the updated sce object
saveRDS(scc.sce, paste0(pathObjects, "mSCC_wt_joint_scvi.RDS"))

# # Retrieve the session info
# sessionInfo()
# 
# R version 4.0.2 (2020-06-22)
# Platform: x86_64-apple-darwin17.0 (64-bit)
# Running under: OS X  26.2
# 
# Matrix products: default
# LAPACK: /Library/Frameworks/R.framework/Versions/4.0/Resources/lib/libRlapack.dylib
# 
# locale:
#   [1] C.UTF-8/C.UTF-8/C.UTF-8/C/C.UTF-8/C.UTF-8
# 
# attached base packages:
#   [1] grid      parallel  stats4    stats     graphics  grDevices utils     datasets  methods   base     
# 
# other attached packages:
#   [1] SingleR_1.2.4               circlize_0.4.13             ComplexHeatmap_2.4.3        dplyr_1.0.5                
# [5] SeuratObject_4.0.0          Seurat_4.0.1                SingleCellExperiment_1.10.1 SummarizedExperiment_1.18.2
# [9] DelayedArray_0.14.1         matrixStats_0.58.0          Biobase_2.48.0              GenomicRanges_1.40.0       
# [13] GenomeInfoDb_1.24.2         IRanges_2.22.2              S4Vectors_0.26.1            BiocGenerics_0.34.0        
# 
# loaded via a namespace (and not attached):
#   [1] AnnotationHub_2.20.2          BiocFileCache_1.12.1          plyr_1.8.6                   
# [4] igraph_1.2.6                  lazyeval_0.2.2                splines_4.0.2                
# [7] BiocParallel_1.22.0           listenv_0.8.0                 scattermore_0.7              
# [10] scater_1.16.2                 ggplot2_3.3.3                 digest_0.6.27                
# [13] htmltools_0.5.1.1             viridis_0.6.0                 fansi_0.4.2                  
# [16] magrittr_2.0.1                memoise_2.0.0                 tensor_1.5                   
# [19] cluster_2.1.2                 ROCR_1.0-11                   limma_3.44.3                 
# [22] globals_0.14.0                spatstat.sparse_2.0-0         colorspace_2.0-0             
# [25] rappdirs_0.3.3                blob_1.2.1                    ggrepel_0.9.1                
# [28] crayon_1.4.1                  RCurl_1.98-1.3                jsonlite_1.7.2               
# [31] spatstat.data_2.1-0           survival_3.2-11               zoo_1.8-9                    
# [34] glue_1.4.2                    polyclip_1.10-0               gtable_0.3.0                 
# [37] zlibbioc_1.34.0               XVector_0.28.0                leiden_0.3.7                 
# [40] GetoptLong_1.0.5              BiocSingular_1.4.0            future.apply_1.7.0           
# [43] shape_1.4.6                   abind_1.4-5                   scales_1.1.1                 
# [46] pheatmap_1.0.12               edgeR_3.30.3                  DBI_1.1.1                    
# [49] miniUI_0.1.1.1                Rcpp_1.0.6                    viridisLite_0.4.0            
# [52] xtable_1.8-4                  clue_0.3-60                   dqrng_0.2.1                  
# [55] reticulate_1.19               spatstat.core_2.1-2           bit_4.0.4                    
# [58] rsvd_1.0.5                    htmlwidgets_1.5.3             httr_1.4.2                   
# [61] RColorBrewer_1.1-2            ellipsis_0.3.1                ica_1.0-2                    
# [64] farver_2.1.0                  pkgconfig_2.0.3               dbplyr_2.1.1                 
# [67] uwot_0.1.10                   deldir_0.2-10                 locfit_1.5-9.4               
# [70] utf8_1.2.1                    labeling_0.4.2                AnnotationDbi_1.50.3         
# [73] tidyselect_1.1.0              rlang_0.4.10                  reshape2_1.4.4               
# [76] later_1.2.0                   munsell_0.5.0                 BiocVersion_3.11.1           
# [79] tools_4.0.2                   cachem_1.0.4                  generics_0.1.0               
# [82] RSQLite_2.2.7                 ExperimentHub_1.14.2          ggridges_0.5.3               
# [85] stringr_1.4.0                 fastmap_1.1.0                 yaml_2.2.1                   
# [88] goftest_1.2-2                 bit64_4.0.5                   fitdistrplus_1.1-3           
# [91] purrr_0.3.4                   RANN_2.6.1                    pbapply_1.4-3                
# [94] future_1.21.0                 nlme_3.1-152                  mime_0.10                    
# [97] scran_1.16.0                  compiler_4.0.2                beeswarm_0.3.1               
# [100] interactiveDisplayBase_1.26.3 curl_4.3                      plotly_4.9.3                 
# [103] png_0.1-7                     spatstat.utils_2.1-0          statmod_1.4.36               
# [106] tibble_3.1.1                  stringi_1.5.3                 lattice_0.20-41              
# [109] Matrix_1.3-2                  vctrs_0.3.7                   pillar_1.6.0                 
# [112] lifecycle_1.0.0               BiocManager_1.30.12           spatstat.geom_2.1-0          
# [115] lmtest_0.9-38                 GlobalOptions_0.1.2           RcppAnnoy_0.0.18             
# [118] BiocNeighbors_1.6.0           data.table_1.14.0             cowplot_1.1.1                
# [121] bitops_1.0-7                  irlba_2.3.3                   httpuv_1.6.0                 
# [124] patchwork_1.1.1               R6_2.5.0                      promises_1.2.0.1             
# [127] KernSmooth_2.23-18            gridExtra_2.3                 vipor_0.4.5                  
# [130] parallelly_1.24.0             codetools_0.2-18              MASS_7.3-53.1                
# [133] assertthat_0.2.1              rjson_0.2.20                  sctransform_0.3.2            
# [136] GenomeInfoDbData_1.2.3        mgcv_1.8-35                   rpart_4.1-15                 
# [139] tidyr_1.1.3                   DelayedMatrixStats_1.10.1     Rtsne_0.15                   
# [142] shiny_1.6.0                   ggbeeswarm_0.6.0    


