# Comparisson of the TAGs transcriptional profile to Kameneva human SCPs

# Load the libraries ----
library(Seurat)
library(SingleCellExperiment)
library(dplyr)
library(SingleR)
library(biomaRt)
library(org.Hs.eg.db)
library(org.Mm.eg.db)

# Define the directories ----
pathOutput = "/scratch/projects/scc_initiation/results/joint_analysis_WT/annotation/" # where figures are to be saved
pathObjects = "/scratch/projects/scc_initiation/results/joint_analysis_WT/objects/" # where objects are to be saved

# Import the scc WT object ----
scc.sce <- readRDS(paste0(pathObjects, "mSCC_wt_joint_scvi.RDS")) 

# Subset the sce object using the clusters of interest
scc.sce$ann_3 %>% table()
my.cells.oi <- colnames(scc.sce)[scc.sce$ann_3 %in% "TAGs"]
scc.wt.tags.sce <- scc.sce[ , my.cells.oi]
scc.wt.tags.sce

rm(scc.sce)
gc()

# Retrieve the reference dataset
# Import the kameneva human adrenal gland object (available at: http://pklab.med.harvard.edu/artem/adrenal/data/Seurat/adrenal.mouse.seurat.rds)
adrenal.human.seurat <- readRDS(paste0(pathObjects, "kameneva.adrenal.human.RDS"))

# Check the annotations to be used for SingleR predictions
adrenal.human.seurat@meta.data$fate %>% unique()

# Convert the gene IDs from human to mouse
# Define the databases to use
human <- useMart("ensembl", dataset = "hsapiens_gene_ensembl", host = "dec2021.archive.ensembl.org")
mouse <- useMart("ensembl", dataset = "mmusculus_gene_ensembl", host = "dec2021.archive.ensembl.org")

# Create a dataframe that has information of the gene_id and gene_name
my.genes <- adrenal.human.seurat %>% rownames()
my.genes %>% length()

# Retrieve the data frame with the converted gene names
kameneva.to.mouse.genes <- getLDS(attributes = c('ensembl_gene_id',
                                                 'external_gene_name'), 
                                  filters = 'external_gene_name', 
                                  values = my.genes,
                                  mart = human,
                                  attributesL = c('ensembl_gene_id',
                                                  'external_gene_name'), 
                                  martL = mouse, 
                                  uniqueRows=T)

kameneva.to.mouse.genes %>% dim()
kameneva.to.mouse.genes$Gene.stable.ID %>% unique() %>% length()
kameneva.to.mouse.genes$Gene.name.1 %>% unique() %>% length()
kameneva.to.mouse.genes$Gene.name %>% unique() %>% length()
# Remove duplicated genes
kameneva.to.mouse.genes$Gene.name[duplicated(kameneva.to.mouse.genes$Gene.name)]
kameneva.to.mouse.genes.FTD <- kameneva.to.mouse.genes[!duplicated(kameneva.to.mouse.genes$Gene.name), ]
kameneva.to.mouse.genes.FTD %>% dim()

# Convert to sce 
kameneva.sce <- as.SingleCellExperiment(adrenal.human.seurat)
rm(adrenal.human.seurat)
gc()
# Subset the object using only the matched genes
kameneva.sce <- kameneva.sce[kameneva.to.mouse.genes.FTD$Gene.name, ]
kameneva.sce
gc()

# Transfer the new gene names to the object
# Check the gene order matches
all(rownames(rowData(kameneva.sce)) == kameneva.to.mouse.genes.FTD$Gene.name)
# Transfer the gene names
rownames(kameneva.sce) <-  kameneva.to.mouse.genes.FTD$Gene.name.1
rownames(kameneva.sce@assays@data@listData$counts) <- rownames(kameneva.sce)
rownames(kameneva.sce@assays@data@listData$logcounts) <- rownames(kameneva.sce)
rowData(kameneva.sce)

# Comparison of TAGs profile to Kameneva's human adrenal gland dataset 
pred.ann.tags.kameneva <- SingleR(test = scc.wt.tags.sce,
                             method = "cluster",
                             de.method = "wilcox",
                             clusters = scc.wt.tags.sce$ann_3, 
                             ref = kameneva.sce,
                             assay.type.test=1, 
                             labels = kameneva.sce$fate
)

# Examine the scores for the annotations
plotScoreHeatmap(pred.ann.tags.kameneva, show_colnames = F)

# Export the plot
somePDFPath = paste0(pathOutput, "scc_WT_joint_singleR_heatmap_predicted_TAGs_kameneva.pdf")
pdf(file=somePDFPath, height = 3, width = 4.75)
plotScoreHeatmap(pred.ann.tags.kameneva, show_colnames = F)
dev.off()

# # Retrieve the session info
# # sessionInfo()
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
#   [1] parallel  stats4    stats     graphics  grDevices utils     datasets  methods   base     
# 
# other attached packages:
#   [1] org.Mm.eg.db_3.11.4         org.Hs.eg.db_3.11.4         AnnotationDbi_1.50.3        biomaRt_2.44.4             
# [5] SingleR_1.2.4               dplyr_1.0.5                 SeuratObject_4.0.0          Seurat_4.0.1               
# [9] SingleCellExperiment_1.10.1 SummarizedExperiment_1.18.2 DelayedArray_0.14.1         matrixStats_0.58.0         
# [13] Biobase_2.48.0              GenomicRanges_1.40.0        GenomeInfoDb_1.24.2         IRanges_2.22.2             
# [17] S4Vectors_0.26.1            BiocGenerics_0.34.0        
# 
# loaded via a namespace (and not attached):
#   [1] circlize_0.4.13               AnnotationHub_2.20.2          BiocFileCache_1.12.1         
# [4] plyr_1.8.6                    igraph_1.2.6                  lazyeval_0.2.2               
# [7] splines_4.0.2                 BiocParallel_1.22.0           listenv_0.8.0                
# [10] scattermore_0.7               scater_1.16.2                 ggplot2_3.3.3                
# [13] digest_0.6.27                 htmltools_0.5.1.1             viridis_0.6.0                
# [16] fansi_0.4.2                   magrittr_2.0.1                memoise_2.0.0                
# [19] tensor_1.5                    cluster_2.1.2                 ROCR_1.0-11                  
# [22] limma_3.44.3                  globals_0.14.0                askpass_1.1                  
# [25] spatstat.sparse_2.0-0         prettyunits_1.1.1             colorspace_2.0-0             
# [28] blob_1.2.1                    rappdirs_0.3.3                ggrepel_0.9.1                
# [31] crayon_1.4.1                  RCurl_1.98-1.3                jsonlite_1.7.2               
# [34] spatstat.data_2.1-0           survival_3.2-11               zoo_1.8-9                    
# [37] glue_1.4.2                    polyclip_1.10-0               gtable_0.3.0                 
# [40] zlibbioc_1.34.0               XVector_0.28.0                leiden_0.3.7                 
# [43] BiocSingular_1.4.0            shape_1.4.6                   future.apply_1.7.0           
# [46] abind_1.4-5                   scales_1.1.1                  pheatmap_1.0.12              
# [49] edgeR_3.30.3                  DBI_1.1.1                     miniUI_0.1.1.1               
# [52] Rcpp_1.0.6                    progress_1.2.2                viridisLite_0.4.0            
# [55] xtable_1.8-4                  dqrng_0.2.1                   reticulate_1.19              
# [58] spatstat.core_2.1-2           bit_4.0.4                     rsvd_1.0.5                   
# [61] htmlwidgets_1.5.3             httr_1.4.2                    RColorBrewer_1.1-2           
# [64] ellipsis_0.3.1                ica_1.0-2                     farver_2.1.0                 
# [67] XML_3.99-0.6                  pkgconfig_2.0.3               uwot_0.1.10                  
# [70] dbplyr_2.1.1                  deldir_0.2-10                 locfit_1.5-9.4               
# [73] utf8_1.2.1                    tidyselect_1.1.0              rlang_0.4.10                 
# [76] reshape2_1.4.4                later_1.2.0                   munsell_0.5.0                
# [79] BiocVersion_3.11.1            tools_4.0.2                   cachem_1.0.4                 
# [82] generics_0.1.0                RSQLite_2.2.7                 ExperimentHub_1.14.2         
# [85] ggridges_0.5.3                stringr_1.4.0                 fastmap_1.1.0                
# [88] yaml_2.2.1                    goftest_1.2-2                 bit64_4.0.5                  
# [91] fitdistrplus_1.1-3            purrr_0.3.4                   RANN_2.6.1                   
# [94] pbapply_1.4-3                 future_1.21.0                 nlme_3.1-152                 
# [97] mime_0.10                     scran_1.16.0                  xml2_1.3.2                   
# [100] compiler_4.0.2                beeswarm_0.3.1                plotly_4.9.3                 
# [103] curl_4.3                      png_0.1-7                     interactiveDisplayBase_1.26.3
# [106] spatstat.utils_2.1-0          statmod_1.4.36                tibble_3.1.1                 
# [109] stringi_1.5.3                 lattice_0.20-41               Matrix_1.3-2                 
# [112] vctrs_0.3.7                   pillar_1.6.0                  lifecycle_1.0.0              
# [115] BiocManager_1.30.12           GlobalOptions_0.1.2           spatstat.geom_2.1-0          
# [118] lmtest_0.9-38                 RcppAnnoy_0.0.18              BiocNeighbors_1.6.0          
# [121] data.table_1.14.0             cowplot_1.1.1                 bitops_1.0-7                 
# [124] irlba_2.3.3                   httpuv_1.6.0                  patchwork_1.1.1              
# [127] R6_2.5.0                      promises_1.2.0.1              KernSmooth_2.23-18           
# [130] gridExtra_2.3                 vipor_0.4.5                   parallelly_1.24.0            
# [133] codetools_0.2-18              MASS_7.3-53.1                 assertthat_0.2.1             
# [136] openssl_1.4.3                 sctransform_0.3.2             GenomeInfoDbData_1.2.3       
# [139] hms_1.0.0                     mgcv_1.8-35                   grid_4.0.2                   
# [142] rpart_4.1-15                  tidyr_1.1.3                   DelayedMatrixStats_1.10.1    
# [145] Rtsne_0.15                    shiny_1.6.0                   ggbeeswarm_0.6.0      




