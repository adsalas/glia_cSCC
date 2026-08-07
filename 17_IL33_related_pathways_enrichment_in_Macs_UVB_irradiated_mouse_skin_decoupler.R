
# NOTE:
#      RUn inside the r_env

# Load the libraries ----
library(Seurat)
library(decoupleR)
library(ComplexHeatmap)
# Only needed for data handling and plotting
library(dplyr)
library(tibble)
library(tidyr)
library(patchwork)
library(ggplot2)
library(pheatmap)
library(OmnipathR)

# Define the directories ----
pathOutput = "path/to/output/" # where figures are to be saved
pathObjects = "path/to/objects/" # where objects are to be saved


# Import the objects ----
seu.skin.uvb <- readRDS(paste0(pathObjects, "seu.skin.uvb.RDS"))


# Perform decoupler pathway analysis ----
# Load the Progeny database
net <- get_progeny(organism = 'mouse', top = 500)

# Extract the normalized log-transformed counts
mat <- seu.skin.uvb@assays$RNA@data
mat[1:10, 1:5]

rm(seu.skin.uvb)
gc()

# Run mlm
acts <- run_mlm(mat=mat, net=net, .source='source', .target='target',
                .mor='weight', minsize = 5)
acts

# Save the result
# saveRDS(acts, paste0(pathObjects, "seu.skin.uvb.res.decoupleR.RDS"))

# Retrieve the metadata from the seurat object
seu.meta <- seu.skin.uvb@meta.data %>% as.data.frame()

# Visualization ----
# Scale the scores
# Change the arrangement of the data
acts_wide <- acts %>%
  pivot_wider(id_cols = 'source', names_from = 'condition',
              values_from = 'score') %>%
  column_to_rownames('source')

acts_wide[1:10, 1:5]

# Create a Seurat object
sobj.sub <- CreateSeuratObject(acts_wide)
# Scale the data
sobj.sub <- ScaleData(sobj.sub)

# Heatmap representation ----
# Transfer the metadata
# Subset if needed
if (all(colnames(sobj.sub) == rownames(seu.meta)) == FALSE) {
  seu.meta <- seu.meta[colnames(sobj.sub), ]
}
all(colnames(sobj.sub) == rownames(seu.meta))

sobj.sub <- AddMetaData(sobj.sub, metadata = seu.meta)
sobj.sub <- SetIdent(sobj.sub, value = "seurat_clusters")

# Extract activities from the object as a long dataframe
# df <- t(as.matrix(sobj.sub@assays$RNA@scale.data)) %>% # scaled scores for comparing which pathways are more relevant for each cluster
df <- t(as.matrix(sobj.sub@assays$RNA@data)) %>% # using non-scaled (per pathway over all cells) scores to check active pathways in the cluster of interest
  as.data.frame() %>%
  mutate(cluster = Idents(sobj.sub)) %>%
  pivot_longer(cols = -cluster, names_to = "source", values_to = "score") %>%
  group_by(cluster, source) %>%
  summarise(mean = mean(score))

# Transform to wide matrix
top_acts_mat <- df %>%
  pivot_wider(id_cols = 'cluster', names_from = 'source',
              values_from = 'mean') %>%
  column_to_rownames('cluster') %>%
  as.matrix()


# Create heatmap with Complexheatmap
# Define the data
my.data <- t(top_acts_mat["4", ][order(top_acts_mat["4", ], decreasing = T)]) # only cluster representing Macs

# Define the color for the rownames
pathway.names <- colnames(my.data)
names(pathway.names) <- rep("black", length(pathway.names))
names(pathway.names)[pathway.names == "NFkB"] <- "red"


# Make the heatmap representation
set.seed(1234)
heatm.pathways <- Heatmap(my.data, 
                          show_column_names = T, 
                          column_names_gp = gpar(col= names(pathway.names)),
                          column_names_side = "top",
                          column_title = "Macs from mouse UVB irradiated \n skin scRNAseq (GSE173385)", 
                          name = "mean pathway\n score", 
                          cluster_rows = F,
                          show_row_dend = F,
                          cluster_columns = F,
                          border = T, 
                          use_raster = T # This allows the plot not to be exported as a full vector graphics object
) 

heatm.pathways

# Export the plot
somePDFPath = paste0(pathOutput, "IL33_singaling_in_Macs_UVB_irradiated_mouse_skin_GSE173385_decoupleR_heatmap.pdf")
pdf(file=somePDFPath, height = 2.4, width = 5.3)
heatm.pathways
dev.off()


# # Retrieve the R session information
# sessionInfo()
# 
# R version 4.2.3 (2023-03-15)
# Platform: x86_64-apple-darwin13.4.0 (64-bit)
# Running under: macOS 26.2
# 
# Matrix products: default
# LAPACK: /Users/asalas/opt/anaconda3/envs/r_env/lib/libopenblasp-r0.3.23.dylib
# 
# locale:
#   [1] C.UTF-8/C.UTF-8/C.UTF-8/C/C.UTF-8/C.UTF-8
# 
# attached base packages:
#   [1] grid      stats     graphics  grDevices utils     datasets  methods   base     
# 
# other attached packages:
#   [1] ComplexHeatmap_2.14.0 SeuratObject_4.1.4    Seurat_4.1.1          OmnipathR_3.13.27    
# [5] pheatmap_1.0.12       ggplot2_3.5.1         patchwork_1.2.0       tidyr_1.3.1          
# [9] tibble_3.2.1          dplyr_1.1.4           decoupleR_2.9.7      
# 
# loaded via a namespace (and not attached):
#   [1] circlize_0.4.16       readxl_1.4.3          backports_1.5.0       selectr_0.4-2        
# [5] plyr_1.8.9            igraph_2.0.3          lazyeval_0.2.2        sp_2.1-4             
# [9] splines_4.2.3         BiocParallel_1.32.6   listenv_0.9.1         scattermore_1.2      
# [13] digest_0.6.37         foreach_1.5.2         htmltools_0.5.8.1     viridis_0.6.5        
# [17] fansi_1.0.6           magrittr_2.0.3        checkmate_2.3.2       memoise_2.0.1        
# [21] doParallel_1.0.17     tensor_1.5            cluster_2.1.6         ROCR_1.0-11          
# [25] tzdb_0.4.0            globals_0.16.3        readr_2.1.5           matrixStats_1.4.1    
# [29] vroom_1.6.5           R.utils_2.12.3        timechange_0.3.0      spatstat.sparse_3.1-0
# [33] prettyunits_1.2.0     colorspace_2.1-1      blob_1.2.4            rvest_1.0.4          
# [37] rappdirs_0.3.3        ggrepel_0.9.6         xfun_0.48             crayon_1.5.3         
# [41] jsonlite_1.8.9        progressr_0.14.0      spatstat.data_3.1-2   iterators_1.0.14     
# [45] survival_3.7-0        zoo_1.8-12            glue_1.8.0            polyclip_1.10-6      
# [49] gtable_0.3.5          leiden_0.4.3.1        GetoptLong_1.0.5      shape_1.4.6.1        
# [53] future.apply_1.11.2   BiocGenerics_0.44.0   abind_1.4-5           scales_1.3.0         
# [57] DBI_1.2.3             spatstat.random_3.2-3 miniUI_0.1.1.1        Rcpp_1.0.13          
# [61] viridisLite_0.4.2     xtable_1.8-4          progress_1.2.3        clue_0.3-66          
# [65] reticulate_1.38.0     spatstat.core_2.4-4   bit_4.0.5             stats4_4.2.3         
# [69] htmlwidgets_1.6.4     httr_1.4.7            RColorBrewer_1.1-3    ica_1.0-3            
# [73] pkgconfig_2.0.3       XML_3.99-0.17         R.methodsS3_1.8.2     uwot_0.2.2           
# [77] deldir_1.0-9          utf8_1.2.4            tidyselect_1.2.1      rlang_1.1.4          
# [81] reshape2_1.4.4        later_1.3.2           munsell_0.5.1         cellranger_1.1.0     
# [85] tools_4.2.3           cachem_1.1.0          cli_3.6.3             generics_0.1.3       
# [89] RSQLite_2.3.4         ggridges_0.5.6        evaluate_1.0.0        stringr_1.5.1        
# [93] fastmap_1.2.0         yaml_2.3.10           goftest_1.2-3         knitr_1.48           
# [97] bit64_4.0.5           fitdistrplus_1.1-11   zip_2.3.1             purrr_1.0.2          
# [101] RANN_2.6.1            pbapply_1.7-2         future_1.33.2         nlme_3.1-166         
# [105] mime_0.12             R.oo_1.26.0           xml2_1.3.6            compiler_4.2.3       
# [109] rstudioapi_0.17.1     plotly_4.10.4         curl_5.2.3            png_0.1-8            
# [113] spatstat.utils_3.0-5  stringi_1.8.4         logger_0.3.0          lattice_0.22-6       
# [117] Matrix_1.6-1          vctrs_0.6.5           pillar_1.9.0          lifecycle_1.0.4      
# [121] GlobalOptions_0.1.2   spatstat.geom_3.2-9   lmtest_0.9-40         RcppAnnoy_0.0.22     
# [125] data.table_1.16.0     cowplot_1.1.3         irlba_2.3.5.1         httpuv_1.6.15        
# [129] R6_2.5.1              promises_1.3.0        KernSmooth_2.23-22    gridExtra_2.3        
# [133] IRanges_2.32.0        parallelly_1.38.0     codetools_0.2-20      MASS_7.3-60          
# [137] rjson_0.2.23          withr_3.0.1           sctransform_0.4.1     S4Vectors_0.36.2     
# [141] mgcv_1.9-1            parallel_4.2.3        hms_1.1.3             rpart_4.1.23         
# [145] rmarkdown_2.28        Cairo_1.6-0           Rtsne_0.17            shiny_1.8.1.1        
# [149] lubridate_1.9.3   
