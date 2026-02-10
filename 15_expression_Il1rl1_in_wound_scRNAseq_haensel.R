# Check the expression of Il1r1l in wound healing data from Haensel

# Load the libraries ----
library(Seurat)
library(ggplot2)
library(dplyr)

# Define the directories ----
pathScripts = "path/to/scripts/"
pathOutput = '/scratch/projects/scc_initiation/joint_analysis_WT/results/il1rl1_exp/' # where figures are to be saved
pathObjects = "/scratch/projects/scc_initiation/joint_analysis_WT/objects/" # where objects are to be saved

# Load scripts
source(paste0(pathScripts, "scPalette_function.R"))

# Import the objects ----
wound.seu <- readRDS(paste0(pathObjects, "Wound_Haensel_seurat.RDS"))

# Subset for the uninjured skin to check expression in normal skin populations ----
# Set the Idents of the object
wound.seu <- SetIdent(wound.seu, value = "Condition2")
unique(Idents(wound.seu))
# Subset the object
wound.seu.uninj <- subset(wound.seu, idents = "uninjured")
# Reset the Idents of the object
wound.seu.uninj <- SetIdent(wound.seu.uninj, value = "cell.ann.collapsed")
unique(Idents(wound.seu.uninj))
unique(wound.seu.uninj$Condition2)


# Represent the expression of the gene of interest as a violin plot ----
# Create a dataframe to store the information
data <- wound.seu.uninj@assays$RNA@data

# Arrange the data frame and include the annotations as a new column
data1 <- data["Il1rl1", ] %>% as.data.frame()
colnames(data1) <- "Il1rl1"
data1$cluster <- wound.seu.uninj$cell.ann.collapsed

# Filter the clusters with less than 10 cells
wound.seu.uninj$cell.ann.collapsed %>% table()
cl.remove <- c('Basoph')
my.clust <- rownames(data1)[!data1$cluster %in% cl.remove]
data1 <- data1[my.clust , ]
data1 %>% dim()

# Define the colors
n <- length(unique(data1$cluster))
my.col <- scPalette(n)

# Make the plot
p1 <- ggplot(data1, aes(x= cluster, y= Il1rl1, fill= cluster)) +
  geom_violin(trim = FALSE, scale = "width") + 
  scale_fill_manual(values = my.col) +
  theme_classic() + 
  ylab("Il1rl1 (scvi normalized expression)") +
  ggtitle("Uninjured skin Haensel") +
  theme(legend.position = "none")

# Export the representation
somePDFPath = paste0(pathOutput, "violinplot_Il1rl1_expression_glia_haensel_uninjured_skin.pdf")
pdf(file=somePDFPath, height = 4, width = 11)
p1
dev.off()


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
#   [1] stats     graphics  grDevices utils     datasets  methods   base     
# 
# other attached packages:
#   [1] dplyr_1.0.5        ggplot2_3.3.3      SeuratObject_4.0.0 Seurat_4.0.1      
# 
# loaded via a namespace (and not attached):
#   [1] nlme_3.1-152          matrixStats_0.58.0    spatstat.sparse_2.0-0 RcppAnnoy_0.0.18     
# [5] RColorBrewer_1.1-2    httr_1.4.2            sctransform_0.3.2     tools_4.0.2          
# [9] utf8_1.2.1            R6_2.5.0              irlba_2.3.3           rpart_4.1-15         
# [13] KernSmooth_2.23-18    uwot_0.1.10           mgcv_1.8-35           DBI_1.1.1            
# [17] lazyeval_0.2.2        colorspace_2.0-0      withr_2.4.2           tidyselect_1.1.0     
# [21] gridExtra_2.3         compiler_4.0.2        plotly_4.9.3          labeling_0.4.2       
# [25] scales_1.1.1          lmtest_0.9-38         spatstat.data_2.1-0   ggridges_0.5.3       
# [29] pbapply_1.4-3         goftest_1.2-2         stringr_1.4.0         digest_0.6.27        
# [33] spatstat.utils_2.1-0  pkgconfig_2.0.3       htmltools_0.5.1.1     parallelly_1.24.0    
# [37] fastmap_1.1.0         htmlwidgets_1.5.3     rlang_0.4.10          GlobalOptions_0.1.2  
# [41] shiny_1.6.0           farver_2.1.0          shape_1.4.6           generics_0.1.0       
# [45] zoo_1.8-9             jsonlite_1.7.2        ica_1.0-2             magrittr_2.0.1       
# [49] patchwork_1.1.1       Matrix_1.3-2          Rcpp_1.0.6            munsell_0.5.0        
# [53] fansi_0.4.2           abind_1.4-5           reticulate_1.19       viridis_0.6.0        
# [57] lifecycle_1.0.0       stringi_1.5.3         MASS_7.3-53.1         Rtsne_0.15           
# [61] plyr_1.8.6            grid_4.0.2            parallel_4.0.2        listenv_0.8.0        
# [65] promises_1.2.0.1      ggrepel_0.9.1         crayon_1.4.1          deldir_0.2-10        
# [69] miniUI_0.1.1.1        lattice_0.20-41       cowplot_1.1.1         splines_4.0.2        
# [73] tensor_1.5            circlize_0.4.13       pillar_1.6.0          igraph_1.2.6         
# [77] spatstat.geom_2.1-0   future.apply_1.7.0    reshape2_1.4.4        codetools_0.2-18     
# [81] leiden_0.3.7          glue_1.4.2            data.table_1.14.0     vctrs_0.3.7          
# [85] png_0.1-7             httpuv_1.6.0          polyclip_1.10-0       gtable_0.3.0         
# [89] RANN_2.6.1            purrr_0.3.4           spatstat.core_2.1-2   tidyr_1.1.3          
# [93] scattermore_0.7       future_1.21.0         assertthat_0.2.1      mime_0.10            
# [97] xtable_1.8-4          later_1.2.0           survival_3.2-11       viridisLite_0.4.0    
# [101] tibble_3.1.1          cluster_2.1.2         globals_0.14.0        fitdistrplus_1.1-3   
# [105] ellipsis_0.3.1        ROCR_1.0-11   


