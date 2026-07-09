# Processing of scvi tools output object

# Load the libraries ----
library(SingleCellExperiment)
library(Matrix)
library(dplyr) 
library(SingleR)
library(ComplexHeatmap)
library(circlize)


# Define the directories ----
pathScripts = "path/to/scripts/" #"path/to/scripts/"
pathOutput = "path/to/output/results/annotation/" # where figures are to be saved
pathObjects =  "path/to/objects/" # where objects are to be saved

# Load scripts
source(paste0(pathScripts, "scPalette_function.R"))

# Import the objects ----
scc.sce <- readRDS(paste0(pathObjects, "sce.sox10.scc.scvi.RDS"))
# SingleR predicted annotations
pred.scc <- readRDS(paste0(pathObjects,"pred_scc_10x_CTL_cKO_multiRef.RDS")) 

# Inspect the outputs from SingleR annotations prediction ----
# Examine the scores for the annotations
plotScoreHeatmap(pred.scc, show_colnames = T)

# Export the plot
somePDFPath = paste0(pathOutput, "scc_10x_CTL_cKO_singleR_heatmap_pred.pdf")
pdf(file=somePDFPath, height = 15, width = 10)
plotScoreHeatmap(pred.scc, show_colnames = T)
dev.off()

# Inspect the expression of reported markers to refine the annotations ----
# Heatmaps with clusters mean expression ----

# Computing the mean expression of each gene per cluster
# Define the dataset
data <- logcounts(scc.sce)
# Retrieve the cluster partitions
cluster <- scc.sce$clusters
names(cluster) <- colnames(scc.sce)
# Create a matrix for storing the mean values
mean.exp <- matrix(nrow = dim(data)[1], 
                   ncol = length(unique(cluster)), 
                   dimnames = list(rownames(data), 
                                   unique(cluster)))

dim(mean.exp)
mean.exp[1:10, 1:5]
# Populate the matrix
for (i in unique(cluster)) {
  cells.x <- cluster[cluster == i] %>% names()
  data.x <- data[ , cells.x]
  mean.exp[ , i] <- rowMeans(data.x) 
}

dim(mean.exp)
mean.exp[1:10, 1:5]

# Define the set of reported markers for the distinct broad annotations
markers.oi <- 
  c("Krt1", 
    "Krt14", 
    "Cst6",
    "Hoxc13", 
    "Krt71",
    "Adipoq", 
    "Pdgfra", 
    "Col1a1",
    "Acta2", 
    "Myod1", 
    "Pecam1",
    "Prox1",
    "Ly6g", 
    "Trbc1",
    "Lyz2", 
    "Itgam",
    "Itgax",
    "Cd207", 
    "Csf1r",
    "Cd1d2",
    "Mcpt8",
    "Hbb-bt",
    "Dct",
    "Mpz"
    )

# Filter the data by the genes of interest
table(markers.oi %in% rownames(mean.exp))
markers.oi <- markers.oi[markers.oi %in% rownames(mean.exp)]
mean.exp.zsc <- mean.exp[markers.oi, ]
dim(mean.exp.zsc)
mean.exp.zsc <- as.matrix(mean.exp.zsc)
# Perform z-score normalization
mean.exp.zsc <- t(as.data.frame((scale(t(mean.exp.zsc)))))

# Define the annotations
cluster.ann <- colnames(mean.exp.zsc) %>% factor()

# Define the color codes
my.col <- scPalette(length(cluster.ann))

names(my.col) <- cluster.ann

# Annotations
column_ha <- HeatmapAnnotation(
  clusters = cluster.ann,
  col = list(
    clusters = my.col))


# Define the color space for the heatmap
cor_start = -2
cor_end = 6
n_break = 30

col_fun = circlize::colorRamp2(seq(cor_start,
                                   cor_end,
                                   length.out = n_break),
                               viridis::magma(n_break))


# Create a new variable to split the columns
split.column.order <- cluster.ann

# Make the heatmap
set.seed(1234)
heatm.mean <- Heatmap(mean.exp.zsc,
                      show_row_names = T,
                      show_column_names = T,
                      col = col_fun,
                      name = "zscore",
                      cluster_rows = F,
                      row_title = NULL,
                      row_names_gp = gpar(fontsize = 7), 
                      cluster_columns = F,
                      column_split = split.column.order,
                      column_title = NULL,
                      border = T,
                      top_annotation = column_ha,
                      use_raster = T)

heatm.mean



# Heatmap with clusters mean expression with refined annotations ----
# Define the final annotations for each cluster
# Create a dataframe containing the original cluster names
old.names <- colnames(mean.exp.zsc) %>% as.data.frame()
colnames(old.names) <- "cl.num"
# Create a dataframe containing the final annotations
new.names <- c("Kera 1 (0)",
               "Kera 2 (1)",
               "Kera 3 (3)",
               "Kera 4 (5)",
               "Kera 5 (6)",
               "Kera 6 (8)",
               "Kera 7 (9)",
               "Kera 8 (10)",
               "Kera 9 (11)",
               "Kera 10 (12)",
               "Kera 11 (13)",
               "Kera Sebaceous Gland (18)",
               "Macrophages (2)",
               "Fibroblasts 1 (4)",
               "Fibroblasts 2 (15)",
               "Endothelial 1 (7)",
               "Endothelial 2 (20)",
               "Neutrophils (14)",
               "Erythrocytes (16)",
               "Myofibroblasts (17)",
               "Glia (19)",
               "Muscle (21)",
               "Lymphatic Endothelial (22)",
               "T-cells (23)",
               "Adipocytes (24)",
               "Melanocytes (25)"
               )


new.names <- new.names %>% as.data.frame()
colnames(new.names) <- "cl.name"
# Add a column with the cluster numbers
new.names$cl.num <- sapply(strsplit(new.names$cl.name, "\\("), function(x) x[2]) %>% gsub(")", "",.)

# Define a column to track the order of the annotations
new.names$cl.order <- 1:dim(new.names)[1]
# Set the order of the new names based on the previous order
new.names <- new.names[match(old.names$cl.num, new.names$cl.num), ]
# Transfer the new names to the exp matrix
all(colnames(mean.exp.zsc) == new.names$cl.num)
colnames(mean.exp.zsc) <- new.names$cl.name

# Set the order of the columns in the exp matrix
cl.order <- new.names[order(new.names$cl.order), ] %>% pull(cl.name)
mean.exp.zsc <- mean.exp.zsc [ , cl.order]

# Define the heatmap annotations
cluster.ann <- colnames(mean.exp.zsc)
cluster.ann <- factor(cluster.ann, levels = cl.order)

# Define the annotations color codes
my.col <- scPalette(length(cluster.ann))

names(my.col) <- cluster.ann

# Annotations
column_ha <- HeatmapAnnotation(
  clusters = cluster.ann,
  col = list(
    clusters = my.col))


# Define the color space for the heatmap
cor_start = -2
cor_end = 6
n_break = 30

col_fun = circlize::colorRamp2(seq(cor_start,
                                   cor_end,
                                   length.out = n_break),
                               viridis::magma(n_break))


# Create a new variable to split the columns
split.column.order <- cluster.ann

# Make the heatmap
set.seed(1234)
heatm.mean.ann <- Heatmap(mean.exp.zsc,
                      show_row_names = T,
                      show_column_names = T,
                      col = col_fun,
                      name = "zscore",
                      cluster_rows = F,
                      row_title = NULL,
                      row_names_gp = gpar(fontsize = 7), 
                      cluster_columns = F,
                      column_split = split.column.order,
                      column_title = NULL,
                      border = T,
                      top_annotation = column_ha,
                      use_raster = T)

heatm.mean.ann

# Export the heatmap
somePDFPath = paste0(pathOutput, "Heatmap_selected_markers_all_scc_10x_CTL_cKO_clusters.pdf")
pdf(file=somePDFPath, height = 5, width = 8)
heatm.mean.ann
dev.off()


# Transferring the annotations to the sce object ----
# Retrieve the coldata
scc.coldata <- colData(scc.sce) %>% as.data.frame()
new.names
# Create a named vector with the new names and the matching cluster as names
new.names.v <- new.names$cl.name
names(new.names.v) <- new.names$cl.num

# Store the defined annotations in the data frame
scc.coldata <- scc.coldata %>% mutate(., ann_1 = new.names.v[as.vector(clusters)])

# Create the collapsed annotations for further analysis
scc.coldata$cell.ann.collapsed <- as.character(scc.coldata$ann_1)

# Remove the cluster numbers for the annotations 
scc.coldata$cell.ann.collapsed <- sapply(strsplit(scc.coldata$cell.ann.collapsed, " "), function(x) x[1])
scc.coldata$cell.ann.collapsed %>% unique()

# Replace the annotations with the final names
my.ann <- grep("Kera", scc.coldata$ann_1, value = T) %>% unique()
scc.coldata[scc.coldata$ann_1 %in% my.ann, ]$cell.ann.collapsed <- 'Kera'

my.ann <- grep("Fib", scc.coldata$ann_1, value = T) %>% unique()
scc.coldata[scc.coldata$ann_1 %in% my.ann, ]$cell.ann.collapsed <- 'Fibs'

my.ann <- grep("Endot", scc.coldata$ann_1, value = T) %>% unique()
scc.coldata[scc.coldata$ann_1 %in% my.ann, ]$cell.ann.collapsed <- 'Endothelial'

my.ann <- grep("Lymp", scc.coldata$ann_1, value = T) %>% unique()
scc.coldata[scc.coldata$ann_1 %in% my.ann, ]$cell.ann.collapsed <- 'Lymphatic Endothelial'

my.ann <- grep("Mac", scc.coldata$ann_1, value = T) %>% unique()
scc.coldata[scc.coldata$ann_1 %in% my.ann, ]$cell.ann.collapsed <- "Macs"

my.ann <- grep("Myofib" , scc.coldata$ann_1, value = T) %>% unique()
scc.coldata[scc.coldata$ann_1 %in% my.ann, ]$cell.ann.collapsed <- "Myofibs" 

my.ann <- grep("Adipo" , scc.coldata$ann_1, value = T) %>% unique()
scc.coldata[scc.coldata$ann_1 %in% my.ann, ]$cell.ann.collapsed <- "Adipo" 

my.ann <- grep("Neut" , scc.coldata$ann_1, value = T) %>% unique()
scc.coldata[scc.coldata$ann_1 %in% my.ann, ]$cell.ann.collapsed <- "Neut"

scc.coldata$cell.ann.collapsed %>% unique()

# Transfer the annotations
# Check that cells order matches 
all(rownames(scc.coldata) == colnames(scc.sce))
# Transfer the annotations
scc.sce$ann_1 <- as.factor(scc.coldata$ann_1)
scc.sce$cell.ann.collapsed <- as.factor(scc.coldata$cell.ann.collapsed)
scc.sce$ann_1 %>% levels()
scc.sce$cell.ann.collapsed %>% levels()
# Inspect the coldata
colData(scc.sce)

# Save the updated object
saveRDS(scc.sce, paste0(pathObjects, "sce.sox10.scc.scvi.RDS"))

# Export the coldata for the DGE analysis
metadata <- colData(scc.sce) %>% as.data.frame()
write.csv(metadata, paste0(pathObjects,"10x_scc_coldata.csv"))

# # Retrieve the session info
# sessionInfo()
# 
# R version 4.0.2 (2020-06-22)
# Platform: x86_64-apple-darwin17.0 (64-bit)
# Running under: OS X  15.1.1
# 
# Matrix products: default
# LAPACK: /Library/Frameworks/R.framework/Versions/4.0/Resources/lib/libRlapack.dylib
# 
# locale:
#   [1] en_US.UTF-8/en_US.UTF-8/en_US.UTF-8/C/en_US.UTF-8/en_US.UTF-8
# 
# attached base packages:
#   [1] grid      parallel  stats4    stats     graphics  grDevices utils     datasets  methods   base     
# 
# other attached packages:
#   [1] circlize_0.4.13             ComplexHeatmap_2.4.3        SingleR_1.2.4               dplyr_1.0.5                
# [5] Matrix_1.3-2                SingleCellExperiment_1.10.1 SummarizedExperiment_1.18.2 DelayedArray_0.14.1        
# [9] matrixStats_0.58.0          Biobase_2.48.0              GenomicRanges_1.40.0        GenomeInfoDb_1.24.2        
# [13] IRanges_2.22.2              S4Vectors_0.26.1            BiocGenerics_0.34.0        
# 
# loaded via a namespace (and not attached):
#   [1] bitops_1.0-7                  bit64_4.0.5                   RColorBrewer_1.1-2            httr_1.4.2                   
# [5] tools_4.0.2                   utf8_1.2.1                    R6_2.5.0                      irlba_2.3.3                  
# [9] DBI_1.1.1                     colorspace_2.0-0              GetoptLong_1.0.5              tidyselect_1.1.0             
# [13] gridExtra_2.3                 bit_4.0.4                     curl_4.3                      compiler_4.0.2               
# [17] BiocNeighbors_1.6.0           scales_1.1.1                  rappdirs_0.3.3                digest_0.6.27                
# [21] XVector_0.28.0                pkgconfig_2.0.3               htmltools_0.5.1.1             dbplyr_2.1.1                 
# [25] fastmap_1.1.0                 rlang_0.4.10                  GlobalOptions_0.1.2           RSQLite_2.2.7                
# [29] shiny_1.6.0                   DelayedMatrixStats_1.10.1     shape_1.4.6                   generics_0.1.0               
# [33] farver_2.1.0                  BiocParallel_1.22.0           RCurl_1.98-1.3                magrittr_2.0.1               
# [37] BiocSingular_1.4.0            GenomeInfoDbData_1.2.3        Rcpp_1.0.6                    munsell_0.5.0                
# [41] fansi_0.4.2                   viridis_0.6.0                 lifecycle_1.0.0               yaml_2.2.1                   
# [45] zlibbioc_1.34.0               BiocFileCache_1.12.1          AnnotationHub_2.20.2          blob_1.2.1                   
# [49] promises_1.2.0.1              ExperimentHub_1.14.2          crayon_1.4.1                  lattice_0.20-41              
# [53] pillar_1.6.0                  rjson_0.2.20                  glue_1.4.2                    BiocVersion_3.11.1           
# [57] BiocManager_1.30.12           vctrs_0.3.7                   png_0.1-7                     httpuv_1.6.0                 
# [61] gtable_0.3.0                  purrr_0.3.4                   clue_0.3-60                   assertthat_0.2.1             
# [65] cachem_1.0.4                  ggplot2_3.3.3                 rsvd_1.0.5                    mime_0.10                    
# [69] xtable_1.8-4                  later_1.2.0                   viridisLite_0.4.0             tibble_3.1.1                 
# [73] pheatmap_1.0.12               AnnotationDbi_1.50.3          memoise_2.0.0                 cluster_2.1.2                
# [77] ellipsis_0.3.1                interactiveDisplayBase_1.26.3
