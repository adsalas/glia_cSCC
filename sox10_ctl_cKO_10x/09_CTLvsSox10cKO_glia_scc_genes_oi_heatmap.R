# Heatmap for DE genes in Sox10 CTRL vs Sox10 cKO Glia from SCC scRNAseq which are associated with Glia, Mesenchymal and de-differentiation signatures 

# Load the libraries ----
library(ComplexHeatmap)
library(circlize)
library(dplyr)
library(SingleCellExperiment)

# Define the directories ----
pathOutput = "path/to/output/" # where figures are to be saved
pathObjects = "path/to/objects/" # where objects are to be saved

# Set the output directory as working directory 
wd = pathOutput
setwd(wd)

# Import the objects ----
scc.sce <- readRDS(paste0(pathObjects, "sce.sox10.scc.scvi.RDS"))
# DGE analysis results
degs_scvi <- read.csv(paste0(pathObjects, "dge_sox10_glia_CTLvscKO_scvi_fdr_05.csv")) 


# Subset the sce object
# Define the cells of interest
scc.sce$cell.ann.main %>% unique()
cells.oi <- colData(scc.sce)[scc.sce$cell.ann.main == "Glia", ] %>% rownames()
# Subset the object
glia.sce <- scc.sce[ , cells.oi]


# Heatmap for the expression of genes of interest with log2FC ----
# Format the dataframe containing the DEG results
degs_scvi %>% head()
colnames(degs_scvi)[1] <- "ID"
degs_scvi %>% head()

# Retrieve the gene symbols and add them to the dataframe
genes.df <- rowData(glia.sce) %>% as.data.frame()
genes.df %>% head()
rownames(genes.df) <- genes.df$ID
# Filter the data
genes.df <- genes.df[degs_scvi$ID, ]
genes.df %>% head()
# Confirm the order matches
all(rownames(genes.df) == degs_scvi$ID)
# Transfer the gene symbols
degs_scvi$genes <- genes.df$Symbol

# Define the gene set of interest
genes.oi <- c("Prrx2",
              "Twist1",
              "Pdgfra",
              "Thy1", 
              "Prrx1", 
              "Ets1", 
              "Sox9", 
              "Sox10", 
              "Sox2", 
              "Ngfr", 
              "Mbp",
              "Plp1", 
              "Mpz" 
)

# Define the data
data <- logcounts(glia.sce)
dim(data)
data[1:5 , 1:10]

# Filter the data using the genes of interest
# Check if all the genes can be found in the dataset
table(genes.oi %in% rownames(data))
data.zsc <- data[genes.oi, ]
dim(data.zsc)

# Compute z-score normalization
data.zsc <- as.matrix(data.zsc)
data.zsc <- t(as.data.frame((scale(t(data.zsc)))))
# Check for NA entries and remove them
table(is.na(data.zsc))
table(is.na(rowSums(data.zsc)))
data.zsc <- data.zsc[!is.na(rowSums(data.zsc)), ]
dim(data.zsc)

# Define the annotations
metadata <- colData(glia.sce)
condition <- metadata$condition
names(condition) <- rownames(metadata)
# Set levels of the annotations
condition <- factor(condition, levels = c("CTRL", "Glia cKO"))

# Define annotation colors
my.col <- c("steelblue1","sienna2")

# Annotations
# Column annotations
column_ha <- HeatmapAnnotation(
  condition = condition, 
  col = list(condition = c("CTRL" = my.col[1],
                           "Glia cKO" = my.col[2])
  ))


# Row annotation barplot with log2FC
data.log2fc <- degs_scvi[degs_scvi$genes %in% rownames(data.zsc), ]
# Arrange the data in decreasing mean logFC values
data.log2fc <- data.log2fc[order(data.log2fc$lfc_mean, decreasing = T), ]
# Keep only the genes that pass the fdr/padj threshold
data.log2fc <- data.log2fc %>% filter(is_de_fdr_0.05 == "True")

# Define the annotation
row_ha = rowAnnotation(mean_log2FC = anno_barplot(data.log2fc$lfc_mean, 
                                             gp = gpar(fill = ifelse(data.log2fc$lfc_mean < 0, "blue", "red")), width = unit(2.5, "cm"))
                       )


# Set the order of the genes in the expression matrix
data.zsc <- data.zsc[data.log2fc$genes, ]

# Create a new variable to split the columns
split.column.order <- condition

# Define the color space for the heatmap
cor_start = -4
cor_end = 4
n_break = 30
col_fun = circlize::colorRamp2(seq(cor_start,
                                   cor_end,
                                   length.out = n_break),
                               viridis::magma(n_break))

# Make the heatmap representation
set.seed(1234)
heatm.genes.oi.logfc <- Heatmap(data.zsc, 
                                               show_column_names = F, 
                                               column_title = NULL, 
                                               name = "zscore", 
                                               cluster_rows = F,
                                               show_row_dend = F,
                                               row_names_gp = gpar(fontsize = 9),
                                               row_title_gp = gpar(fontsize = 8.5),
                                               cluster_columns = F, 
                                               column_split = split.column.order, 
                                               border = T, 
                                               top_annotation = column_ha,
                                               right_annotation = row_ha,
                                               use_raster = T # This allows the plot not to be exported as a full vector graphics object
) 

heatm.genes.oi.logfc

# Export the plot
somePDFPath = paste0(pathOutput, "signatures/glia_ctl_vs_cKO_genes_oi_heatmap.pdf")
pdf(file=somePDFPath, height = 2.5, width = 5.5)
heatm.genes.oi.logfc
dev.off()


# # Retrieve the session information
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
#   [1] en_US.UTF-8/en_US.UTF-8/en_US.UTF-8/C/en_US.UTF-8/en_US.UTF-8
# 
# attached base packages:
#   [1] parallel  stats4    grid      stats     graphics  grDevices utils     datasets  methods   base     
# 
# other attached packages:
#   [1] SingleCellExperiment_1.10.1 SummarizedExperiment_1.18.2 DelayedArray_0.14.1         matrixStats_0.58.0         
# [5] Biobase_2.48.0              GenomicRanges_1.40.0        GenomeInfoDb_1.24.2         IRanges_2.22.2             
# [9] S4Vectors_0.26.1            BiocGenerics_0.34.0         dplyr_1.0.5                 circlize_0.4.13            
# [13] ComplexHeatmap_2.4.3       
# 
# loaded via a namespace (and not attached):
#   [1] XVector_0.28.0         pillar_1.6.0           compiler_4.0.2         RColorBrewer_1.1-2     viridis_0.6.0         
# [6] zlibbioc_1.34.0        bitops_1.0-7           tools_4.0.2            viridisLite_0.4.0      gtable_0.3.0          
# [11] lattice_0.20-41        lifecycle_1.0.0        tibble_3.1.1           clue_0.3-60            pkgconfig_2.0.3       
# [16] png_0.1-7              rlang_0.4.10           Matrix_1.3-2           DBI_1.1.1              gridExtra_2.3         
# [21] GenomeInfoDbData_1.2.3 cluster_2.1.2          generics_0.1.0         GlobalOptions_0.1.2    vctrs_0.3.7           
# [26] tidyselect_1.1.0       glue_1.4.2             R6_2.5.0               GetoptLong_1.0.5       fansi_0.4.2           
# [31] ggplot2_3.3.3          purrr_0.3.4            magrittr_2.0.1         scales_1.1.1           ellipsis_0.3.1        
# [36] assertthat_0.2.1       shape_1.4.6            colorspace_2.0-0       utf8_1.2.1             munsell_0.5.0         
# [41] RCurl_1.98-1.3         crayon_1.4.1           rjson_0.2.20              
