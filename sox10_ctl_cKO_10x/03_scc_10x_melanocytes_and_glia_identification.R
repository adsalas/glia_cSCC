
# Identification of glia and melanocyte clusters using reported markers

# Load the libraries ----
library(scater)
library(dplyr)
library(Matrix)

# Define the directories ----
pathScripts = "path/to/scripts/"
pathObjects =  "path/to/objects/" # where objects are to be saved

# Load scripts
source(paste0(pathScripts, "scPalette_function_CellChat.R"))

# Load the objects ----
scc.sce <- readRDS(paste0(pathObjects, "sce.sox10.scc.scvi.RDS"))

# Assign the scvi normalized expression values in the logcounts slot of the sce object
logcounts(scc.sce) <- Matrix(assay(scc.sce, "scvi_normalized"), sparse = T)
logcounts(scc.sce)[1:10, 1:5]

# Define the colors for the distinct cell types
my.col.cc <- scPalette(32)

# Check the cell clustering results in the tSNE space
ggcells(scc.sce, aes(x = tsne.scvi.1, y = tsne.scvi.2, fill = leiden.scVI08)) +
  geom_point(alpha = 0.8, pch = 21) +
  scale_fill_manual(values = my.col.cc) +
  theme_bw()

ggcells(scc.sce, aes(x = tsne.scvi.1, y = tsne.scvi.2, fill = leiden.scVI08)) +
  geom_point(alpha = 0.8, pch = 21) +
  facet_wrap(~leiden.scVI08) +
  scale_fill_manual(values = my.col.cc) +
  theme_bw()

# Inspect the expression levels of some markers of interest
#### Sox10
ggcells(scc.sce, aes(x = tsne.scvi.1, y = tsne.scvi.2, fill = Sox10)) +
  scale_fill_viridis_c(option = "inferno") +
  geom_point(alpha = 0.5, pch = 21) +
  theme_bw()

#### Plp1 (glia)
ggcells(scc.sce, aes(x = tsne.scvi.1, y = tsne.scvi.2, fill = Plp1)) +
  scale_fill_viridis_c(option = "inferno") +
  geom_point(alpha = 0.5, pch = 21) +
  theme_bw()

#### Mitf (melanocytes)
ggcells(scc.sce, aes(x = tsne.scvi.1, y = tsne.scvi.2, fill = Mitf)) +
  scale_fill_viridis_c(option = "inferno") +
  geom_point(alpha = 0.5, pch = 21) +
  theme_bw()

#### Pmel (melanocytes)
ggcells(scc.sce, aes(x = tsne.scvi.1, y = tsne.scvi.2, fill = Pmel)) +
  scale_fill_viridis_c(option = "inferno") +
  geom_point(alpha = 0.5, pch = 21) +
  theme_bw()

# Re-assigning the cluster that belongs to melanocytes (mixed with another small cluster by leiden algorithm)
# Check for the coordinates of the cells to re-assign 
ggcells(scc.sce, aes(x = tsne.scvi.1, y = tsne.scvi.2, fill = leiden.scVI08)) +
  geom_point(alpha = 0.4, pch = 21) +
  scale_fill_manual(values = my.col.cc) +
  theme_bw() +
  coord_cartesian(xlim = c(-51,-35), ylim = c(52,72))

# Extract the cells names for the new cluster
tSNE.coord <- reducedDim(scc.sce, "tsne.scvi")
tSNE.coord[1:10, ]

# Define the cell names based on the location in the 2 dimensional representation
cl.25.mel <- tSNE.coord[tSNE.coord$V1 > -51 & tSNE.coord$V1 < -35 & tSNE.coord$V2 > 52 & tSNE.coord$V2 < 72, ] %>% rownames()
# Check the retrieved coordinates
plot(tSNE.coord[cl.25.mel, ])
# Create and assign the new cluster partition to the object
colData(scc.sce)$clusters <- as.vector(colData(scc.sce)$leiden.scVI08)
colData(scc.sce)[colnames(scc.sce) %in% cl.25.mel, ]$clusters <- 25
colData(scc.sce)$clusters <- factor(colData(scc.sce)$clusters, levels = 0:25)
colData(scc.sce)
# Check the new clusters partition in the tSNE space
ggcells(scc.sce, aes(x = tsne.scvi.1, y = tsne.scvi.2, fill = clusters)) +
  geom_point(alpha = 0.4, pch = 21) +
  # facet_wrap(~clusters) +
  scale_fill_manual(values = my.col.cc) +
  theme_bw()

# Save the updated object 
saveRDS(scc.sce, paste0(pathObjects, "sce.sox10.scc.scvi.RDS"))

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
#   [1] C.UTF-8/C.UTF-8/C.UTF-8/C/C.UTF-8/C.UTF-8
# 
# attached base packages:
#   [1] parallel  stats4    stats     graphics  grDevices utils     datasets  methods   base     
# 
# other attached packages:
#   [1] Matrix_1.3-2                dplyr_1.0.5                 scater_1.16.2               ggplot2_3.3.3              
# [5] SingleCellExperiment_1.10.1 SummarizedExperiment_1.18.2 DelayedArray_0.14.1         matrixStats_0.58.0         
# [9] Biobase_2.48.0              GenomicRanges_1.40.0        GenomeInfoDb_1.24.2         IRanges_2.22.2             
# [13] S4Vectors_0.26.1            BiocGenerics_0.34.0        
# 
# loaded via a namespace (and not attached):
#   [1] beeswarm_0.3.1            tidyselect_1.1.0          purrr_0.3.4               BiocSingular_1.4.0       
# [5] lattice_0.20-41           colorspace_2.0-0          vctrs_0.3.7               generics_0.1.0           
# [9] viridisLite_0.4.0         utf8_1.2.1                rlang_0.4.10              pillar_1.6.0             
# [13] glue_1.4.2                withr_2.4.2               DBI_1.1.1                 BiocParallel_1.22.0      
# [17] GenomeInfoDbData_1.2.3    lifecycle_1.0.0           zlibbioc_1.34.0           munsell_0.5.0            
# [21] gtable_0.3.0              rsvd_1.0.5                labeling_0.4.2            vipor_0.4.5              
# [25] irlba_2.3.3               fansi_0.4.2               BiocNeighbors_1.6.0       Rcpp_1.0.6               
# [29] scales_1.1.1              XVector_0.28.0            farver_2.1.0              gridExtra_2.3            
# [33] digest_0.6.27             grid_4.0.2                tools_4.0.2               bitops_1.0-7             
# [37] magrittr_2.0.1            RCurl_1.98-1.3            tibble_3.1.1              crayon_1.4.1             
# [41] pkgconfig_2.0.3           ellipsis_0.3.1            DelayedMatrixStats_1.10.1 ggbeeswarm_0.6.0         
# [45] assertthat_0.2.1          viridis_0.6.0             R6_2.5.0                  compiler_4.0.2  

