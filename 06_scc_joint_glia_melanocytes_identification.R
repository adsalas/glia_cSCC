# Over-representation test for Glia and Malanocytes DEGs

# Load the libraries ----
library(clusterProfiler)
library(org.Mm.eg.db)
library(dplyr)

# Define the directories ----
pathOutput = "~/scratch/projects/scc_initiation/results/joint_analysis_WT/annotation/" # where figures are to be saved
pathObjects = "/Volumes/LaCie/scratch/projects/scc_initiation/results/joint_analysis_WT/objects/" # where objects are to be saved


# ORT for glia and melanocytes ----
# Load the saved objects
DEGs.scc.scvi <- read.csv(paste0(pathObjects, "dge_scvi_scc_WT_all_clusters.csv"))

# Rename the column with the gene names
colnames(DEGs.scc.scvi)[1] <- "genes"
DEGs.scc.scvi %>% head()
DEGs.scc.scvi$group1 %>% unique()
table(DEGs.scc.scvi$is_de_fdr_0.05)
# Retrieving the genes that are predicted as DE
DEGs.scc.scvi.sig <- DEGs.scc.scvi %>% filter(is_de_fdr_0.05 == "True")
table(DEGs.scc.scvi.sig$is_de_fdr_0.05)


# Define the Universe
Allgenes <- DEGs.scc.scvi$genes %>% unique()
names(Allgenes) <- Allgenes
Allgenes %>% length()

# Retrieve Upregulated genes in putative glia
glia.cluster <- "12"
de.glia <- DEGs.scc.scvi.sig %>% filter(group1 == glia.cluster & lfc_mean  > 0) %>% pull(genes) # No filtering of genes based on log2FC magnitude
names(de.glia) <- de.glia
de.glia %>% length()
# Retrieve Upregulated genes in putative melanocytes
melan.cluster <- "26"
de.melan <- DEGs.scc.scvi.sig %>% filter(group1 == melan.cluster & lfc_mean  > 0) %>% pull(genes) # No filtering of genes based on log2FC magnitude
names(de.melan) <- de.melan
de.melan %>% length()


# Create a joint dotplot comparing the 2 clusters ----
# Create a list of the Upregulated genes
my.ego.results <- list("Melanocytes" = de.melan,
                       "Glia" = de.glia)

# Run the comparative anlaysis
ck <- compareCluster(geneCluster = my.ego.results, 
                     universe = names(Allgenes), 
                     fun = enrichGO, 
                     OrgDb = org.Mm.eg.db, 
                     ont = "BP",
                     pAdjustMethod = "BH", pvalueCutoff = 0.05, 
                     qvalueCutoff = 0.05, minGSSize = 10, 
                     maxGSSize = 500,
                     keyType = "SYMBOL")

# Export the plot
somePDFPath = paste0(pathOutput,"compareCluster_dotplot_ORT_markers_glia_melanocytes.pdf")
pdf(file=somePDFPath, height = 6, width = 6.8)
dotplot(ck, 
        showCategory= 15, 
        includeAll = FALSE)  + 
  viridis::scale_color_viridis(direction = 1, 
                               option = "viridis", 
                               trans = 'reverse')
dev.off()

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
#   [1] parallel  stats4    stats     graphics  grDevices utils     datasets  methods   base     
# 
# other attached packages:
#   [1] dplyr_1.0.5            org.Mm.eg.db_3.11.4    AnnotationDbi_1.50.3   IRanges_2.22.2        
# [5] S4Vectors_0.26.1       Biobase_2.48.0         BiocGenerics_0.34.0    clusterProfiler_3.16.1
# 
# loaded via a namespace (and not attached):
#   [1] enrichplot_1.8.1    bit64_4.0.5         RColorBrewer_1.1-2  progress_1.2.2     
# [5] httr_1.4.2          tools_4.0.2         utf8_1.2.1          R6_2.5.0           
# [9] DBI_1.1.1           colorspace_2.0-0    tidyselect_1.1.0    gridExtra_2.3      
# [13] prettyunits_1.1.1   bit_4.0.4           compiler_4.0.2      scatterpie_0.1.7   
# [17] xml2_1.3.2          labeling_0.4.2      triebeard_0.3.0     scales_1.1.1       
# [21] ggridges_0.5.3      stringr_1.4.0       digest_0.6.27       yulab.utils_0.0.4  
# [25] DOSE_3.14.0         pkgconfig_2.0.3     fastmap_1.1.0       rlang_0.4.10       
# [29] RSQLite_2.2.7       gridGraphics_0.5-1  farver_2.1.0        generics_0.1.0     
# [33] jsonlite_1.7.2      BiocParallel_1.22.0 GOSemSim_2.14.2     magrittr_2.0.1     
# [37] ggplotify_0.1.0     GO.db_3.11.4        Matrix_1.3-2        Rcpp_1.0.6         
# [41] munsell_0.5.0       fansi_0.4.2         viridis_0.6.0       lifecycle_1.0.0    
# [45] stringi_1.5.3       ggraph_2.0.5        MASS_7.3-53.1       plyr_1.8.6         
# [49] qvalue_2.20.0       grid_4.0.2          blob_1.2.1          ggrepel_0.9.1      
# [53] DO.db_2.9           crayon_1.4.1        lattice_0.20-41     graphlayouts_0.7.1 
# [57] cowplot_1.1.1       splines_4.0.2       hms_1.0.0           pillar_1.6.0       
# [61] fgsea_1.14.0        igraph_1.2.6        reshape2_1.4.4      fastmatch_1.1-3    
# [65] glue_1.4.2          ggfun_0.0.9         downloader_0.4      BiocManager_1.30.12
# [69] data.table_1.14.0   vctrs_0.3.7         tweenr_1.0.2        urltools_1.7.3     
# [73] gtable_0.3.0        purrr_0.3.4         polyclip_1.10-0     tidyr_1.1.3        
# [77] assertthat_0.2.1    cachem_1.0.4        ggplot2_3.3.3       ggforce_0.3.3      
# [81] europepmc_0.4.1     tidygraph_1.2.0     viridisLite_0.4.0   tibble_3.1.1       
# [85] rvcheck_0.2.1       memoise_2.0.0       ellipsis_0.3.1     


