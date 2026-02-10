# Signaling types barplot 

# Load the libraries ----
library(CellChat)
library(dplyr)

# Define the directories ----
pathOutput = '/scratch/projects/scc_initiation/joint_analysis_WT/results/cellchat/' # where figures are to be saved
pathObjects = "/scratch/projects/scc_initiation/joint_analysis_WT/objects/" # where objects are to be saved

# Import the objects ----
cellchat <- readRDS(paste0(pathObjects, "cellchat_scc_wt_final_ann.RDS"))

# Analysis of the main ligand-receptor pairs for the Glia towards the main target populations ----
# Compute the communication scores
# Define the sender population
cellchat@idents %>% levels()
glia.cl <- "TAGs"
# Compute the scores
data.glia.to.All <- netVisual_bubble(cellchat, 
                                     sources.use = glia.cl,
                                     return.data = T, 
                                     angle.x = 45, 
                                     remove.isolate = T)

df.glia.All <- data.glia.to.All$communication[order(data.glia.to.All$communication$prob, decreasing = T), ]
dim(df.glia.All)
df.glia.All$rank <- 1:dim(df.glia.All)[1]
df.glia.All

# # Export the output 
# saveRDS(paste0(pathObjects, "data_glia_to_all.RDS"))

# # Import the data (if needed)
# df.glia.All <- readRDS(paste0(pathObjects, "data_glia_to_all.RDS"))

# Assign the data
data <- df.glia.All
# Format the dataframe
data.plot <- as.data.frame(table(data$annotation))
colnames(data.plot) <- c("Signaling", "Number_of_interactions")
data.plot
# Compute the position of labels
data.plot <- data.plot %>% 
  arrange(desc(Signaling)) %>%
  mutate(prop = Number_of_interactions / sum(data.plot$Number_of_interactions) *100) %>%
  mutate(ypos = cumsum(prop)- 0.4*prop )

# Define a column to store the group variable which will be used for x axis naming
data.plot$group <- "Type of Signaling"

# Make and export the barplot
somePDFPath = paste0(pathOutput, "SignalingType_Proportions_barplot_TAGs_out.pdf")
pdf(file=somePDFPath, height = 3.5, width = 3.3)
ggplot(data.plot, aes(x = group, y = prop, fill = Signaling)) + 
  geom_bar(stat = "identity") + 
  geom_text(aes(label = paste0(round(prop, 2), "\n", "(", Number_of_interactions, ")")),
            position = position_stack(vjust = 0.5), color = "black", size=3.5) +
  scale_fill_manual(values = c("sienna2","palegreen2", "steelblue3")) +
  scale_y_continuous(labels = c("0%", "25%", "50%", "75%", "100%")) +
  theme_bw() +
  xlab(element_blank()) + 
  ylab("") 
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
#   [1] stats     graphics  grDevices utils     datasets  methods   base
# 
# other attached packages:
#   [1] CellChat_1.5.0      Biobase_2.54.0      BiocGenerics_0.40.0 ggplot2_3.3.6       igraph_1.3.5
# [6] dplyr_1.0.10
# 
# loaded via a namespace (and not attached):
#   [1] matrixStats_0.62.0    doParallel_1.0.17     RColorBrewer_1.1-3    tools_4.1.2           backports_1.4.1
# [6] utf8_1.2.2            R6_2.5.1              irlba_2.3.5           DBI_1.1.3             colorspace_2.0-3
# [11] GetoptLong_1.0.5      withr_2.5.0           tidyselect_1.1.2      compiler_4.1.2        cli_3.4.1
# [16] network_1.17.2        pkgmaker_0.32.2       labeling_0.4.2        scales_1.2.1          NMF_0.24.0
# [21] pbapply_1.5-0         systemfonts_1.0.4     stringr_1.4.1         digest_0.6.29         svglite_2.1.0
# [26] pkgconfig_2.0.3       parallelly_1.32.1     rlang_1.1.2           GlobalOptions_0.1.2   rstudioapi_0.14
# [31] FNN_1.1.3.1           farver_2.1.1          shape_1.4.6           generics_0.1.3        jsonlite_1.8.0
# [36] statnet.common_4.7.0  car_3.1-0             magrittr_2.0.3        patchwork_1.1.2       Matrix_1.5-1
# [41] Rcpp_1.0.9            munsell_0.5.0         S4Vectors_0.32.4      fansi_1.0.3           abind_1.4-5
# [46] reticulate_1.26       lifecycle_1.0.4       stringi_1.7.6         ggalluvial_0.12.3     carData_3.0-5
# [51] plyr_1.8.7            grid_4.1.2            parallel_4.1.2        listenv_0.8.0         ggrepel_0.9.1
# [56] crayon_1.5.1          lattice_0.20-45       cowplot_1.1.1         circlize_0.4.16       sna_2.7
# [61] ComplexHeatmap_2.13.2 pillar_1.8.1          ggpubr_0.4.0          rjson_0.2.21          ggsignif_0.6.3
# [66] rngtools_1.5.2        future.apply_1.9.1    reshape2_1.4.4        codetools_0.2-18      stats4_4.1.2
# [71] glue_1.6.2            png_0.1-7             vctrs_0.4.1           foreach_1.5.2         gtable_0.3.1
# [76] purrr_0.3.4           tidyr_1.2.1           clue_0.3-61           future_1.28.0         assertthat_0.2.1
# [81] gridBase_0.4-7        xtable_1.8-4          broom_1.0.1           RSpectra_0.16-1       coda_0.19-4
# [86] rstatix_0.7.0         tibble_3.1.8          iterators_1.0.14      registry_0.5-1        IRanges_2.28.0
# [91] cluster_2.1.4         globals_0.16.1        ellipsis_0.3.2


