# Cell annotations prediction for the clusters in the scvi tools output object


# Load the libraries ----
library(SingleCellExperiment)
library(scater) 
library(Matrix)
library(dplyr)
library(BiocParallel)
library(scran) 
library(SingleR)
library(celldex) # For loading reference datasets in the latest SingleR version
library(biomaRt)
library(org.Hs.eg.db)
library(org.Mm.eg.db)

# Define the directories ----
pathObjects = "~/data/projects/scc_initiation/objects/" # where objects are to be saved

# Import the objects ----
scc.sce <- readRDS(paste0(pathObjects, "mSCC_wt_joint_scvi.RDS")) 
obs.anndata <- read.csv(paste0(pathObjects, "obs_scvi_scc_WT.csv"))
# Format the dataframe
rownames(obs.anndata) <- obs.anndata$X
obs.anndata <- obs.anndata[ , -1]
# Add the information to the sce object
all(colnames(scc.sce) == rownames(obs.anndata))
scc.sce$new_clusters <- paste0("cl",obs.anndata$new_clusters)
colData(scc.sce)

# Assign the scvi normalized expression values to the logcounts slot of the sce object
scc.sce@assays@data$scvi_normalized[1:5, 1:5]
logcounts(scc.sce) <- Matrix::Matrix(scc.sce@assays@data$scvi_normalized)
scc.sce@assays@data$scvi_normalized <- NULL
logcounts(scc.sce)[1:5, 1:5]

gc()


# Performing cell annotation refinement with singleR and multiple references ----

# Annotation with the human prenatal skin dataset (available at https://storage.googleapis.com/haniffalab/fetal-skin/Fskin_obj_2_4_1_webatlas.h5ad)
# Import the object
pre.skin.sce <- readRDS(paste0(pathObjects,"prenatal_hSkin_sce.rds"))

# Convert the gene IDs from human to mouse
human <- useMart("ensembl", dataset = "hsapiens_gene_ensembl", host = "dec2021.archive.ensembl.org")
mouse <- useMart("ensembl", dataset = "mmusculus_gene_ensembl", host = "dec2021.archive.ensembl.org")
# Define the genes to perform the query for
my.genes <- rownames(pre.skin.sce)
my.genes %>% length()

# Retrieve the data frame with the converted gene names
pre.skin.to.mouse.genes <- getLDS(attributes = c('ensembl_gene_id',
                                                 'external_gene_name'), 
                                  filters = 'external_gene_name', 
                                  values = my.genes,
                                  mart = human,
                                  attributesL = c('ensembl_gene_id',
                                                  'external_gene_name'), 
                                  martL = mouse, 
                                  uniqueRows=T)

# Check the dataframe for unique gene names
pre.skin.to.mouse.genes %>% dim()
pre.skin.to.mouse.genes$Gene.stable.ID %>% unique() %>% length()
pre.skin.to.mouse.genes$Gene.name.1 %>% unique() %>% length()
pre.skin.to.mouse.genes$Gene.name %>% unique() %>% length()
# Remove duplicated genes
pre.skin.to.mouse.genes$Gene.name[duplicated(pre.skin.to.mouse.genes$Gene.name)]
pre.skin.to.mouse.genes.FTD <- pre.skin.to.mouse.genes[!duplicated(pre.skin.to.mouse.genes$Gene.name), ]
pre.skin.to.mouse.genes.FTD <- pre.skin.to.mouse.genes.FTD[!duplicated(pre.skin.to.mouse.genes.FTD$Gene.name.1), ]
pre.skin.to.mouse.genes.FTD$Gene.stable.ID %>% unique() %>% length()
pre.skin.to.mouse.genes.FTD$Gene.name.1 %>% unique() %>% length()
pre.skin.to.mouse.genes.FTD$Gene.name %>% unique() %>% length()
pre.skin.to.mouse.genes.FTD %>% dim()
# Remove any genes that have no Symbol in the mouse
(pre.skin.to.mouse.genes.FTD$Gene.name.1 == "") %>% table()
pre.skin.to.mouse.genes.FTD <- pre.skin.to.mouse.genes.FTD[!pre.skin.to.mouse.genes.FTD$Gene.name.1 == "", ]
# Filter the sce object
pre.skin.sce <- pre.skin.sce[pre.skin.to.mouse.genes.FTD$Gene.name, ]
pre.skin.sce
# Transfer the mouse orthologous gene names to the object
all(rownames(pre.skin.sce) == pre.skin.to.mouse.genes.FTD$Gene.name)
rownames(pre.skin.sce) <- pre.skin.to.mouse.genes.FTD$Gene.name.1

all(rownames(pre.skin.sce@assays@data@listData$logcounts) == pre.skin.to.mouse.genes.FTD$Gene.name)
rownames(pre.skin.sce@assays@data@listData$logcounts) <- pre.skin.to.mouse.genes.FTD$Gene.name.1

# Retrieve the reference datasets and format them
### Mouse immune dataset
mouse.immune.ref <- celldex::ImmGenData()

# Filter out some populations not expected in the dataset
unique(mouse.immune.ref$label.main)
# [1] "Macrophages"       "Monocytes"         "B cells"           "DC"               
# [5] "Stromal cells"     "Eosinophils"       "Fibroblasts"       "Neutrophils"      
# [9] "Endothelial cells" "T cells"           "ILC"               "NK cells"         
# [13] "Basophils"         "Epithelial cells"  "Mast cells"        "Stem cells"       
# [17] "Tgd"               "NKT"               "B cells, pro"      "Microglia"        

# Remove cell types that are not of interest
coldata.mouse.immune.ref <- colData(mouse.immune.ref)
mouse.immune.ref_FTD <- mouse.immune.ref[, !coldata.mouse.immune.ref$label.main %in% c("Microglia" )]
mouse.immune.ref_FTD
mouse.immune.ref_FTD$label.main %>% unique()
mouse.immune.ref_FTD %>% rownames() %>% head()


# Set parameter for paralellization
bpp <- MulticoreParam(8,
                      progressbar = T, 
                      RNGseed=1234
                      )
BiocParallel::bpworkers()

# Perform the annotation prediction
pred.scc <- SingleR(test = scc.sce,
                    clusters = scc.sce$new_clusters, 
                    ref = list(preSkin = pre.skin.sce, 
                               MmImmGen = mouse.immune.ref_FTD), 
                    assay.type.test=1, 
                    de.method = "wilcox",
                    genes="de", 
                    de.n = 200,
                    aggr.ref = TRUE, 
                    labels = list(pre.skin.sce$annotation_broad, 
                                  mouse.immune.ref_FTD$label.main),
                    BPPARAM = bpp
)

gc()

# Check the predicted annotations
unique(pred.scc$pruned.labels)
# Save the output
saveRDS(pred.scc, paste0(pathObjects,"pred_scc_WT_multiRef.RDS"))

# Export the updated sce object
saveRDS(scc.sce, paste0(pathObjects, "mSCC_wt_joint_scvi.RDS"))

# # Retrieve the session info
# sessionInfo()
# 
# R version 4.2.3 (2023-03-15)
# Platform: x86_64-conda-linux-gnu (64-bit)
# Running under: Ubuntu 20.04.6 LTS
# 
# Matrix products: default
# BLAS/LAPACK: /data/adrsal/conda/envs/Seurat_4.2/lib/libopenblasp-r0.3.28.so
# 
# locale:
#   [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8
# [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8
# [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C
# [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C
# 
# attached base packages:
#   [1] stats4    stats     graphics  grDevices utils     datasets  methods
# [8] base
# 
# other attached packages:
#   [1] celldex_1.8.0               org.Mm.eg.db_3.16.0
# [3] org.Hs.eg.db_3.16.0         AnnotationDbi_1.60.2
# [5] biomaRt_2.54.1              SingleR_2.0.0
# [7] scran_1.26.2                BiocParallel_1.32.5
# [9] dplyr_1.1.4                 Matrix_1.6-5
# [11] scater_1.26.1               ggplot2_3.5.1
# [13] scuttle_1.8.4               SingleCellExperiment_1.20.0
# [15] SummarizedExperiment_1.28.0 Biobase_2.58.0
# [17] GenomicRanges_1.50.0        GenomeInfoDb_1.34.9
# [19] IRanges_2.32.0              S4Vectors_0.36.0
# [21] BiocGenerics_0.44.0         MatrixGenerics_1.10.0
# [23] matrixStats_1.1.0
# 
# loaded via a namespace (and not attached):
#   [1] ggbeeswarm_0.7.2              colorspace_2.1-0
# [3] bluster_1.8.0                 XVector_0.38.0
# [5] BiocNeighbors_1.16.0          ggrepel_0.9.5
# [7] bit64_4.6.0-1                 interactiveDisplayBase_1.36.0
# [9] fansi_1.0.6                   xml2_1.3.6
# [11] codetools_0.2-20              sparseMatrixStats_1.10.0
# [13] cachem_1.1.0                  cluster_2.1.6
# [15] dbplyr_2.3.4                  png_0.1-8
# [17] shiny_1.8.1.1                 BiocManager_1.30.25
# [19] compiler_4.2.3                httr_1.4.7
# [21] dqrng_0.3.2                   fastmap_1.2.0
# [23] limma_3.54.0                  cli_3.6.3
# [25] later_1.3.2                   BiocSingular_1.14.0
# [27] htmltools_0.5.8.1             prettyunits_1.2.0
# [29] tools_4.2.3                   rsvd_1.0.5
# [31] igraph_2.0.3                  gtable_0.3.5
# [33] glue_1.7.0                    GenomeInfoDbData_1.2.9
# [35] rappdirs_0.3.3                Rcpp_1.0.12
# [37] vctrs_0.6.5                   Biostrings_2.66.0
# [39] ExperimentHub_2.6.0           DelayedMatrixStats_1.20.0
# [41] stringr_1.5.1                 beachmat_2.14.0
# [43] mime_0.12                     lifecycle_1.0.4
# [45] irlba_2.3.5.1                 statmod_1.5.0
# [47] XML_3.99-0.18                 AnnotationHub_3.6.0
# [49] edgeR_3.40.0                  zlibbioc_1.44.0
# [51] scales_1.3.0                  hms_1.1.3
# [53] promises_1.3.0                parallel_4.2.3
# [55] yaml_2.3.8                    curl_5.1.0
# [57] memoise_2.0.1                 gridExtra_2.3
# [59] stringi_1.8.4                 RSQLite_2.4.1
# [61] BiocVersion_3.16.0            ScaledMatrix_1.6.0
# [63] filelock_1.0.3                rlang_1.1.4
# [65] pkgconfig_2.0.3               bitops_1.0-7
# [67] lattice_0.22-6                purrr_1.0.2
# [69] bit_4.6.0                     tidyselect_1.2.1
# [71] magrittr_2.0.3                R6_2.5.1
# [73] generics_0.1.3                metapod_1.6.0
# [75] DelayedArray_0.24.0           DBI_1.2.3
# [77] pillar_1.9.0                  withr_3.0.0
# [79] KEGGREST_1.38.0               RCurl_1.98-1.14
# [81] tibble_3.2.1                  crayon_1.5.3
# [83] utf8_1.2.4                    BiocFileCache_2.6.1
# [85] viridis_0.6.5                 progress_1.2.3
# [87] locfit_1.5-9.9                grid_4.2.3
# [89] blob_1.2.4                    digest_0.6.36
# [91] xtable_1.8-4                  httpuv_1.6.15
# [93] munsell_0.5.1                 beeswarm_0.4.0
# [95] viridisLite_0.4.2             vipor_0.4.7


