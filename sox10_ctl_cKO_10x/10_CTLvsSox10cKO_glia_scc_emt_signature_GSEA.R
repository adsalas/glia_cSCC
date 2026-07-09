
# GSEA Mesenchymal signatures in Sox10 WT and Sox10 cKO glia from SCC scRNAseq

# Load the libraries ----
library(clusterProfiler)
library(SingleCellExperiment)
library(dplyr)
library(enrichplot)


# Define the directories ----
pathScripts = "path/to/scripts/"
pathOutput = "path/to/output/" # where figures are to be saved
pathObjects = "path/to/objects/" # where objects are to be saved
# Set the output directory as working directory 
wd = pathOutput
setwd(wd)

# Load scripts
source(paste0(pathScripts, "gSeaplot2_modified_functions.R"))

# Load the objects ----
scc.sce <- readRDS(paste0(pathObjects, "sce.sox10.scc.scvi.RDS"))
# DGE analysis results
degs_scvi <- read.csv(paste0(pathObjects, "dge_sox10_glia_CTLvscKO_scvi_fdr_05.csv"))
degs_scvi %>% head()


# Format the dataframe containg the DGE results
colnames(degs_scvi)[1] <- "ID"
degs_scvi %>% head()

# Retrieve the gene symbols and add them to the dataframe
genes.df <- rowData(scc.sce) %>% as.data.frame()
genes.df %>% head()
rownames(genes.df) <- genes.df$ID
# Filter the data
genes.df <- genes.df[degs_scvi$ID, ]
genes.df %>% head()
# Confirm the order matches
all(rownames(genes.df) == degs_scvi$ID)
# Transfer the gene symbols
degs_scvi$genes <- genes.df$Symbol


# Import the signatures of interest for the GSEA
# Path where the gene set database(s) of interest was (were) downloaded (from https://www.gsea-msigdb.org/gsea/downloads.jsp)
gSetDir = paste0(pathObjects, "databases/msigdb/msigdb_v2025.1.Mm_GMTs/") # directory containing MSigDB gene sets


# Desired genesets
gSet = c("msigdb")
extn = ".symbols.gmt"
gSet = list.files(gSetDir, pattern = gSet, full.names = TRUE) %>% grep(extn, ., value = TRUE)
names(gSet) = gsub(extn, "", basename(gSet))

# Read genesets
gset = lapply(gSet, read.gmt)
names(gset) = gsub(".v202.*$", "", names(gset))

# Signatures of interest
lapply(gset, function(x) x %>% filter(grepl("MESENCHYMAL", term)) %>% pull(term) %>% unique %>% as.character)

mes_sig = gset$msigdb %>% filter(grepl("HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION", term))


# Performing GSEA of the signatures ----
# Define the signature to check enrichment for
mes_sig

# Define a column for the gene names and for the name of the signature
colnames(mes_sig) <- c("Signature", "Gene")
mes_sig %>% head()

# Define the set of genes to test for
# Arrange the data by decreasing magnitude of logFC
my.degs.df <- degs_scvi[order(degs_scvi$lfc_mean, decreasing = F), ]
# Keep only genes passing a fdr/padj value threshold
my.degs.df <- my.degs.df %>% filter(is_de_fdr_0.05 == "True")
my.degs.df %>% dim()
my.degs.df %>% head()


my.degs.list <- my.degs.df$lfc_mean
names(my.degs.list) <- my.degs.df %>% pull(genes)

my.degs.list <- my.degs.list * -1
# NOTE:
#      Positive mean_lfc present in the degs output represent genes upregulated in the control
#      I ordered the values in ascending order and then multiplied them by -1 to reflect the 
#      lfc_mean that would be representing the cKO instead

# Run the Gene Set Enrichment Analysis ----
set.seed(123)
gsea.ko.up <- GSEA(my.degs.list,
                                     pvalueCutoff = 0.05,
                                     TERM2GENE = mes_sig)

# Plot the results
somePDFPath = paste0(pathOutput, "gsea/GSEA_hallmark_EMT_in_glia_cKO.pdf")
pdf(file=somePDFPath, height = 4.2, width = 5.1)
gseaplot2(gsea.ko.up,
          geneSetID = 1,
          title = paste0("Hallmark EMT cKO vs CTL",
                         " ",
                         "     ",
                         "padj: ",
                         round(gsea.ko.up$p.adjust[1], 4),
                         " ",
                         "NES: ",
                         round(gsea.ko.up$NES[1], 4)
          ),
          subplots = 1:3, # 1:3 shows also the Rank list metric
          pvalue_table = F)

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
#   [1] C.UTF-8/C.UTF-8/C.UTF-8/C/C.UTF-8/C.UTF-8
# 
# attached base packages:
#   [1] parallel  stats4    stats     graphics  grDevices utils     datasets  methods   base     
# 
# other attached packages:
#   [1] enrichplot_1.8.1            dplyr_1.0.5                 clusterProfiler_3.16.1      SingleCellExperiment_1.10.1
# [5] SummarizedExperiment_1.18.2 DelayedArray_0.14.1         matrixStats_0.58.0          Biobase_2.48.0             
# [9] GenomicRanges_1.40.0        GenomeInfoDb_1.24.2         IRanges_2.22.2              S4Vectors_0.26.1           
# [13] BiocGenerics_0.34.0        
# 
# loaded via a namespace (and not attached):
#   [1] bitops_1.0-7           bit64_4.0.5            progress_1.2.2         httr_1.4.2             RColorBrewer_1.1-2    
# [6] tools_4.0.2            utf8_1.2.1             R6_2.5.0               DBI_1.1.1              colorspace_2.0-0      
# [11] prettyunits_1.1.1      tidyselect_1.1.0       gridExtra_2.3          bit_4.0.4              compiler_4.0.2        
# [16] scatterpie_0.1.7       xml2_1.3.2             labeling_0.4.2         triebeard_0.3.0        scales_1.1.1          
# [21] ggridges_0.5.3         yulab.utils_0.0.4      stringr_1.4.0          digest_0.6.27          rmarkdown_2.7         
# [26] DOSE_3.14.0            XVector_0.28.0         pkgconfig_2.0.3        htmltools_0.5.1.1      fastmap_1.1.0         
# [31] rlang_0.4.10           RSQLite_2.2.7          gridGraphics_0.5-1     generics_0.1.0         farver_2.1.0          
# [36] jsonlite_1.7.2         BiocParallel_1.22.0    GOSemSim_2.14.2        RCurl_1.98-1.3         magrittr_2.0.1        
# [41] ggplotify_0.1.0        GO.db_3.11.4           GenomeInfoDbData_1.2.3 Matrix_1.3-2           Rcpp_1.0.6            
# [46] munsell_0.5.0          fansi_0.4.2            viridis_0.6.0          lifecycle_1.0.0        stringi_1.5.3         
# [51] yaml_2.2.1             ggraph_2.0.5           MASS_7.3-53.1          zlibbioc_1.34.0        plyr_1.8.6            
# [56] qvalue_2.20.0          grid_4.0.2             blob_1.2.1             ggrepel_0.9.1          DO.db_2.9             
# [61] crayon_1.4.1           lattice_0.20-41        graphlayouts_0.7.1     cowplot_1.1.1          splines_4.0.2         
# [66] hms_1.0.0              knitr_1.33             pillar_1.6.0           fgsea_1.14.0           igraph_1.2.6          
# [71] reshape2_1.4.4         fastmatch_1.1-3        glue_1.4.2             evaluate_0.14          ggfun_0.0.9           
# [76] downloader_0.4         BiocManager_1.30.12    data.table_1.14.0      urltools_1.7.3         vctrs_0.3.7           
# [81] tweenr_1.0.2           gtable_0.3.0           purrr_0.3.4            polyclip_1.10-0        tidyr_1.1.3           
# [86] assertthat_0.2.1       cachem_1.0.4           ggplot2_3.3.3          xfun_0.22              ggforce_0.3.3         
# [91] europepmc_0.4.1        tidygraph_1.2.0        viridisLite_0.4.0      tibble_3.1.1           rvcheck_0.2.1         
# [96] AnnotationDbi_1.50.3   memoise_2.0.0          ellipsis_0.3.1 

