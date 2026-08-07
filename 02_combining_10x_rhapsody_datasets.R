
# Combining the 10x and rhapsody datasets

# Load the libraries ----
library(SingleCellExperiment)
library(dplyr)
library(Matrix)

# Define the directories ----
pathObjects = "path/to/objects/" # where objects are to be saved


# Load the objects ----
# Load the pre-processed 10x sce
sce.SCC.10x <- readRDS(paste0(pathObjects, "sce_10x_scc_ctl.RDS"))
# Load the pre-processed rhapsody sce
sce.SCC.rhap <- readRDS(paste0(pathObjects, "sce_rhap_scc_ctl.RDS"))

# Perform the data merging ----
# Retrieve the merged colData ----
# Obtain the colData
# 10x dataset
col.data.10x <- colData(sce.SCC.10x)
col.data.10x
col.data.10x %>% dim()
# Rhapsody dataset
col.data.rhap <- colData(sce.SCC.rhap)
col.data.rhap
col.data.rhap %>% dim()
# Merge the colData
col.data.full <- rbind(col.data.10x, col.data.rhap)
col.data.full %>% dim()
col.data.full
# Add a column to store the information about the technology used
col.data.full$Tech <- "10X"
col.data.full[grep("rhapsody", col.data.full$Sample) , ]$Tech <- "rhapsody"
col.data.full

# Retrieve the merged count matrix ----
# 10x dataset
# Obtain the count matrix
counts.10x <- sce.SCC.10x %>% counts()
# Make row names unique (if duplicated gene names exist it will affect the merge between matrices)
rownames(counts.10x) <- make.unique(rownames(counts.10x))
# Transform into a matrix
counts.10x <- counts.10x %>% as(., "sparseMatrix")
counts.10x[1:10, 1:5]
# Rhapsody dataset
# Obtain the count matrix
counts.rhap <- sce.SCC.rhap %>% counts()
# Make row names unique (if duplicated gene names exist it will affect the merge between matrices)
rownames(counts.rhap) <- make.unique(rownames(counts.rhap))
# Transform into a matrix
counts.rhap <- counts.rhap %>% as(., "sparseMatrix")
counts.rhap[1:10, 1:5]

rm(sce.SCC.10x, sce.SCC.rhap)
gc()

# Construct new dataset specific sparse matrices with all genes and then join them (more memory efficient)
# Retrieve all genes to be included
allGenes <- unique(c(rownames(counts.rhap), rownames(counts.10x)))
allGenes <- sort(allGenes) # Sort alphabetically
# For each matrix
# 10x data
gene.map <- match(rownames(counts.10x), allGenes)
# Extract non-zero entries
S <- summary(counts.10x)
# Remap row indices
S$i <- gene.map[S$i]
# Rebuilt the sparce matrix
counts.10x <- sparseMatrix(
  i = S$i,
  j = S$j,
  x = S$x,
  dims = c(length(allGenes), ncol(counts.10x)),
  dimnames = list(allGenes, colnames(counts.10x))
)

# Rhapsody data
gene.map <- match(rownames(counts.rhap), allGenes)
# Extract non-zero entries
S <- summary(counts.rhap)
# Remap row indices
S$i <- gene.map[S$i]
# Rebuilt the sparce matrix
counts.rhap <- sparseMatrix(
  i = S$i,
  j = S$j,
  x = S$x,
  dims = c(length(allGenes), ncol(counts.rhap)),
  dimnames = list(allGenes, colnames(counts.rhap))
)


# Combine the matrices
counts.full <- do.call(cbind, list(counts.10x, counts.rhap))
counts.full[1:5, 1:5]

rm(counts.10x, counts.rhap)
gc()

# Check that all cells match between the counts matrix and the colData
all(colnames(counts.full) == rownames(col.data.full))

# Create the merged singlecellexperiment object
scc.full <- SingleCellExperiment(list(counts=counts.full),
                            colData=col.data.full)
scc.full

# Save the pre-processed base SingleCellExperiment object
saveRDS(scc.full, paste0(pathObjects, "sce_SCC_full.RDS"))

# Session info
# sessionInfo()


