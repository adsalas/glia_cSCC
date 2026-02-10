
# Combining the 10x and rhapsody datasets

# Load the libraries ----
library(SingleCellExperiment)
library(dplyr)

# Define the directories ----
pathObjects = "path/to/objects/" # where objects are to be saved


# Load the objects ----
# Load the pre-processed 10x sce
sce.SCC.10x <- readRDS(paste0(pathObjects, "sce_10x_scc_ctl.RDS"))
# Load the pre-processed rhapsody sce
sce.SCC.rhap <- readRDS(paste0(pathObjects, "sce_rhap_scc_ctl.RDS"))

# Retrieve the set of shared genes
shared.genes <- intersect(rownames(sce.SCC.10x), rownames(sce.SCC.rhap))
shared.genes %>% length()
duplicated(shared.genes) %>% table()
# # Save the set of genes as an object
# saveRDS(shared.genes, paste0(pathObjects, "shared.genes.RDS"))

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
counts.10x <- counts(sce.SCC.10x)
# Make row names unique (if duplicated gene names exist it will affect the merge between matrices)
rownames(counts.10x) <- make.unique(rownames(counts.10x))
# Transform into a matrix
counts.10x <- as.matrix(counts.10x)
counts.10x[1:10, 1:5]
# Rhapsody dataset
# Obtain the count matrix
counts.rhap <- counts(sce.SCC.rhap)
# Make row names unique (if duplicated gene names exist it will affect the merge between matrices)
rownames(counts.rhap) <- make.unique(rownames(counts.rhap))
# Transform into a matrix
counts.rhap <- as.matrix(counts.rhap)
counts.rhap[1:10, 1:5]

# Merge the count matrices keeping the shared and non shared genes
counts.all <- merge(counts.10x, counts.rhap, by= "row.names", all=T)
counts.all %>% dim()
counts.all[1:10, 1:5]

# Format merged matrix
# Transfer the row names
rownames(counts.all) <-  counts.all$Row.names
# Remove the row names column from the matrix
counts.all <- counts.all[ , -1]
counts.all[1:10, 1:5]

# Handling NA's present in the merged matrix
# Check if there are any NA's
is.na(counts.all[1:100, ]) %>% table()
# Replace NA's with zeroes
counts.full <- mutate_all(counts.all, ~coalesce(.,0))
counts.full[1:5, 1:15]
is.na(counts.full[1:100, ]) %>% table()
# Convert to sparse matrix
counts.full <- counts.full %>% as.matrix()
counts.full <- as(counts.full, "sparseMatrix")
counts.full[1:10, 1:5]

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


