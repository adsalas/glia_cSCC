######## Differential gene expression analysis with scvi built in functions

import scvi  # version '0.16.1'
import anndata
import pandas as pd

## For all clusters
# Importing the object into python
adata = anndata.read('/scratch/projects/scc_initiation/results/10x_analysis/objects/mSCC_10x_scvi')

# # Subset the samples in the anndata object
# my_samples = 'UW'
# adata1 = adata[adata.obs['Condition'] == my_samples].copy()

# Import the coldata obtained from the SingleCellExperiment object
data = pd.read_csv('/path/to/objects/10x_scc_coldata.csv', index_col= 0)
data.head() # to display the first 5 lines of loaded data

# Transfer the annotations to the anndata object
adata.obs['cell.ann.collapsed'] = data['cell.ann.collapsed']
adata.obs['condition'] = data['condition']
adata.obs.head()

# Remove the clusters with too few cells in at least one of the groups (less than 10)
data = data[data['cell.ann.collapsed'] != 'Adipo']
data.head()

# Subset the samples in the anndata object
x_ko = data[data['condition'] == 'Glia cKO']
x_ko
x_ko.head()

# Subset the anndata object
adata_ko = adata[x_ko.index, : ].copy()

# Load the pre-trained model
model = scvi.model.SCVI.load("/scratch/projects/scc_initiation/results/10x_analysis/scvi_models/mSCC_10x_model/", 
                              adata= adata_ko)

# NOTE:
    # Load the model using the subset data 

# Perform the DGE analysis for all the populations vs the rest
de_df_ko = model.differential_expression(
    groupby= 'cell.ann.collapsed'
       
)
de_df_ko.head()


# Export the data frame for usage in R
de_df_ko.to_csv('/path/to/objects/dge_sox10_cKO_samples_scvi_fdr_05.csv')
