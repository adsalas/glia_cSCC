######## Differential gene expression analysis with scvi built in functions

import scvi  # version '0.16.1'
import anndata
import pandas as pd


# Importing the object into python
adata = anndata.read('/scratch/projects/scc_initiation/results/10x_analysis/objects/mSCC_10x_scvi')

# Import the coldata obtained from the SingleCellExperiment object
data = pd.read_csv('/path/to/objects/10x_scc_coldata.csv', index_col= 0)
data.head() # to display the first 5 lines of loaded data

# Transfer the annotations to the anndata object
adata.obs['cell.ann.collapsed'] = data['cell.ann.collapsed']
adata.obs['condition'] = data['condition']
adata.obs.head()

## DGE for the Glia comparing CTRL vs Glia cKO
# Subset the glia cells keeping both conditions for DGE analysis
glia_cells = data[data['cell.ann.collapsed'] == 'Glia']
glia_cells.head()

# Subset the anndata for the Glia cells
adata_glia = adata[glia_cells.index, : ].copy()

# Load the pre-trained model
model = scvi.model.SCVI.load("/scratch/projects/scc_initiation/results/10x_analysis/scvi_models/mSCC_10x_model/", 
                              adata= adata_glia)

# NOTE:
    # Load the model using the subset data 
    
# Perform the DGE analysis for Uninjured skin vs wounds
de_df1 = model.differential_expression(
    groupby= 'condition', 
    delta= 0.10, # 0.25 (default) for the scvi DE analysis. I used a lower value to recover more genes
    group1= 'CTRL',
    group2= 'Glia cKO'
)
de_df1.head()

# Export the data frame for usage in R
de_df1.to_csv('/path/to/objects/dge_sox10_glia_CTLvscKO_scvi_fdr_05.csv')
