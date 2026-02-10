######## Differential gene expression analysis with scvi built in functions

import scvi
import scanpy as sc
import pandas as pd

## For all clusters
# Importing the object into python
adata = sc.read_h5ad("data/projects/scc_initiation/objects/mSCC_wt_joint_scvi") 

# Import the updated annotations
metadata = pd.read_csv('data/projects/scc_initiation/objects/scc_wt_joint_coldata.csv', index_col=0)
metadata.head() # to display the first 5 lines of loaded data

# Check that the order of the cells is matching between the objects
all(adata.obs_names == metadata.index)
# Create a new column in the object and add the updated annotations
adata.obs['ann_3'] = metadata['ann_3']

# Filter out clusters with less than 10 cells
# Define the clusters to remove
idenRem = ['late_NCC1', 'NCC1', 'NCC2', 'SCP', 'tSC'] # few cells annotated to these categories based on kastriti's dataset
# Filter the dataset
adata[~adata.obs['ann_3'].isin(idenRem)]
adataSub = adata[~adata.obs['ann_3'].isin(idenRem)].copy() 
adataSub.obs['ann_3'].unique()
# Format the categories
adataSub.obs['ann_3'] = adataSub.obs['ann_3'].astype('category')
adataSub.obs['ann_3'].unique()


# Load the pre-trained model
model = scvi.model.SCVI.load("data/projects/scc_initiation/scvi_models/mSCC_wt_joint_model/", adata= adataSub) # with subset data removing clusters with very few cells

# Perform the DGE analysis for all the populations vs the rest
de_df = model.differential_expression(
    groupby= 'ann_3',
    batch_correction=True
)
de_df.head()

# Export the data frame for later usage
de_df.to_csv('scratch/projects/scc_initiation/results/joint_analysis_WT/objects/dge_scvi_scc_WT_all_clusters_final_ann.csv') 

# Save the object with the new clusters partition
adata.write("scratch/projects/scc_initiation/results/joint_analysis_WT/objects/mSCC_wt_joint_scvi")

