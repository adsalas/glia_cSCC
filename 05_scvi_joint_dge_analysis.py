
import scvi
import scanpy as sc

######## Differential gene expression analysis with scvi built in functions for identifying glia vs melanocytes

## For all clusters
# Importing the object into python
adata = sc.read_h5ad("scratch/projects/scc_initiation/results/joint_analysis_WT/objects/mSCC_wt_joint_scvi")

# Load the pre-trained model
model = scvi.model.SCVI.load("scratch/projects/scc_initiation/results/joint_analysis_WT/scvi_models/mSCC_wt_joint_model/", adata= adata)


# Perform the DGE analysis for all the populations vs the rest
de_df = model.differential_expression(
    groupby= 'new_clusters',
    batch_correction=True
    
)

de_df.head()

# Export the data frame
de_df.to_csv('scratch/projects/scc_initiation/results/joint_analysis_WT/objects/dge_scvi_scc_WT_all_clusters.csv') 





