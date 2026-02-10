import scvi
import scanpy as sc


####### Subseting the putative glia/melanocytes cluster and performing subclustering with leiden  #################
# Importing the object into python
adata = sc.read_h5ad("scratch/projects/scc_initiation/results/joint_analysis_WT/objects/mSCC_wt_joint_scvi")

# Subset the object
adataSub = adata[adata.obs.leiden_scVI_res08 == "12"].copy() # cluster 12 glia + melan based on markers expression

# Compute the neighbors and TSNE representation
sc.pp.neighbors(adataSub, 
                use_rep="X_scVI",
                n_neighbors=25) # Same as used for the original analyses

sc.tl.tsne(adataSub, 
           use_rep= "X_scVI")

# Perform Leiden clustering
sc.tl.leiden(adataSub, 
             key_added="leiden_scVI_res01", 
             resolution=0.1)


# Create a new column in the object and add the "new clusters" in there
clustpart ='leiden_scVI_res08'
adata.obs['new_clusters'] = adata.obs[clustpart]
# Define the new category to be added in the column
mycat = ['26'] # there are already 0 to 25 clusters
mycat
# Add the new category
adata.obs['new_clusters'] = adata.obs['new_clusters'].cat.add_categories(mycat)
# Define the clusters to modify
subclusters = ['0'] # it is a category. There are 2 clusters 0 and 1. In object subcluster 1 is the glia, so cluster 0 will be 26 now
subclusters
# Retrieve the indexes of the cells in the clusters of interest from the subclustering
cellindx = adataSub.obs[adataSub.obs['leiden_scVI_res01'].values.isin(subclusters)].index
cellindx
# Assign the new cluster partitions
adata.obs.loc[cellindx, 'new_clusters'] = mycat * len(cellindx)


# Save the objects
adataSub.write("scratch/projects/scc_initiation/results/joint_analysis_WT/objects/mSCC_subclustering_cluster12")
adata.write("scratch/projects/scc_initiation/results/joint_analysis_WT/objects/mSCC_wt_joint_scvi")

# Export the obs containing the new cluster partitions as data frame 
adata.obs.to_csv('scratch/projects/scc_initiation/results/joint_analysis_WT/objects/obs_scvi_scc_WT.csv')


