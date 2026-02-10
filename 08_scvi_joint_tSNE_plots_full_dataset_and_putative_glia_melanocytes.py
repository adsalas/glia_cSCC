
import scanpy as sc
import pandas as pd

# Define the folfer to save the figures
sc.settings.figdir ="/scratch/projects/scc_initiation/results/joint_analysis_WT/annotation/"


####### tSNE plots for the full dataset and glia/melanocytes subclustering #################
# Importing the objects into python
adata = sc.read_h5ad("scratch/projects/scc_initiation/results/joint_analysis_WT/objects/mSCC_wt_joint_scvi")
adataSub = sc.read_h5ad("scratch/projects/scc_initiation/results/joint_analysis_WT/objects/mSCC_subclustering_cluster12")


# Import the updated annotations
metadata = pd.read_csv('scratch/projects/scc_initiation/results/joint_analysis_WT/objects/scc_wt_joint_coldata.csv', index_col=0)
metadata.head() # to display the first 5 lines of loaded data
# Check that the cell names match in order
all(adata.obs_names == metadata.index)
# Add the new annotations
adata.obs['new_clusters'] = metadata['new_clusters']
adata.obs['ann_collapsed'] = metadata['ann_collapsed']


##### Making and exporting the representations
## Full dataset

# Sox10 expression
# Define the figure settings
sc.set_figure_params(figsize=(4.5, 4))

sc.pl.tsne(
    adata,
    color=["Sox10"],
    frameon=False, 
    size= 25, 
    color_map = 'pink',
    layer = "scvi_normalized",
    save = "_mSCC_joint_Sox10.svg"
)

# New cluster partitions
# Define the figure settings
sc.set_figure_params(figsize=(6.5, 6))

sc.pl.tsne(
    adata,
    color=["new_clusters"],
    frameon=False, 
    size= 10, 
    legend_fontsize = 'small',
    legend_loc = 'on data', 
    save = "_mSCC_joint_new_clusters.svg"
)

# Collapsed cluster annotations
# Define the colors palette to use for the representation
mypal = ["#E41A1C",
         "#449C74",
         "#6C866F",
         "#586A99",
         "#AC5D7E",
         "#AEC7E8",
         "#F29309",
         "#F684A0",
         "#D093C7",
         "#B27C81", 
         "#906D58",
         "#50A7DC",
         "#283F83",
         "#64BD80",
         "#C0D561",
         "#E5BA0E",
         "#F89D8A"]

# Define the figure settings
sc.set_figure_params(figsize=(6.5, 6))

sc.pl.tsne(
    adata,
    color=["ann_collapsed"],
    frameon=False, 
    size= 10, 
    palette = mypal,
    legend_fontsize = 'small',
    legend_loc = 'on data', 
    save = "_mSCC_joint_ann_collapsed.svg"
)


## Glia/melanocytes subclustering

# Subcluster partitions
# Define the figure settings
sc.set_figure_params(figsize=(3.5, 3))

sc.pl.tsne(
    adataSub,
    color=['leiden_scVI_res01'], 
    frameon=False, 
    size= 120, 
    legend_loc= 'none',
    layer = "scvi_normalized",
    save = "_mSCC_joint_cluster12_subclusters.svg"
)

# Plot the expression of some genes of interest
sc.pl.tsne(
    adataSub,
    color=['Mitf','Plp1','Sox2','Ngfr'],
    frameon=False, 
    size= 120,
    color_map = 'pink',
    layer = "scvi_normalized",
    save = "_mSCC_joint_cluster12_subclusters_Ngfr_Sox2_Mitf_Plp1.svg"
)


