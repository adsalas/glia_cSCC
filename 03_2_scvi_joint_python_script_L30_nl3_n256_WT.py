
import scvi
import scanpy as sc
import matplotlib
import matplotlib.pyplot as plt
plt.switch_backend('agg')
matplotlib.use("Agg", force=True)
sc.set_figure_params(figsize=(4, 4))
sc.settings.figdir ="scratch/projects/scc_initiation/results/joint_analysis/figures/"  # define the directory for the plots

# Load the data
adata = r.sce_SCC_adata
# Preprocess the data to remove lowly expressed genes
sc.pp.filter_genes(adata, min_counts=3)
# Normalize the data
adata.layers["counts"] = adata.X.copy() # preserve counts
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
adata.raw = adata 

# Set up the model with the information about variables to correct for
scvi.model.SCVI.setup_anndata(
    adata,
    layer="counts",
    batch_key= "Tech",
    categorical_covariate_keys=["Sample"],
    continuous_covariate_keys= ['subsets_Mito_percent'] 
)

# Create the model
model = scvi.model.SCVI(adata, 
                        n_latent=30, 
                        n_layers=3, 
                        n_hidden= 256, 
                        dispersion= 'gene-batch')

# Train the model
model.train(check_val_every_n_epoch=1) 

# Save the trained model:
model.save("scratch/projects/scc_initiation/results/joint_analysis/scvi_models/mSCC_wt_joint_model")
# NOTE: The "scvi_models/XXXX" folder will be created and it will not
#       save the model if the folder already exists!!! 


# Obtain the model outputs
# Obtain the latent representation
latent = model.get_latent_representation()
# Store the latent representation in the anndata
adata.obsm["X_scVI"] = latent
# Obtain the denoised normalized values and store them in the anndata
adata.layers["scvi_normalized"] = model.get_normalized_expression(transform_batch = '10X',
	library_size='latent'
)


# Visualize the integrated, non-corrected output
# Compute the PCA 
sc.tl.pca(adata)
# Compute the kNNs
sc.pp.neighbors(adata, n_pcs=40, n_neighbors=25)
# Compute the t-SNE
sc.tl.tsne(adata, n_pcs = 40)

# Visualize the variables of interest prior correction
sc.pl.tsne(
    adata,
    color=["Sample"],
    ncols=1,
    frameon=False,
    save = "_mSCC_joint_Sample_uncorrected.svg"
)

sc.pl.tsne(
    adata,
    color=["Processing_batch"],
    ncols=1,
    frameon=False,
    save = "_mSCC_joint_Processing_batch_uncorrected.svg"
)

sc.pl.tsne(
    adata,
    color=["Location"],
    ncols=1,
    frameon=False,
    save = "_mSCC_joint_Location_uncorrected.svg"
)

sc.pl.tsne(
    adata,
    color=["Tech"],
    ncols=1,
    frameon=False,
    save = "_mSCC_joint_Tech_uncorrected.svg"
)

# Visualize the integrated, scvi-corrected output
# Compute the kNNS using the scVI latent space
sc.pp.neighbors(adata, use_rep="X_scVI", n_neighbors=25) 
# Compute the t-SNE
sc.tl.tsne(adata, use_rep= "X_scVI")

# Visualize the variables of interest after correction
sc.pl.tsne(
    adata,
    color=["Sample"],
    ncols=1,
    frameon=False,
    save = "_mSCC_joint_Sample_corrected.svg"
)

sc.pl.tsne(
    adata,
    color=["Processing_batch"],
    ncols=1,
    frameon=False,
    save = "_mSCC_joint_Processing_batch_corrected.svg"
)

sc.pl.tsne(
    adata,
    color=["Location"],
    ncols=1,
    frameon=False,
    save = "_mSCC_joint_Location_corrected.svg"
)

sc.pl.tsne(
    adata,
    color=["Tech"],
    ncols=1,
    frameon=False,
    save = "_mSCC_joint_Tech_corrected.svg"
)

# Perform Leiden clustering
sc.tl.leiden(adata, key_added="leiden_scVI_res08", resolution=0.8)

sc.pl.tsne(
    adata,
    color=["leiden_scVI_res08"],
    frameon=False,
    legend_loc = "on data",
    save = "_mSCC_joint_leiden_clustering_res08.svg"
)

# Explore the expression of some genes of interest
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


sc.pl.tsne(
    adata,
    color=["Plp1"],
    frameon=False,
    size= 25, 
    color_map = 'pink',
    layer = "scvi_normalized",
    save = "_mSCC_joint_PLP1.svg"
)

sc.pl.tsne(
    adata,
    color=["Mbp"],
    frameon=False,
    size= 25, 
    color_map = 'pink',
    layer = "scvi_normalized",
    save = "_mSCC_joint_MBP.svg"
)

sc.pl.tsne(
    adata,
    color=["Mitf"],
    frameon=False,
    size= 25, 
    color_map = 'pink',
    layer = "scvi_normalized",
    save = "_mSCC_joint_MITF.svg"
)

sc.pl.tsne(
    adata,
    color=["Pmel"],
    frameon=False,
    size= 25, 
    color_map = 'pink',
    layer = "scvi_normalized",
    save = "_mSCC_joint_PMEL.svg"
)
# Saving the anndata object
adata.write("scratch/projects/scc_initiation/results/joint_analysis/objects/mSCC_wt_joint_scvi")





