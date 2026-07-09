
import scvi
import scanpy as sc
import matplotlib
import matplotlib.pyplot as plt
plt.switch_backend('agg')
matplotlib.use("Agg", force=True)
sc.set_figure_params(figsize=(4, 4))
sc.settings.figdir ="scratch/projects/scc_initiation/results/10x_analysis/figures/"  # define the directory for the plots

# Load the data
adata = r.scc_adata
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
    categorical_covariate_keys=["Sample", "Processing_batch", "Location"], 
    continuous_covariate_keys= ['subsets_Mito_percent']
)

# Create the model
model = scvi.model.SCVI(adata, 
                        n_latent= 10,
                        n_layers= 1,
                        n_hidden= 128
                        )

# Train the model
model.train(max_epochs=200)

# Save the trained model:
model.save("scratch/projects/scc_initiation/results/10x_analysis/scvi_models/mSCC_10x_model")
# NOTE: The "scvi_models/XXXX" folder will be created and it will not
#       save the model if the folder already exists!!! 


# Obtain the model outputs
# Obtain the latent representation
latent = model.get_latent_representation()
# Store the latent representation in the anndata
adata.obsm["X_scVI"] = latent
# Obtain the denoised normalized values and store them in the anndata
adata.layers["scvi_normalized"] = model.get_normalized_expression(
    library_size=1e4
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
    save = "_mSCC_10x_Sample_uncorrected.svg"
)

sc.pl.tsne(
    adata,
    color=["Processing_batch"],
    ncols=1,
    frameon=False,
    save = "_mSCC_10x_Processing_batch_uncorrected.svg"
)

sc.pl.tsne(
    adata,
    color=["Location"],
    ncols=1,
    frameon=False,
    save = "_mSCC_10x_Location_uncorrected.svg"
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
    save = "_mSCC_10x_Sample_corrected.svg"
)

sc.pl.tsne(
    adata,
    color=["Processing_batch"],
    ncols=1,
    frameon=False,
    save = "_mSCC_10x_Processing_batch_corrected.svg"
)

sc.pl.tsne(
    adata,
    color=["Location"],
    ncols=1,
    frameon=False,
    save = "_mSCC_10x_Location_corrected.svg"
)

# Perform Leiden clustering
sc.tl.leiden(adata, key_added="leiden_scVI_res08", resolution=0.8)

sc.pl.tsne(
    adata,
    color=["leiden_scVI_res08"],
    frameon=False,
    legend_loc = "on data",
    save = "_mSCC_10x_leiden_clustering_res08.svg"
)



# Explore the expression of some genes of interest
# Define the figure settings
sc.set_figure_params(figsize=(4.5, 4))

sc.pl.tsne(
    adata,
    color=["Sox10"],
    gene_symbols="Symbol",
    frameon=False, 
    size= 25, 
    color_map = 'pink',
    layer = "scvi_normalized",
    save = "_mSCC_10x_Sox10.svg"
)


sc.pl.tsne(
    adata,
    color=["Plp1"],
    gene_symbols="Symbol",
    frameon=False,
    size= 25, 
    color_map = 'pink',
    layer = "scvi_normalized",
    save = "_mSCC_10x_PLP1.svg"
)

sc.pl.tsne(
    adata,
    color=["Mbp"],
    gene_symbols="Symbol",
    frameon=False,
    size= 25, 
    color_map = 'pink',
    layer = "scvi_normalized",
    save = "_mSCC_10x_MBP.svg"
)

sc.pl.tsne(
    adata,
    color=["Mitf"],
    gene_symbols="Symbol",
    frameon=False,
    size= 25, 
    color_map = 'pink',
    layer = "scvi_normalized",
    save = "_mSCC_10x_MITF.svg"
)

sc.pl.tsne(
    adata,
    color=["Pmel"],
    gene_symbols="Symbol",
    frameon=False,
    size= 25, 
    color_map = 'pink',
    layer = "scvi_normalized",
    save = "_mSCC_10x_PMEL.svg"
)
# Saving the anndata object
adata.write("scratch/projects/scc_initiation/results/10x_analysis/objects/mSCC_10x_scvi")




