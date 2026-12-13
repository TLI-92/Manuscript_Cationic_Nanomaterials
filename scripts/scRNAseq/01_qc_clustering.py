"""
Script: 01_qc_clustering.py
Description: Data loading, quality control, normalization, PCA, and clustering.
"""
import os
import numpy as np
import scanpy as sc
import anndata as an
import matplotlib as mpl

# --- 1. Settings ---
ROOT_DIR = './' # 请根据实际情况修改相对路径
input_folder = 'Input/Scanpy'
output_folder = 'Output/Scanpy'
os.makedirs(output_folder, exist_ok=True)

mpl.rcParams['pdf.fonttype'] = 42
mpl.rcParams['font.sans-serif'] = 'Arial'
sc.settings.verbosity = 2
sc.settings.set_figure_params(dpi=90, facecolor='white', dpi_save=300, figsize=(4, 4))

# --- 2. Load Data ---
filenames = ['KT001', 'KT003', 'KT004']
adatas = {}
for name in filenames:
    adatas[name] = sc.read_10x_mtx(os.path.join(ROOT_DIR, input_folder, name), cache=True)
adata = an.concat(adatas, label='sample')

# Rename categories
adata.obs["treatment"] = adata.obs["sample"]
adata.rename_categories('treatment', ['Sal', 'PTX', 'PTXNP'])

# --- 3. Quality Control & Filtering ---
# Filter genes/cells
adata = adata[np.asarray(adata.X.sum(axis=1)).reshape(-1) > 1000]
adata = adata[:, np.asarray(adata.X.sum(axis=0)).reshape(-1) > 0]
sc.pp.filter_cells(adata, min_genes=500)
sc.pp.filter_cells(adata, max_genes=9000)
sc.pp.filter_genes(adata, min_cells=3)

# Compute mitochondrial content
mito_genes = adata.var_names.str.startswith('mt-')
adata.obs['percent_mito'] = np.sum(adata[:, mito_genes].X, axis=1).A1 / np.sum(adata.X, axis=1).A1
adata.obs['n_counts'] = adata.X.sum(axis=1).A1

# Filter by mt content, genes
mask = (adata.obs.n_genes < 9000) & (adata.obs.n_genes > 200) & (adata.obs.percent_mito < 0.2)
adata = adata[mask, :].copy()

# Remove mt, Gm, Rpl, Rps genes
genes_to_keep = ~adata.var_names.str.startswith(('mt-', 'Gm', 'Rpl', 'Rps'))
adata = adata[:, genes_to_keep].copy()

# --- 4. Normalization & Clustering ---
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
adata.raw = adata  # Freeze state

sc.pp.highly_variable_genes(adata, min_mean=0.01, max_mean=8, min_disp=1, n_top_genes=2000, flavor="cell_ranger", n_bins=20)
sc.pp.scale(adata, max_value=10)
sc.tl.pca(adata, svd_solver='arpack', use_highly_variable=True)
sc.pp.neighbors(adata, n_neighbors=20, n_pcs=10)
sc.tl.umap(adata)
sc.tl.louvain(adata, resolution=1.1, random_state=42)

# Save intermediate data
adata.write(os.path.join(output_folder, 'adata_clustered.h5ad'), compression='gzip')