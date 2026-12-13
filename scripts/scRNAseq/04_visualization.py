"""
Script: 04_visualization.py
Description: Generate dot plots, violin plots, and heatmaps for main and supplementary figures.
"""
import os
import scanpy as sc
import matplotlib.pyplot as plt
import seaborn as sns
from utils import grouped_obs_mean

ROOT_DIR = './'
output_folder = 'Output/Scanpy'
adata = sc.read_h5ad(os.path.join(output_folder, 'adata_annotated.h5ad'))
sns.set_style('white')

# Define groups for visualization
selected_groups = ['Sal', 'PTX', 'PTXNP']
adata_Cancer_sub = adata[(adata.obs['cell_type2'] == 'Cancer') & (adata.obs['treatment'].isin(selected_groups))].copy()
adata_CAF_sub = adata[(adata.obs['cell_type2'] == 'CAF') & (adata.obs['treatment'].isin(selected_groups))].copy()
adata_Myeloid_sub = adata[(adata.obs['cell_type2'] == 'Myeloid') & (adata.obs['treatment'].isin(selected_groups))].copy()
adata_Mac_sub = adata[(adata.obs['cell_subtype2'].str.contains('Mac', na=False)) & (adata.obs['treatment'].isin(selected_groups))].copy()

# --- 1. TLR and S100 families (Fig 4F, S5C) ---
tlr_genes = ['Tlr1', 'Tlr2', 'Tlr3', 'Tlr4', 'Tlr5', 'Tlr6', 'Tlr7', 'Tlr8', 'Tlr9', 'S100a8', 'S100a9']
sc.pl.dotplot(adata_Cancer_sub, tlr_genes, groupby='treatment', save='_8_Tlr_Cancer.pdf')
sc.pl.dotplot(adata_Mac_sub, tlr_genes, groupby='treatment', save='_8_Tlr_Mac.pdf')

# --- 2. PD-L1 pathway (Fig 5C) ---
pdl1_genes = ['Cd274', 'Tlr4', 'Ikbkg', 'Pik3cb', 'Map3k3', 'Ppp3cc', 'Tirap', 'Akt3',
              'Ifngr2', 'Myd88', 'Raf1', 'Eml4', 'Nfatc3', 'Jak2', 'Plcg1', 'Pik3ca', 'Stat3',
              'Pik3r2', 'Mapk3', 'Akt2', 'Ppp3r1', 'Mapk1', 'Ppp3ca', 'Map2k1', 'Csnk2a1']

# Heatmap generation
mean_exp = grouped_obs_mean(adata_Cancer_sub, 'treatment', marker_genes=pdl1_genes)
group_means = mean_exp.set_index('marker_gene').reindex(pdl1_genes)

plt.figure(figsize=(2, 8))
sns.heatmap(group_means, cmap='viridis', cbar=True, xticklabels=True, yticklabels=True)
plt.title("Mean Expression Heatmap", fontsize=8)
plt.tight_layout()
plt.savefig(os.path.join(output_folder, 'Heatmap_Cancer_PDL1.png'), dpi=300)
plt.close()

# --- 3. EMT-related genes in CAF (Fig 4A) ---
emt_genes = ['Snrpg', 'Cox7c', 'Cox6c', 'Zeb1', 'Uqcr10', 'Snai2', 'Atp5md', 'Mrpl52', 'Cdh2', 'Ccn5',
             'Elob', 'Snai1', 'Ndufa1', 'Ereg', 'Cxcl16', 'Sec61g', 'Sem1', 'Metap2', 'Krtcap2', 'Cox17', 'Morf4l1']
sc.pl.dotplot(adata_CAF_sub, emt_genes, groupby='treatment', save='_8_Metastasis_CAF.pdf')

# --- 4. T cell exhaustion markers (Fig 5H) ---
exhaustion_genes = ['Irf1', 'Irf2', 'Irf3', 'Irf4', 'Irf7', 'Irf9', 'Cd69', 'Nfatc3', 'Tox4']
adata_Tcell = adata[adata.obs['cell_type2'] == 'T'].copy()
sc.pl.dotplot(adata_Tcell, exhaustion_genes, groupby='treatment', save='_8_Exhaustion_T.pdf')

# --- 5. Cell proportion bar chart ---
from utils import get_cluster_proportions, plot_cluster_proportions
props = get_cluster_proportions(adata, cluster_key="cell_type2", sample_key="treatment")
fig = plot_cluster_proportions(props)
fig.savefig(os.path.join(output_folder, 'Cell_proportions.pdf'), dpi=300)
plt.close()