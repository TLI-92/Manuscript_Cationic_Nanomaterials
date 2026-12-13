"""
Script: 03_differential_expression.py
Description: Calculate DEGs for specific cell types and export CSV tables.
"""
import os
import numpy as np
import pandas as pd
import scanpy as sc

ROOT_DIR = './'
output_folder = 'Output/Scanpy'
os.makedirs(os.path.join(output_folder, "csv"), exist_ok=True)

adata = sc.read_h5ad(os.path.join(output_folder, 'adata_annotated.h5ad'))

def export_deg(adata, groupby, group, ref, out_name):
    sc.tl.rank_genes_groups(adata, groupby, groups=[group], reference=ref, method='wilcoxon')
    result = adata.uns['rank_genes_groups']
    df = pd.DataFrame({
        'name': result['names'][group],
        'logFC': result['logfoldchanges'][group],
        'padj': result['pvals_adj'][group]
    })
    df.to_csv(os.path.join(output_folder, "csv", out_name), index=False)

# 1. Cancer cells: PTXNP vs PTX
adata_Cancer = adata[adata.obs['cell_type2'] == 'Cancer'].copy()
export_deg(adata_Cancer, 'treatment', 'PTXNP', 'PTX', '_7_treatment_mkrs_Cancer_PTXNP-PTX_padj.csv')

# 2. CAF: PTXNP vs PTX
adata_CAF = adata[adata.obs['cell_type2'] == 'CAF'].copy()
export_deg(adata_CAF, 'treatment', 'PTXNP', 'PTX', '_7_treatment_mkrs_CAF_PTXNP-PTX_padj.csv')

# 3. Macrophages: PTXNP vs PTX
adata_Mac = adata[adata.obs['cell_subtype2'].isin(['Myeloid:Mac', 'Myeloid:Mac:Mki67+', 'Myeloid:Mac:Krt18+'])].copy()
export_deg(adata_Mac, 'treatment', 'PTXNP', 'PTX', '_7_treatment_mkrs_Mac_PTXNP-PTX_padj.csv')

# 4. T cells: PTXNP vs PTX
adata_Tcell = adata[adata.obs['cell_type2'] == 'T'].copy()
export_deg(adata_Tcell, 'treatment', 'PTXNP', 'PTX', '_7_treatment_mkrs_T_PTXNP_PTX_padj.csv')

# Global comparison (PTXNP vs PTX)
sc.tl.rank_genes_groups(adata, 'treatment', groups=['PTXNP'], reference='PTX', method='wilcoxon', min_percent=0.25)
result = adata.uns['rank_genes_groups']
df = pd.DataFrame({
    'name': result['names']['PTXNP'],
    'logFC': result['logfoldchanges']['PTXNP'],
    'padj': result['pvals_adj']['PTXNP']
})
df.to_csv(os.path.join(output_folder, "csv", '_8_GO_mkrs_PTXNP_PTX.csv'), index=False)