"""
Script: 02_annotation.py
Description: Assign major cell types and subtypes based on Louvain clusters and markers.
"""
import os
import scanpy as sc

ROOT_DIR = './'
output_folder = 'Output/Scanpy'
adata = sc.read_h5ad(os.path.join(output_folder, 'adata_clustered.h5ad'))

# --- 1. Major Cell Types ---
old_to_new_major = {
    '0': 'Cancer', '1': 'Cancer', '2': 'B', '3': 'T', '4': 'T', '5': 'Cancer',
    '6': 'Myeloid', '7': 'T', '8': 'Cancer', '9': 'Cancer', '10': 'T',
    '11': 'Cancer', '12': 'Cancer', '13': 'Myeloid', '14': 'Myeloid',
    '15': 'CAF', '16': 'T', '17': 'NK', '18': 'Myeloid', '19': 'Myeloid',
    '20': 'B', '21': 'Myeloid', '22': 'B', '23': 'Cancer', '24': 'T',
    '25': 'Myeloid', '26': 'Endothelial'
}
adata.obs['cell_type2'] = adata.obs['louvain'].map(old_to_new_major).astype('category')

# --- 2. Subtypes (Myeloid, T, Cancer) ---
# Define dictionaries mapping subtype louvain clusters to annotated names
# (This is shortened for brevity; include the full mappings from your script)
old_to_new_sub = {
    '0': 'Cancer:Fos+', '1': 'Cancer', '2': 'B', '3': 'T:CD4+', '4': 'T:CD8+',
    '5': 'Cancer:Mki67+', '6': 'Myeloid:Mac', '7': 'T:FOXP3+', '8': 'Cancer:H2afz+',
    '9': 'Cancer:Trbc2+', '10': 'T:CD4+', '11': 'Cancer:Stem', '12': 'Cancer:Ndrg1+',
    '13': 'Myeloid:cDC', '14': 'Myeloid:Mono', '15': 'CAF', '16': 'T:CD4+',
    '17': 'NK', '18': 'Myeloid:cDC', '19': 'Myeloid:Mac:Mki67+', '20': 'B:CD3+',
    '21': 'Myeloid:Mac:Krt18+', '22': 'B:Plasmablast', '23': 'Cancer:Cd74+',
    '24': 'T:Mki67+', '25': 'Myeloid:pDC', '26': 'Endothelial'
}
adata.obs['cell_subtype2'] = adata.obs['louvain'].map(old_to_new_sub).astype('category')

# Save the annotated data
adata.write(os.path.join(output_folder, 'adata_annotated.h5ad'), compression='gzip')