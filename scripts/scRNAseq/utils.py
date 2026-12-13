import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

def grouped_obs_mean(adata, group_key, layer=None, gene_symbols=None, marker_genes=None):
    """计算特定分组的基因平均表达量，并可按 marker 基因过滤。"""
    get_matrix = lambda x: x.layers[layer] if layer else x.X
    if gene_symbols is not None:
        gene_index = adata.var[gene_symbols]
    else:
        gene_index = adata.var_names

    if marker_genes is not None:
        valid_genes = gene_index.isin(marker_genes)
        if not valid_genes.any():
            raise ValueError("None of the provided marker genes are found in the dataset.")
        gene_index = gene_index[valid_genes]
        adata = adata[:, valid_genes]

    grouped = adata.obs.groupby(group_key)
    out = pd.DataFrame(
        np.zeros((adata.shape[1], len(grouped)), dtype=np.float64),
        columns=grouped.groups.keys(),
        index=gene_index
    )

    for group, idx in grouped.indices.items():
        X = get_matrix(adata[idx])
        out[group] = np.ravel(X.mean(axis=0, dtype=np.float64))

    out.reset_index(inplace=True)
    out.rename(columns={'index': 'marker_gene'}, inplace=True)
    return out

def get_cluster_proportions(adata, cluster_key="cluster_final", sample_key="replicate", drop_values=None):
    """计算不同样本中各个细胞亚群的比例。"""
    adata_tmp = adata.copy()
    sizes = adata_tmp.obs.groupby([cluster_key, sample_key]).size().reset_index()
    sizes.drop_duplicates(subset=[sample_key], inplace=True)
    props = sizes.pivot(columns=sample_key, index=cluster_key).T
    props.index = props.index.droplevel(0)
    props.fillna(0, inplace=True)

    if drop_values is not None:
        for drop_value in drop_values:
            props.drop(drop_value, axis=0, inplace=True)
    return props

def plot_cluster_proportions(cluster_props, cluster_palette=None, xlabel_rotation=0):
    """绘制细胞亚群比例条形图。"""
    fig, ax = plt.subplots(dpi=300)
    fig.patch.set_facecolor("white")
    cmap = None
    if cluster_palette is not None:
        cmap = sns.palettes.blend_palette(cluster_palette, n_colors=len(cluster_palette), as_cmap=True)

    cluster_props.plot(kind="bar", x=cluster_props.index, stacked=True, ax=ax, legend=None, colormap=cmap)
    ax.legend(bbox_to_anchor=(1.01, 1), frameon=False, title="Cluster")
    sns.despine(fig, ax)
    ax.tick_params(axis="x", rotation=xlabel_rotation)
    ax.set_xlabel(cluster_props.index.name.capitalize())
    ax.set_ylabel("Proportion")
    fig.tight_layout()
    return fig