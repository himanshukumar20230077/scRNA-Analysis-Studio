"""Scanpy-backed processing with the Module C table and metadata schema."""
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.sparse import issparse


def scanpy_qc(scanpy, counts, meta, features, config):
    values = counts.data if issparse(counts) else counts
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError("Scanpy requires finite, nonnegative values in the raw count matrix.")
    if not meta.index.is_unique or not features.index.is_unique:
        raise ValueError("Scanpy requires unique cell and gene identifiers.")
    adata = scanpy.AnnData(X=counts, obs=meta.copy(), var=features.copy())
    symbols = adata.var["gene_symbol"].astype(str)
    adata.var["mt"] = symbols.str.startswith(config.get("mitochondrial_prefix", "MT-"))
    adata.var["ribo"] = symbols.str.startswith(tuple(config.get("ribo_prefixes", ["RPS", "RPL"])))
    scanpy.pp.calculate_qc_metrics(
        adata, qc_vars=["mt", "ribo"], percent_top=None, log1p=False, inplace=True
    )
    for column in ("pct_counts_mt", "pct_counts_ribo"):
        adata.obs[column] = adata.obs[column].fillna(0)
    return adata


def scanpy_process(scanpy, adata, cell_mask, min_cells_gene, config, seed):
    adata = adata[cell_mask.to_numpy()].copy()
    if adata.n_obs < 3:
        raise ValueError(f"Only {adata.n_obs} cells passed QC. At least 3 are needed for Module C PCA.")
    scanpy.pp.filter_genes(adata, min_cells=min_cells_gene)
    if adata.n_vars < 3:
        raise ValueError(f"Only {adata.n_vars} genes passed QC. At least 3 are needed for Module C PCA.")

    adata.layers["counts"] = adata.X.copy()
    adata.X = adata.X.astype(np.float64)
    scanpy.pp.normalize_total(adata, target_sum=float(config.get("target_sum", 10000)))
    scanpy.pp.log1p(adata)
    n_top = min(int(config.get("n_top_genes", 50)), adata.n_vars)
    if n_top < 3:
        raise ValueError("scanpy_analysis.n_top_genes must allow at least 3 genes for PCA.")
    scanpy.pp.highly_variable_genes(adata, n_top_genes=n_top, flavor="seurat")
    selected = adata.var["highly_variable"]
    n_pcs = min(int(config.get("n_pcs", 10)), adata.n_obs - 1, int(selected.sum()) - 1)
    if n_pcs < 2:
        raise ValueError("Module C needs 2 principal components. Check n_pcs and the number of variable genes.")

    pca_input = adata[:, selected.to_numpy()].copy()
    scanpy.pp.scale(pca_input, max_value=float(config.get("scale_max_value", 10)))
    scanpy.pp.pca(pca_input, n_comps=n_pcs, svd_solver="arpack", random_state=seed)
    adata.obsm["X_pca"] = pca_input.obsm["X_pca"]
    adata.uns["pca"] = pca_input.uns["pca"]
    neighbors = min(int(config.get("n_neighbors", 10)), adata.n_obs - 1)
    if neighbors < 2:
        raise ValueError("scanpy_analysis.n_neighbors must be at least 2.")
    scanpy.pp.neighbors(adata, n_neighbors=neighbors, n_pcs=n_pcs, use_rep="X_pca",
                        random_state=seed)
    scanpy.tl.umap(adata, init_pos="random", random_state=seed)

    clustering = config.get("clustering_method", "leiden")
    if clustering == "leiden":
        scanpy.tl.leiden(adata, resolution=float(config.get("clustering_resolution", 0.6)),
                         key_added="cluster", flavor="igraph", directed=False, n_iterations=2,
                         random_state=seed)
        adata.obs["cluster"] = adata.obs["cluster"].cat.rename_categories(
            lambda label: f"Cluster_{int(label) + 1}"
        )
    elif clustering == "ward_hierarchical":
        linkage_matrix = linkage(adata.obsm["X_pca"], method="ward")
        labels = fcluster(linkage_matrix, int(config.get("n_Clusters_fallback", 4)), criterion="maxclust")
        adata.obs["cluster"] = pd.Categorical([f"Cluster_{label}" for label in labels])
    else:
        raise ValueError(f"Unsupported scanpy_analysis.clustering_method: {clustering!r}")

    adata.obs["PC1"] = adata.obsm["X_pca"][:, 0]
    adata.obs["PC2"] = adata.obsm["X_pca"][:, 1]
    adata.obs["UMAP1"] = adata.obsm["X_umap"][:, 0]
    adata.obs["UMAP2"] = adata.obsm["X_umap"][:, 1]
    return adata


def scanpy_markers(scanpy, adata, top_n):
    sizes = adata.obs["cluster"].value_counts()
    groups = sizes[(sizes >= 2) & (sizes <= adata.n_obs - 2)].index.tolist()
    columns = ["cluster", "gene", "log2fc_vs_rest", "pval", "padj", "marker_score"]
    if not groups:
        return pd.DataFrame(columns=columns)
    scanpy.tl.rank_genes_groups(
        adata, groupby="cluster", groups=groups, reference="rest", method="wilcoxon",
        n_genes=min(top_n, adata.n_vars), corr_method="benjamini-hochberg", tie_correct=True,
        use_raw=False,
    )
    markers = scanpy.get.rank_genes_groups_df(adata, group=groups).rename(columns={
        "group": "cluster", "names": "gene", "logfoldchanges": "log2fc_vs_rest",
        "pvals": "pval", "pvals_adj": "padj", "scores": "marker_score",
    })
    # Scanpy omits the group column when only one group is requested.
    if "cluster" not in markers:
        markers["cluster"] = groups[0]
    return markers[columns]
