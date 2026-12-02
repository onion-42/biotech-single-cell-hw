"""Functions and gene sets of the TLS homework, copied unchanged from hw_tls_core.ipynb (cells 8 and 10, tag v1)."""
import anndata as ad
import harmonypy
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from scipy.stats import median_abs_deviation
from sklearn.neighbors import NearestNeighbors


QC_RULES = (
    ("log1p_total_counts", "both"),
    ("log1p_n_genes_by_counts", "both"),
    ("pct_counts_in_top_20_genes", "upper"),
    ("pct_counts_mt", "upper"),
)


def compute_qc_metrics(adata: ad.AnnData) -> ad.AnnData:
    """Copy with per-cell QC metrics in obs (total counts, genes detected, % mitochondrial, % in top 20 genes)."""
    out = adata.copy()
    out.var["mt"] = out.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(out, qc_vars=["mt"], percent_top=[20], log1p=True, inplace=True)
    return out


def is_mad_outlier(values: pd.Series, nmads: float, side: str = "both") -> pd.Series:
    """Flag values further than nmads median absolute deviations (MAD) from the median."""
    median = values.median()
    mad = median_abs_deviation(values.to_numpy(dtype=float))
    low, high = median - nmads * mad, median + nmads * mad
    if side == "lower":
        return values < low
    if side == "upper":
        return values > high
    return (values < low) | (values > high)


def flag_low_quality(adata: ad.AnnData, nmads: float, groupby: str = "sample") -> pd.Series:
    """True for low-quality cells: a MAD outlier in any metric of QC_RULES, computed inside each sample."""
    flags = pd.Series(False, index=adata.obs_names)
    for _, obs in adata.obs.groupby(groupby, observed=True):
        bad = pd.Series(False, index=obs.index)
        for column, side in QC_RULES:
            bad = bad | is_mad_outlier(obs[column], nmads, side)
        flags.loc[obs.index] = bad
    return flags


def run_scrublet(adata: ad.AnnData, groupby: str = "sample", seed: int = 0) -> pd.Series:
    """True for predicted doublets; Scrublet runs inside each sample on raw counts."""
    predicted = pd.Series(False, index=adata.obs_names)
    for _, obs in adata.obs.groupby(groupby, observed=True):
        sub = ad.AnnData(X=adata[obs.index].X.copy())
        sc.pp.scrublet(sub, random_state=seed)
        predicted.loc[obs.index] = sub.obs["predicted_doublet"].to_numpy(dtype=bool)
    return predicted


def run_harmony(adata: ad.AnnData, key: str = "sample", basis: str = "X_pca", seed: int = 0) -> np.ndarray:
    """Harmony-corrected copy of adata.obsm[basis] (cells x components)."""
    result = harmonypy.run_harmony(adata.obsm[basis], adata.obs, key, random_state=seed)
    corrected = np.asarray(result.Z_corr)
    # harmonypy versions differ in the orientation of Z_corr
    return corrected if corrected.shape[0] == adata.n_obs else corrected.T


def same_sample_fraction(adata: ad.AnnData, use_rep: str, n_pcs: int, groupby: str = "sample",
                         n_neighbors: int = 15) -> float:
    """Mean share of a cell's nearest neighbours that come from the cell's own sample."""
    points = adata.obsm[use_rep][:, :n_pcs]
    _, index = NearestNeighbors(n_neighbors=n_neighbors + 1).fit(points).kneighbors(points)
    labels = adata.obs[groupby].to_numpy()
    return float((labels[index[:, 1:]] == labels[:, None]).mean())


def sample_means(adata: ad.AnnData, columns: list[str], groupby: str = "sample") -> pd.DataFrame:
    """Mean of obs columns per sample, plus the condition of the sample."""
    means = adata.obs.groupby(groupby, observed=True)[columns].mean()
    condition = adata.obs.groupby(groupby, observed=True)["condition"].first()
    return means.assign(condition=condition.astype(str))


def pseudobulk(adata: ad.AnnData, groupby: str = "sample") -> pd.DataFrame:
    """Sum the raw counts of all cells of one sample: genes x samples."""
    groups = adata.obs[groupby].astype("category")
    onehot = sp.csr_matrix(pd.get_dummies(groups).to_numpy(dtype=float))
    summed = adata.layers["counts"].T @ onehot
    return pd.DataFrame(np.asarray(summed.todense()), index=adata.var_names, columns=groups.cat.categories)


def run_deseq2(counts: pd.DataFrame, meta: pd.DataFrame, factor: str, test: str, reference: str,
               min_total: int = 10) -> pd.DataFrame:
    """DESeq2 (pydeseq2) on a genes x samples count table; positive log2FoldChange = higher in `test`."""
    counts = counts.loc[counts.sum(axis=1) >= min_total]
    dds = DeseqDataSet(counts=counts.T.round().astype(int), metadata=meta.loc[counts.columns],
                       design=f"~{factor}", quiet=True)
    dds.deseq2()
    stats = DeseqStats(dds, contrast=[factor, test, reference], quiet=True)
    stats.summary()
    return stats.results_df.sort_values("padj")


def volcano(res: pd.DataFrame, title: str, alpha: float = 0.05, n_labels: int = 10) -> None:
    """log2 fold change against -log10 adjusted p-value; significant genes in red, top genes labelled."""
    table = res.dropna(subset=["padj"])
    significant = table["padj"] < alpha
    y = -np.log10(table["padj"].clip(lower=1e-300))
    _, ax = plt.subplots(figsize=(6, 4.5))
    ax.scatter(table["log2FoldChange"], y, s=4, c=np.where(significant, "crimson", "grey"), alpha=0.6)
    for gene in table.index[:n_labels]:
        ax.annotate(gene, (table.loc[gene, "log2FoldChange"], y[gene]), fontsize=7)
    ax.axhline(-np.log10(alpha), ls="--", lw=0.8, c="black")
    ax.set(xlabel="log2 fold change", ylabel="-log10 adjusted p-value",
           title=f"{title}: {int(significant.sum())} genes with padj < {alpha}")
    plt.show()


def present(markers: dict[str, list[str]], var_names: pd.Index) -> dict[str, list[str]]:
    """Marker sets restricted to genes that exist in the data; a gene is kept in its first set only."""
    seen: set[str] = set()
    out: dict[str, list[str]] = {}
    for name, genes in markers.items():
        kept = [g for g in genes if g in var_names and g not in seen]
        seen.update(kept)
        if kept:
            out[name] = kept
    return out


TLS_CELL_MARKERS = {
    'GC B cells': ['MS4A1', 'BCL6'],
    'Follicular dendritic cells': ['CR2', 'FCER2'],
    'Mature dendritic cells': ['CD83', 'LAMP3'],
    'T follicular helper cells': ['CXCL13', 'CD200', 'FBLN7', 'ICOS', 'SGPP2', 'SH2D1A', 'TIGIT', 'PDCD1'],
    'Plasma cells': ['TNFRSF17', 'JCHAIN', 'SDC1'],
    'High endothelial venules': ['CCL19', 'CCL21'],
}

LINEAGE_MARKERS = {
    'B cells (naive CD20+)': ['MS4A1', 'IL4R', 'IGHD', 'FCRL1', 'IGHM'],
    'Plasma cells': ['MZB1', 'HSP90B1', 'FNDC3B', 'PRDM1', 'IGKC', 'JCHAIN'],
    'CD4+ T cells': ['CD4', 'IL7R', 'TRBC2', 'CCR7'],
    'CD8+ T cells': ['CD8A', 'CD8B', 'GZMK', 'GZMA', 'CCL5', 'GZMB', 'GZMH'],
    'NK cells': ['GNLY', 'NKG7', 'CD247', 'FCER1G', 'TYROBP', 'KLRG1', 'FCGR3A'],
    'CD14+ monocytes': ['FCN1', 'CD14'],
    'cDC2': ['CST3', 'COTL1', 'LYZ', 'CLEC10A', 'FCER1A'],
    'pDC': ['GZMB', 'IL3RA', 'COBLL1', 'TCF4'],
}

TLS_SIGNATURES = {
    'TLS_Chem': ['CCL2', 'CCL3', 'CCL4', 'CCL5', 'CCL8', 'CCL18', 'CCL19', 'CCL21', 'CXCL9', 'CXCL10', 'CXCL11', 'CXCL13'],
    'TLS_UC': ['POU2AF1', 'LAMP3', 'CD79A', 'MS4A1'],
    'TLS_SKCM': ['PTGDS', 'RBP5', 'EIF1AY', 'CETP', 'SKAP1', 'LAT', 'CCR6', 'CD1D', 'CD79B'],
}
