"""Render every figure of the TLS homework site into docs/img and every number into docs/numbers.json.

Runs the pipeline of hw_tls_core.ipynb (tag v1) once on all cells, without the per-student SEED, and
precomputes one image per slider position. Usage (repo root): python build/make_figures.py
Inputs come from $HW_DATA_DIR (default data/): sc_main.h5ad, bulk_counts.tsv.gz, bulk_meta.tsv.
"""
import json
import logging
import os
import sys
from pathlib import Path

import anndata as ad
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from matplotlib.colors import LinearSegmentedColormap
from scipy.stats import spearmanr
from sklearn.decomposition import PCA

sys.path.insert(0, str(Path(__file__).parent))
from hw_functions import (  # noqa: E402
    LINEAGE_MARKERS, TLS_CELL_MARKERS, TLS_SIGNATURES, compute_qc_metrics, flag_low_quality, present,
    pseudobulk, run_deseq2, run_harmony, run_scrublet, same_sample_fraction, sample_means,
)

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s", stream=sys.stdout)
log = logging.getLogger("make_figures")

DATA = Path(os.environ.get("HW_DATA_DIR", "data"))
DOCS = Path("docs")
IMG = DOCS / "img"

NMADS_STEPS = (3, 5, 8)
NMADS = 5
NPCS_STEPS = (5, 10, 30, 20)  # 20 last: its graph and UMAP stay in place for the rest of the pipeline
N_PCS = 20
RES_STEPS = (0.3, 0.8, 1.5)
RESOLUTION = 0.8
ALPHA = 0.05

# Reference categorical order and inks (dataviz default palette, light mode)
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
CONDITION_COLORS = {"cystitis": "#257de0", "tumor": "#f47230"}
GREY = "#9c9c9c"
INK, INK2 = "#191919", "#666666"
SEQ = LinearSegmentedColormap.from_list("grey_blue", ["#e6e6e6", "#84b9f3", "#1757ac", "#0e3d7e"])

# Non-immune and myeloid markers for the annotation slide (PanglaoDB, https://panglaodb.se;
# urothelial uroplakins: Human Protein Atlas, https://www.proteinatlas.org)
OTHER_MARKERS = {
    "Эпителий / уротелий": ["EPCAM", "KRT8", "KRT19", "UPK1B", "UPK3A"],
    "Фибробласты": ["COL1A1", "COL1A2", "DCN", "LUM"],
    "Эндотелий": ["PECAM1", "VWF", "CDH5"],
    "Гладкие мышцы": ["ACTA2", "MYH11", "DES"],
    "Макрофаги": ["CD68", "C1QA", "C1QB"],
    "Тучные клетки": ["TPSAB1", "CPA3", "KIT"],
}

plt.rcParams.update({
    "figure.dpi": 110, "savefig.dpi": 110, "font.size": 10, "axes.titlesize": 11,
    "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": INK2,
    "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2, "axes.grid": False,
})
sc.settings.verbosity = 1

numbers: dict = {}


def save(name: str) -> None:
    IMG.mkdir(parents=True, exist_ok=True)
    plt.savefig(IMG / f"{name}.png", bbox_inches="tight", facecolor="white")
    plt.close("all")
    log.info("saved img/%s.png", name)


def dump_numbers() -> None:
    DOCS.mkdir(exist_ok=True)
    text = json.dumps(numbers, indent=1, ensure_ascii=False, default=float, allow_nan=False)
    (DOCS / "numbers.json").write_text(text)


def set_colors(adata: ad.AnnData) -> None:
    adata.obs["sample"] = adata.obs["sample"].astype("category")
    adata.obs["condition"] = adata.obs["condition"].astype("category")
    adata.uns["sample_colors"] = SERIES[: len(adata.obs["sample"].cat.categories)]
    adata.uns["condition_colors"] = [CONDITION_COLORS[c] for c in adata.obs["condition"].cat.categories]


# ---------------------------------------------------------------- 1. QC
def qc_section(adata: ad.AnnData) -> ad.AnnData:
    adata = compute_qc_metrics(adata)
    adata.obs["all cells"] = "all"
    by_sample = adata.obs.groupby("sample", observed=True)
    numbers["qc_medians"] = (by_sample[["total_counts", "n_genes_by_counts", "pct_counts_mt"]]
                             .median().round(1).to_dict(orient="index"))
    numbers["cells_per_sample"] = by_sample.size().to_dict()

    sc.pl.violin(adata, ["log1p_total_counts", "log1p_n_genes_by_counts", "pct_counts_mt"], groupby="sample",
                 stripplot=False, multi_panel=True, show=False)
    save("qc_violin")

    survivors, pooled = {}, {}
    for nmads in NMADS_STEPS:
        per_sample = flag_low_quality(adata, nmads)
        all_cells = flag_low_quality(adata, nmads, groupby="all cells")
        survivors[nmads] = (~per_sample).groupby(adata.obs["sample"], observed=True).sum().to_dict()
        pooled[nmads] = (~all_cells).groupby(adata.obs["sample"], observed=True).sum().to_dict()
        plot_mad(adata, nmads, per_sample, all_cells)
        save(f"qc_nmads_{nmads}")
    numbers["survivors_per_sample_thresholds"] = survivors
    numbers["survivors_pooled_thresholds"] = pooled
    dump_numbers()

    adata = adata[~flag_low_quality(adata, NMADS)].copy()
    doublet = run_scrublet(adata)
    numbers["doublets"] = doublet.groupby(adata.obs["sample"], observed=True).sum().astype(int).to_dict()
    adata = adata[~doublet].copy()
    numbers["cells_after_qc"] = int(adata.n_obs)
    dump_numbers()
    return adata


def plot_mad(adata: ad.AnnData, nmads: int, per_sample: pd.Series, all_cells: pd.Series) -> None:
    """Left: log total counts per sample with per-sample and pooled MAD limits. Right: % cells removed."""
    obs = adata.obs
    samples = list(obs["sample"].cat.categories)
    metric = "log1p_total_counts"
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12, 4.2), gridspec_kw={"width_ratios": [1.5, 1]})
    data = [obs.loc[obs["sample"] == s, metric].to_numpy() for s in samples]
    parts = ax.violinplot(data, showextrema=False, widths=0.8)
    for body, color in zip(parts["bodies"], SERIES):
        body.set_facecolor(color)
        body.set_alpha(0.35)
    limits = []
    for i, values in enumerate(data, start=1):
        med = np.median(values)
        mad = np.median(np.abs(values - med))
        for y in (med - nmads * mad, med + nmads * mad):
            ax.plot([i - 0.4, i + 0.4], [y, y], color=INK, lw=2)
            limits.append(y)
    values = obs[metric].to_numpy()
    med = np.median(values)
    mad = np.median(np.abs(values - med))
    for y in (med - nmads * mad, med + nmads * mad):
        ax.axhline(y, color="#ec4647", lw=1.5, ls="--")
        limits.append(y)
    ax.set_xticks(range(1, len(samples) + 1), samples)
    ax.set_ylim(min(values.min(), *limits) - 0.3, max(values.max(), *limits) + 0.3)
    ax.set(ylabel="log(1 + counts на клетку)",
           title=f"nmads = {nmads}: чёрные — пороги внутри образца, красный пунктир — общие пороги")

    removed = pd.DataFrame({
        "пороги внутри образца": per_sample.groupby(obs["sample"], observed=True).mean() * 100,
        "общие пороги на все клетки": all_cells.groupby(obs["sample"], observed=True).mean() * 100,
    }).loc[samples]
    x = np.arange(len(samples))
    bx.bar(x - 0.2, removed.iloc[:, 0], width=0.38, color=INK2, label=removed.columns[0])
    bx.bar(x + 0.2, removed.iloc[:, 1], width=0.38, color="#ec4647", label=removed.columns[1])
    bx.set_xticks(x, samples)
    bx.set(ylabel="% клеток удалено (все 4 метрики)", title="Сколько клеток теряет каждый образец")
    bx.legend(frameon=False, fontsize=9)
    fig.tight_layout()


# ---------------------------------------------------------------- 2. normalisation and PCA
def normalisation_section(adata: ad.AnnData) -> ad.AnnData:
    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=2000, batch_key="sample")
    sc.pp.pca(adata, n_comps=30, mask_var="highly_variable", random_state=0)

    raw = sc.AnnData(X=adata.layers["counts"][:, adata.var["highly_variable"].to_numpy()].copy(), obs=adata.obs)
    sc.pp.log1p(raw)  # log only, no depth normalisation
    sc.pp.pca(raw, n_comps=30, random_state=0)

    numbers["pc1_vs_depth_spearman"] = {}
    for name, pcs in (("raw", raw.obsm["X_pca"]), ("normalized", adata.obsm["X_pca"])):
        rho = spearmanr(pcs[:, 0], adata.obs["log1p_total_counts"]).statistic
        numbers["pc1_vs_depth_spearman"][name] = round(float(rho), 2)
        plot_norm(pcs, adata.obs, name, rho)
        save(f"norm_{name}")

    sc.pl.pca_variance_ratio(adata, n_pcs=30, show=False)
    plt.gca().set(title="Доля дисперсии, объяснённая каждой PC", xlabel="номер PC", ylabel="доля дисперсии")
    save("pca_elbow")
    numbers["pca_variance_ratio"] = [round(float(v), 4) for v in adata.uns["pca"]["variance_ratio"]]
    dump_numbers()
    return adata


def plot_norm(pcs: np.ndarray, obs: pd.DataFrame, name: str, rho: float) -> None:
    label = {"raw": "без нормализации (только log1p)", "normalized": "normalize_total + log1p"}[name]
    depth = obs["log1p_total_counts"].to_numpy()
    order = np.random.default_rng(0).permutation(len(depth))
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(11, 4.3))
    points = ax.scatter(pcs[order, 0], pcs[order, 1], c=depth[order], cmap=SEQ, s=2, rasterized=True)
    fig.colorbar(points, ax=ax, label="log(1 + counts на клетку)")
    ax.set(xlabel="PC1", ylabel="PC2", title=f"PCA, {label}")
    bx.scatter(depth[order], pcs[order, 0], s=2, color=SERIES[0], alpha=0.3, rasterized=True)
    bx.set(xlabel="log(1 + counts на клетку)", ylabel="PC1", title=f"PC1 против глубины: Spearman ρ = {rho:.2f}")
    fig.tight_layout()


# ---------------------------------------------------------------- 3. Harmony, N_PCS, Leiden
def integration_section(adata: ad.AnnData) -> ad.AnnData:
    adata.obsm["X_pca_harmony"] = run_harmony(adata)

    sc.pp.neighbors(adata, use_rep="X_pca", n_pcs=N_PCS)
    sc.tl.umap(adata, random_state=0)
    adata.obsm["X_umap_raw"] = adata.obsm["X_umap"].copy()

    numbers["mixing"] = {
        "without_harmony": round(same_sample_fraction(adata, "X_pca", N_PCS), 3),
        "with_harmony": round(same_sample_fraction(adata, "X_pca_harmony", N_PCS), 3),
        "perfectly_mixed": round(float((adata.obs["sample"].value_counts(normalize=True) ** 2).sum()), 3),
    }

    numbers["n_clusters_by_npcs"] = {}
    for n_pcs in NPCS_STEPS:
        sc.pp.neighbors(adata, use_rep="X_pca_harmony", n_pcs=n_pcs)
        sc.tl.umap(adata, random_state=0)
        key = f"leiden_npcs_{n_pcs}"
        leiden(adata, RESOLUTION, key)
        n = adata.obs[key].nunique()
        numbers["n_clusters_by_npcs"][n_pcs] = int(n)
        sc.pl.umap(adata, color=key, legend_loc="on data", legend_fontsize=7, show=False,
                   title=f"{n_pcs} PC → {n} кластеров (Leiden, resolution {RESOLUTION})")
        save(f"umap_npcs_{n_pcs}")

    for name, basis in (("off", "X_umap_raw"), ("on", "X_umap")):
        axes = sc.pl.embedding(adata, basis=basis, color=["sample", "condition"], show=False, wspace=0.3,
                               title=[f"Образец, Harmony {'выкл' if name == 'off' else 'вкл'}", "Опухоль / цистит"])
        for ax in axes:
            ax.set(xlabel="UMAP1", ylabel="UMAP2")
        save(f"harmony_{name}")

    numbers["n_clusters_by_resolution"] = {}
    for res in RES_STEPS:
        key = f"leiden_{res}"
        leiden(adata, res, key)
        n = adata.obs[key].nunique()
        numbers["n_clusters_by_resolution"][res] = int(n)
        plot_clusters(adata, key, res, n)
        save(f"leiden_{res}")
    adata.obs["cluster"] = adata.obs[f"leiden_{RESOLUTION}"].astype("category")
    numbers["cluster_by_sample"] = pd.crosstab(adata.obs["cluster"], adata.obs["sample"]).to_dict(orient="index")
    dump_numbers()
    return adata


def leiden(adata: ad.AnnData, res: float, key: str) -> None:
    sc.tl.leiden(adata, resolution=res, key_added=key, flavor="igraph", n_iterations=2, directed=False,
                 random_state=0)


def plot_clusters(adata: ad.AnnData, key: str, res: float, n: int) -> None:
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(13, 5.5), gridspec_kw={"width_ratios": [1.2, 1]})
    sc.pl.umap(adata, color=key, legend_loc="on data", legend_fontsize=7, ax=ax, show=False,
               title=f"resolution {res}: {n} кластеров")
    share = pd.crosstab(adata.obs[key], adata.obs["sample"], normalize="index")
    image = bx.imshow(share.to_numpy(), cmap=SEQ, vmin=0, vmax=1, aspect="auto")
    bx.set_xticks(range(share.shape[1]), share.columns)
    bx.set_yticks(range(share.shape[0]), share.index)
    bx.set(xlabel="образец", ylabel="кластер", title="Доля клеток кластера из каждого образца")
    fig.colorbar(image, ax=bx, fraction=0.04)
    fig.tight_layout()


# ---------------------------------------------------------------- 4. annotation and TLS cell types
def annotation_section(adata: ad.AnnData) -> None:
    sc.tl.rank_genes_groups(adata, "cluster", method="wilcoxon")
    top = pd.DataFrame(adata.uns["rank_genes_groups"]["names"]).head(5)
    numbers["top_markers"] = {c: top[c].tolist() for c in top.columns}

    for name, markers in (
        ("dotplot_lineage", LINEAGE_MARKERS),
        ("dotplot_other", OTHER_MARKERS),
        ("dotplot_tls", TLS_CELL_MARKERS),
    ):
        sc.pl.dotplot(adata, present(markers, adata.var_names), groupby="cluster", standard_scale="var",
                      show=False)  # title lives on the page: scanpy draws it over the group brackets
        save(name)

    genes = [g for g in ("MS4A1", "BCL6", "CR2", "FCER2", "CXCL13", "CCL21", "CCL19", "LAMP3", "JCHAIN")
             if g in adata.var_names]
    sc.pl.umap(adata, color=genes, cmap=SEQ, ncols=3, show=False, vmax="p99")
    save("umap_tls_genes")
    dump_numbers()


# ---------------------------------------------------------------- 5. tumour vs cystitis
def tumour_vs_cystitis_section(adata: ad.AnnData) -> pd.DataFrame:
    columns = []
    for name, genes in present(TLS_CELL_MARKERS, adata.var_names).items():
        column = f"score: {name}"
        sc.tl.score_genes(adata, genes, score_name=column, random_state=0)
        columns.append(column)
    means = sample_means(adata, columns)
    numbers["score_means"] = means.round(4).to_dict(orient="index")
    plot_scores(means, columns)
    save("tls_scores")

    pb = pseudobulk(adata)
    sample_meta = adata.obs.groupby("sample", observed=True)["condition"].first().astype(str).to_frame()
    res_sc = run_deseq2(pb, sample_meta, factor="condition", test="tumor", reference="cystitis")

    sc.tl.rank_genes_groups(adata, "condition", groups=["tumor"], reference="cystitis", method="wilcoxon",
                            key_added="naive")
    naive = sc.get.rank_genes_groups_df(adata, group="tumor", key="naive").set_index("names")
    naive = naive.rename(columns={"logfoldchanges": "log2FoldChange", "pvals_adj": "padj"})
    numbers["de"] = {
        "pseudobulk_samples": int(pb.shape[1]), "naive_cells": int(adata.n_obs),
        "pseudobulk_significant": int((res_sc["padj"] < ALPHA).sum()),
        "naive_significant": int((naive["padj"] < ALPHA).sum()),
        "pseudobulk_top10": res_sc.head(10)[["log2FoldChange", "padj"]].round(4).to_dict(orient="index"),
    }
    volcano_png(res_sc, f"Pseudobulk + DESeq2 ({pb.shape[1]} образцов)", "volcano_pseudobulk")
    volcano_png(naive.sort_values("padj"), f"Wilcoxon по клеткам ({adata.n_obs} клеток)", "volcano_naive")
    dump_numbers()
    return res_sc


def plot_scores(means: pd.DataFrame, columns: list[str]) -> None:
    fig, axes = plt.subplots(1, len(columns), figsize=(2.3 * len(columns), 3.6), sharey=False)
    for ax, column in zip(np.atleast_1d(axes), columns):
        for x, condition in enumerate(("cystitis", "tumor")):
            group = means[means["condition"] == condition]
            jitter = np.linspace(-0.12, 0.12, len(group))
            ax.scatter(x + jitter, group[column], s=40, color=CONDITION_COLORS[condition], zorder=3,
                       edgecolor="white", linewidth=1)
            for xi, (sample, y) in zip(x + jitter, group[column].items()):
                ax.annotate(sample, (xi, y), xytext=(5, 0), textcoords="offset points", fontsize=7, color=INK2,
                            va="center")
            ax.plot([x - 0.25, x + 0.25], [group[column].mean()] * 2, color=INK, lw=1.5)
        ax.set_xticks([0, 1], ["цистит", "опухоль"])
        ax.set_xlim(-0.6, 1.6)
        ax.set_title(column.removeprefix("score: "), fontsize=9)
    np.atleast_1d(axes)[0].set_ylabel("средний скор образца")
    fig.suptitle("Скоры TLS-типов клеток: точка = образец, линия = среднее группы", y=1.03)
    fig.tight_layout()


def volcano_png(res: pd.DataFrame, title: str, name: str, n_labels: int = 10) -> None:
    table = res.dropna(subset=["padj"])
    significant = table["padj"] < ALPHA
    y = -np.log10(table["padj"].clip(lower=1e-300))
    fig, ax = plt.subplots(figsize=(6.5, 4.8))
    ax.scatter(table["log2FoldChange"], y, s=4, c=np.where(significant, "#ec4647", GREY), alpha=0.6,
               rasterized=True)
    for gene in table.index[:n_labels]:
        ax.annotate(gene, (table.loc[gene, "log2FoldChange"], y[gene]), fontsize=7, color=INK)
    ax.axhline(-np.log10(ALPHA), ls="--", lw=0.8, c=INK)
    ax.set(xlabel="log2 fold change (> 0 — выше в опухолях / в TLS-rich)", ylabel="-log10 adjusted p-value",
           title=f"{title}: {int(significant.sum())} генов с padj < {ALPHA}")
    fig.tight_layout()
    save(name)


# ---------------------------------------------------------------- 6. bulk PDAC and comparison
def bulk_section(adata: ad.AnnData, res_sc: pd.DataFrame) -> None:
    counts = pd.read_csv(DATA / "bulk_counts.tsv.gz", sep="\t", index_col=0)
    meta = pd.read_csv(DATA / "bulk_meta.tsv", sep="\t", index_col="sample")
    numbers["bulk_meta"] = meta.to_dict(orient="index")
    plot_bulk_qc(counts, meta)
    save("bulk_qc")

    res_bulk = run_deseq2(counts, meta, factor="tls", test="rich", reference="poor")
    volcano_png(res_bulk, "Bulk PDAC: TLS-rich против TLS-poor", "volcano_bulk")
    up = res_bulk[(res_bulk["padj"] < ALPHA) & (res_bulk["log2FoldChange"] > 0)]
    numbers["bulk"] = {
        "up_in_rich": int(len(up)),
        "down_in_rich": int((res_bulk["padj"] < ALPHA).sum()) - len(up),
        "top_up": up.head(15)[["baseMean", "log2FoldChange", "padj"]].round(3).to_dict(orient="index"),
    }
    top_genes = [g for g in up.index if g in adata.var_names][:15]
    if top_genes:
        sc.pl.dotplot(adata, top_genes, groupby="cluster", standard_scale="var", show=False)
        save("bulk_dotplot")

    sig_bulk = set(res_bulk.index[res_bulk["padj"] < ALPHA])
    sig_sc = set(res_sc.index[res_sc["padj"] < ALPHA])
    overlap = sig_bulk & sig_sc
    same = sum(np.sign(res_bulk.loc[g, "log2FoldChange"]) == np.sign(res_sc.loc[g, "log2FoldChange"])
               for g in overlap)
    common = res_bulk.index.intersection(res_sc.index)
    rho = spearmanr(res_bulk.loc[common, "log2FoldChange"], res_sc.loc[common, "log2FoldChange"]).statistic
    numbers["comparison"] = {"sig_bulk": len(sig_bulk), "sig_sc": len(sig_sc), "overlap": len(overlap),
                             "overlap_same_direction": int(same), "common_genes": len(common),
                             "spearman_log2fc": round(float(rho), 3)}
    plot_comparison(res_bulk.loc[common, "log2FoldChange"], res_sc.loc[common, "log2FoldChange"], rho)
    save("compare_scatter")

    rows = {}
    for name, genes in {**TLS_CELL_MARKERS, **TLS_SIGNATURES}.items():
        in_bulk = [g for g in genes if g in res_bulk.index]
        in_sc = [g for g in genes if g in res_sc.index]
        rows[name] = {
            "genes": len(genes),
            "bulk_up_significant": int(((res_bulk.loc[in_bulk, "padj"] < ALPHA)
                                        & (res_bulk.loc[in_bulk, "log2FoldChange"] > 0)).sum()),
            "bulk_median_log2fc": round(float(res_bulk.loc[in_bulk, "log2FoldChange"].median()), 2),
            "sc_median_log2fc": round(float(res_sc.loc[in_sc, "log2FoldChange"].median()), 2),
        }
    numbers["reference_sets"] = rows
    dump_numbers()


def plot_bulk_qc(counts: pd.DataFrame, meta: pd.DataFrame) -> None:
    colors = {"rich": "#ec4647", "poor": GREY}
    library = (counts.sum() / 1e6).sort_values()
    log_cpm = np.log2(counts / counts.sum() * 1e6 + 1)
    variable = log_cpm.var(axis=1).nlargest(2000).index
    centered = log_cpm.loc[variable].T - log_cpm.loc[variable].mean(axis=1)
    pcs = PCA(n_components=2, random_state=0).fit_transform(centered)
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(11, 3.8))
    ax.bar(range(len(library)), library, color=[colors[meta.loc[s, "tls"]] for s in library.index])
    ax.set(xlabel="образцы, по возрастанию", ylabel="млн counts", title="Размер библиотеки")
    for tls, color in colors.items():
        mask = (meta.loc[counts.columns, "tls"] == tls).to_numpy()
        bx.scatter(pcs[mask, 0], pcs[mask, 1], s=40, color=color, label=f"TLS-{tls}", edgecolor="white")
    bx.set(xlabel="PC1", ylabel="PC2", title="PCA образцов (2 000 самых вариабельных генов)")
    bx.legend(frameon=False)
    fig.tight_layout()


def plot_comparison(bulk_lfc: pd.Series, sc_lfc: pd.Series, rho: float) -> None:
    fig, ax = plt.subplots(figsize=(5.5, 5))
    ax.scatter(bulk_lfc, sc_lfc, s=3, color=SERIES[0], alpha=0.3, rasterized=True)
    ax.axhline(0, color=GREY, lw=0.8)
    ax.axvline(0, color=GREY, lw=0.8)
    ax.set(xlabel="bulk PDAC: log2FC TLS-rich vs poor", ylabel="single-cell: log2FC опухоль vs цистит",
           title=f"{len(bulk_lfc)} общих генов, Spearman ρ = {rho:.2f}")
    fig.tight_layout()


def main() -> None:
    log.info("START")
    adata = sc.read_h5ad(DATA / "sc_main.h5ad")
    if os.environ.get("HW_SMOKE"):  # fast end-to-end check of the code: 400 cells per sample
        keep = adata.obs.groupby("sample", observed=True).head(400).index
        adata = adata[keep].copy()
    set_colors(adata)
    log.info("loaded %s", adata.shape)
    adata = qc_section(adata)
    log.info("QC done: %d cells", adata.n_obs)
    adata = normalisation_section(adata)
    log.info("normalisation done")
    adata = integration_section(adata)
    log.info("integration done")
    annotation_section(adata)
    log.info("annotation done")
    res_sc = tumour_vs_cystitis_section(adata)
    log.info("tumour vs cystitis done")
    bulk_section(adata, res_sc)
    log.info("DONE")


if __name__ == "__main__":
    main()
