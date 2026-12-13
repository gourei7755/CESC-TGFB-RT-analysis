#!/usr/bin/env python3
"""GSE208653 single-cell preprocessing and per-cell pathway scores.

Quality control (250-7,000 detected genes, < 20% mitochondrial reads), normalization, Harmony integration across the three treatment-naive
cervical cancers (SCC_4, SCC_5, ADC_6), Leiden clustering (resolution 1.0), compartment annotation by canonical lineage markers and per-cell
scores (scanpy score_genes on log-normalized counts) of the Hallmark TGF-beta signaling set (path_TGFB) and the Hallmark EMT set (path_EMT).

Input : data/geo_screen/GSE208653/*.{matrix.mtx,barcodes.tsv,features.tsv}.gz (GEO GSE208653, GSM6360686-88)
Output: results/refinement/gse208653_cell_obs.csv (one row per cell: sample, histology, leiden, cell_type, path_TGFB, path_EMT)
"""

from __future__ import annotations

import warnings
from pathlib import Path

import gseapy as gp
import numpy as np
import pandas as pd
import scanpy as sc

warnings.filterwarnings("ignore")
sc.settings.verbosity = 1

BASE = Path(__file__).resolve().parent.parent
SC_DIR = BASE / "data" / "geo_screen" / "GSE208653"
RESULTS = BASE / "results" / "refinement"

SAMPLES = {
    "GSM6360686_SCC_4.": "SCC_4",
    "GSM6360687_SCC_5.": "SCC_5",
    "GSM6360688_ADC_6.": "ADC_6",
}

MSIGDB_SETS = [
    "HALLMARK_TGF_BETA_SIGNALING",
    "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
]
SHORT = {
    "HALLMARK_TGF_BETA_SIGNALING": "TGFB",
    "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION": "EMT",
}

# Canonical lineage markers for coarse compartment annotation.
MARKERS = {
    "Epithelial": ["EPCAM", "KRT5", "KRT14", "KRT17", "KRT19", "SFN", "CDH1"],
    "Fibroblast/CAF": ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "PDGFRB", "ACTA2", "FAP"],
    "Endothelial": ["PECAM1", "VWF", "CLDN5", "CDH5"],
    "T/NK": ["CD3D", "CD3E", "CD8A", "CD2", "NKG7", "GNLY"],
    "B/Plasma": ["CD79A", "MS4A1", "MZB1", "IGHG1"],
    "Myeloid": ["LYZ", "CD68", "CD14", "AIF1", "C1QA", "C1QB"],
    "Mast": ["TPSAB1", "TPSB2", "MS4A2", "CPA3"],
}


def load_gene_sets() -> dict[str, list[str]]:
    msig = gp.Msigdb()
    gmt_h = msig.get_gmt(category="h.all", dbver="2023.2.Hs") or {}
    gmt_r = msig.get_gmt(category="c2.cp.reactome", dbver="2023.2.Hs") or {}
    pool = {**gmt_h, **gmt_r}
    return {name: list(pool[name]) for name in MSIGDB_SETS if name in pool}


def load_and_qc() -> sc.AnnData:
    adatas = []
    for prefix, label in SAMPLES.items():
        a = sc.read_10x_mtx(SC_DIR, var_names="gene_symbols", prefix=prefix, cache=False)
        a.var_names_make_unique()
        a.obs["sample"] = label
        a.obs["histology"] = "SCC" if label.startswith("SCC") else "ADC"
        adatas.append(a)
    adata = sc.concat(adatas, join="outer", label="batch", index_unique="-")
    adata.obs_names_make_unique()

    adata.var["mt"] = adata.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True, percent_top=None)
    # standard QC thresholds for 10x tumor tissue
    adata = adata[
        (adata.obs["n_genes_by_counts"] >= 250)
        & (adata.obs["n_genes_by_counts"] <= 7000)
        & (adata.obs["pct_counts_mt"] < 20)
    ].copy()
    sc.pp.filter_genes(adata, min_cells=3)
    return adata


def cluster(adata: sc.AnnData) -> sc.AnnData:
    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    adata.raw = adata
    sc.pp.highly_variable_genes(adata, n_top_genes=2000, flavor="seurat")
    adata_hvg = adata[:, adata.var["highly_variable"]].copy()
    sc.pp.scale(adata_hvg, max_value=10)
    sc.tl.pca(adata_hvg, n_comps=30)
    # light batch handling across 3 samples via harmony if available, else raw PCA
    try:
        sc.external.pp.harmony_integrate(adata_hvg, "sample")
        rep = "X_pca_harmony"
    except Exception:
        rep = "X_pca"
    sc.pp.neighbors(adata_hvg, n_neighbors=15, use_rep=rep)
    sc.tl.leiden(adata_hvg, resolution=1.0, key_added="leiden")
    sc.tl.umap(adata_hvg)
    adata.obs["leiden"] = adata_hvg.obs["leiden"]
    adata.obsm["X_umap"] = adata_hvg.obsm["X_umap"]
    return adata


def annotate(adata: sc.AnnData) -> sc.AnnData:
    """Assign each leiden cluster to the compartment with the highest mean marker score."""
    for ct, genes in MARKERS.items():
        present = [g for g in genes if g in adata.raw.var_names]
        sc.tl.score_genes(adata, present, score_name=f"m_{ct}", use_raw=True)
    score_cols = [f"m_{ct}" for ct in MARKERS]
    cluster_means = adata.obs.groupby("leiden")[score_cols].mean()
    cluster_label = cluster_means.idxmax(axis=1).str.replace("m_", "", regex=False)
    adata.obs["cell_type"] = adata.obs["leiden"].map(cluster_label).astype("category")
    return adata


def score_pathways(adata: sc.AnnData, gene_sets: dict[str, list[str]]) -> sc.AnnData:
    for name, genes in gene_sets.items():
        present = [g for g in genes if g in adata.raw.var_names]
        if len(present) >= 3:
            sc.tl.score_genes(adata, present, score_name=f"path_{SHORT[name]}", use_raw=True)
    return adata


def summarize(adata: sc.AnnData) -> pd.DataFrame:
    """Mean per-cell score by compartment (all samples)."""
    return adata.obs.groupby("cell_type", observed=True)[["path_TGFB", "path_EMT"]].mean()


def main():
    RESULTS.mkdir(parents=True, exist_ok=True)
    adata = load_and_qc()
    print(f"cells after QC: {adata.n_obs}, genes: {adata.n_vars}")
    adata = cluster(adata)
    adata = annotate(adata)
    print(adata.obs["cell_type"].value_counts().to_string())
    adata = score_pathways(adata, load_gene_sets())
    print(summarize(adata).round(3).to_string())
    adata.obs[["sample", "histology", "leiden", "cell_type"] + [c for c in adata.obs.columns if c.startswith("path_")]].to_csv(RESULTS / "gse208653_cell_obs.csv")
    print(f"Saved to {RESULTS}")


if __name__ == "__main__":
    main()
