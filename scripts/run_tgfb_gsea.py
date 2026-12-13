#!/usr/bin/env python3
"""Continuous-score preranked GSEA for the TGF-beta score in TCGA-CESC RT+ tumors (Figure 4).

Genes (MSigDB Hallmark + Reactome universe) are ranked by their Spearman correlation with the locked TGF-beta score
(rank metric = rho x -log10 p); preranked GSEA (gseapy, 1,000 permutations, gene sets of 10-500 genes, seed 42) is run against the MSigDB
Hallmark and Reactome collections (version 2023.2.Hs). Self-pathway sets are removed later (scripts/reanalysis_tier2.py, step 3).

Input : results/master_table.csv; cBioPortal RNA-seq v2 mRNA median z-scores (fetched and cached in data/)
Output: results/gsea/correlation_z_TGFB_rtplus.csv, results/gsea/gsea_prerank_corr_z_tgfb_rtplus.csv
"""
from __future__ import annotations

import warnings
from pathlib import Path

import gseapy as gp
import numpy as np
import pandas as pd
import requests
from scipy import stats

warnings.filterwarnings("ignore")

BASE = Path(__file__).resolve().parent.parent
DATA = BASE / "data"
RESULTS = BASE / "results" / "gsea"

TCGA_STUDY = "cesc_tcga_pan_can_atlas_2018"
EXPR_PROFILE = f"{TCGA_STUDY}_rna_seq_v2_mrna_median_Zscores"
SAMPLE_LIST = f"{TCGA_STUDY}_rna_seq_v2_mrna"
API = "https://www.cbioportal.org/api"
SCORE = "z_TGFB"


def api_post(path: str, payload: dict) -> list:
    r = requests.post(f"{API}{path}", json=payload, timeout=300)
    r.raise_for_status()
    return r.json()


def load_gene_universe() -> list[str]:
    """MSigDB Hallmark + Reactome genes (focused universe for the correlation ranking)."""
    cache = DATA / "msigdb_gene_universe_hr.txt"
    if cache.exists():
        return cache.read_text().splitlines()
    msig = gp.Msigdb()
    genes: set[str] = set()
    for cat in ("h.all", "c2.cp.reactome"):
        for gs in (msig.get_gmt(category=cat, dbver="2023.2.Hs") or {}).values():
            genes.update(gs)
    symbols = sorted(genes)
    cache.parent.mkdir(parents=True, exist_ok=True)
    cache.write_text("\n".join(symbols))
    return symbols


def fetch_expression_matrix(gene_symbols: list[str], cache: Path) -> pd.DataFrame:
    if cache.exists():
        return pd.read_parquet(cache)
    genes = api_post("/genes/fetch?geneIdType=HUGO_GENE_SYMBOL&projection=SUMMARY", gene_symbols)
    gene_map = {g["hugoGeneSymbol"]: g["entrezGeneId"] for g in genes}
    entrez = [gene_map[g] for g in gene_symbols if g in gene_map]
    rev = {v: k for k, v in gene_map.items()}
    records: list[dict] = []
    for i in range(0, len(entrez), 50):
        records.extend(api_post(f"/molecular-profiles/{EXPR_PROFILE}/molecular-data/fetch",
                                {"entrezGeneIds": entrez[i:i + 50], "sampleListId": SAMPLE_LIST}))
    mat = pd.DataFrame(records).pivot_table(index="entrezGeneId", columns="sampleId", values="value", aggfunc="mean")
    mat.index = [rev.get(int(i), str(i)) for i in mat.index]
    mat = mat.loc[mat.index.drop_duplicates(keep="first")].apply(pd.to_numeric, errors="coerce")
    cache.parent.mkdir(parents=True, exist_ok=True)
    mat.to_parquet(cache)
    return mat


def load_rt_cohort() -> pd.DataFrame:
    master = pd.read_csv(BASE / "results" / "master_table.csv")
    rt = master[master["rt_yes"]].copy()
    return rt.dropna(subset=[SCORE, "pfs_months"])


def run_prerank_gsea(corr_df: pd.DataFrame) -> pd.DataFrame:
    rnk = corr_df.set_index("gene")["rank_metric"].sort_values(ascending=False)
    rnk = rnk[~rnk.index.duplicated(keep="first")].dropna()
    msig = gp.Msigdb()
    gmt_h = msig.get_gmt(category="h.all", dbver="2023.2.Hs") or {}
    gmt_r = msig.get_gmt(category="c2.cp.reactome", dbver="2023.2.Hs") or {}
    gmt_path = DATA / "gene_sets_hallmark_reactome.gmt"
    with gmt_path.open("w") as fh:
        for name, genes in {**gmt_h, **gmt_r}.items():
            fh.write(f"{name}\tna\t" + "\t".join(genes) + "\n")
    pre = gp.prerank(rnk=rnk, gene_sets=str(gmt_path), organism="Human", min_size=10, max_size=500,
                     permutation_num=1000, seed=42, outdir=None, verbose=False)
    gsea = pre.res2d.copy()
    gsea["collection"] = "Hallmark+Reactome"
    gsea["FDR q-val"] = pd.to_numeric(gsea["FDR q-val"], errors="coerce")
    gsea["NES"] = pd.to_numeric(gsea["NES"], errors="coerce")
    return gsea.sort_values("FDR q-val")


def main():
    RESULTS.mkdir(parents=True, exist_ok=True)
    expr = fetch_expression_matrix(load_gene_universe(), DATA / "cesc_expr_hallmark_reactome.parquet")
    meta = load_rt_cohort()
    samples = [s for s in meta["sampleId"] if s in expr.columns]
    meta = meta.set_index("sampleId").loc[samples]
    score = meta[SCORE]
    rows = []
    for gene in expr.index:
        y = expr.loc[gene, samples].astype(float)
        mask = y.notna() & score.notna()
        if mask.sum() < 20:
            continue
        r, p = stats.spearmanr(y[mask], score[mask])
        rows.append({"gene": gene, "logFC": r, "pvalue": p, "neglog10p": -np.log10(max(p, 1e-300)), "rank_metric": r * (-np.log10(max(p, 1e-300)))})
    corr_df = pd.DataFrame(rows).sort_values("rank_metric", ascending=False)
    corr_df.to_csv(RESULTS / f"correlation_{SCORE}_rtplus.csv", index=False)
    run_prerank_gsea(corr_df).to_csv(RESULTS / "gsea_prerank_corr_z_tgfb_rtplus.csv", index=False)
    print(f"n={len(samples)} RT+ tumors; wrote {RESULTS}")


if __name__ == "__main__":
    main()
