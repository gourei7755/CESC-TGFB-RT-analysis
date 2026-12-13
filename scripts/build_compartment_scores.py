#!/usr/bin/env python3
"""Rebuild compartment abundance + response scores → results/rtplus_compartment_scores.csv

Outcome-blind signature derivation from GSE208653 scRNA; score into TCGA bulk.
Fixed parameters — do NOT tune for significance.

Inputs (gate):
1. data/cesc_expr_full.parquet — full-genome bulk (genes×samples)
2. data/geo_screen/GSE208653/gse208653_aligned.h5ad — scRNA with compartment/histology
3. results/master_table.csv

Fixed parameters — do NOT tune for significance. Outcome-blind DE on SCC scRNA only.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parent.parent
OUT = BASE / "results"
RIGOR = OUT / "rigor"
SEED = 42

# ── CONFIG (edit paths only; do not change thresholds/markers) ─────────────
CONFIG = {
    "EXPR_FULL": BASE / "data" / "cesc_expr_full.parquet",
    # alternate names to probe (still must be FULL genome, not hallmark subset)
    "EXPR_FULL_ALTS": [
        BASE / "data" / "cesc_expr_hallmark_reactome.parquet",  # NOT acceptable if subset-only
        BASE / "data" / "cesc_expr_full.csv",
    ],
    "SC_H5AD": BASE / "data" / "geo_screen" / "GSE208653" / "gse208653_aligned.h5ad",
    "SC_H5AD_ALTS": [
        BASE / "data" / "geo_screen" / "GSE208653" / "gse208653_aligned.h5ad",
        BASE / "data" / "gse208653_aligned.h5ad",
    ],
    "MASTER": OUT / "master_table.csv",
    "COMPART_OUT": OUT / "rtplus_compartment_scores.csv",
    "SIG_JSON": RIGOR / "compartment_signatures.json",
    "COL_SAMPLE": "sampleId",
    "COL_PID": "patientId",
    "COL_RT": "rt",
    "COL_TGFB": "z_TGFB",
    # scRNA obs columns (adjust if h5ad uses different names — still no outcome contact)
    "OBS_COMPARTMENT": "cell_type",
    "OBS_SAMPLE": "sample",
    "OBS_HISTOLOGY": "histology",
    "OBS_TGFB": "path_TGFB",  # reuse if present; else compute ssGSEA
}

# Fixed abundance markers — do not add/remove
ABUND_MARKERS = {
    "Endothelial": ["PECAM1", "VWF", "CDH5", "CLDN5", "FLT1", "KDR", "ENG", "EGFL7"],
    "CAF": ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "PDGFRB", "FAP", "THY1"],
    "Epithelial": ["EPCAM", "KRT5", "KRT14", "KRT17", "CDH1", "SFN", "KRT19"],
}

# Fixed response DE parameters — do not tune
RESP_PARAMS = {
    "histology_keep": "SCC",
    "tertile": True,
    "logfc_min": 0.25,
    "adj_p_max": 0.05,
    "top_n": 50,
    "rank_method": "wilcoxon",
    "compartments": {
        "Endothelial": ["Endothelial", "Endo", "endothelial"],
        "CAF": ["Fibroblast/CAF", "Fibroblast", "CAF", "caf"],
        "Epithelial": ["Epithelial", "Epi", "epithelial"],
    },
}


def zscore(s: pd.Series) -> pd.Series:
    s = pd.to_numeric(s, errors="coerce")
    sd = s.std(ddof=0)
    return (s - s.mean()) / sd if sd and np.isfinite(sd) else s * 0.0


def gate() -> tuple[Path | None, Path | None, bool]:
    """Return (expr_path, h5ad_path, ok). Print presence of all three inputs."""
    print("=== Step 0 input gate ===")
    master_ok = Path(CONFIG["MASTER"]).exists()
    print(f"MASTER: {CONFIG['MASTER']} → {'OK' if master_ok else 'MISSING'}")

    expr = Path(CONFIG["EXPR_FULL"])
    expr_ok = expr.exists()
    print(f"EXPR_FULL: {expr} → {'OK' if expr_ok else 'MISSING'}")
    if not expr_ok:
        for alt in CONFIG["EXPR_FULL_ALTS"]:
            print(f"  alt probe: {alt} → {'exists' if alt.exists() else 'absent'}")
        # existing subsets (explicitly NOT acceptable)
        for sub in ["cesc_expr_stromal_genes.parquet", "cesc_expr_emt_genes.parquet",
                    "cesc_expr_ftbrs_genes.parquet", "cesc_expr_hallmark_reactome.parquet"]:
            p = BASE / "data" / sub
            print(f"  subset (forbidden as EXPR_FULL): {p} → {'exists' if p.exists() else 'absent'}")

    h5ad = Path(CONFIG["SC_H5AD"])
    h5ad_ok = h5ad.exists()
    if not h5ad_ok:
        for alt in CONFIG["SC_H5AD_ALTS"]:
            if alt.exists():
                h5ad, h5ad_ok = alt, True
                break
    print(f"SC_H5AD: {h5ad} → {'OK' if h5ad_ok else 'MISSING'}")
    cell_obs = OUT / "refinement" / "gse208653_cell_obs.csv"
    print(f"  derived cell_obs (NOT a substitute for DE): {cell_obs} → {'exists' if cell_obs.exists() else 'absent'}")

    ok = master_ok and expr_ok and h5ad_ok
    if not ok:
        todos = []
        if not expr_ok:
            todos.append(
                "TODO『需全基因矩阵』: place genes×samples matrix at "
                f"{CONFIG['EXPR_FULL']} (log2(TPM+1) or cBio z-scores full genome). "
                "Do NOT use hallmark/stromal/emt subset parquets."
            )
        if not h5ad_ok:
            todos.append(
                "TODO『需 GSE208653 h5ad』: place aligned AnnData at "
                f"{CONFIG['SC_H5AD']} (with compartment + histology obs). "
                "cell_obs CSV alone cannot run rank_genes_groups."
            )
        if not master_ok:
            todos.append(f"TODO: missing {CONFIG['MASTER']}")
        RIGOR.mkdir(parents=True, exist_ok=True)
        (RIGOR / "compartment_build_TODO.md").write_text(
            "# Compartment score rebuild — STOPPED at Step 0\n\n"
            + "\n".join(f"- {t}" for t in todos)
            + "\n\nHard rule: no substitute matrices; no parameter tuning for significance.\n",
            encoding="utf-8",
        )
        for t in todos:
            print(t)
        print("STOP — Step 0 gate failed. See results/rigor/compartment_build_TODO.md")
    return (expr if expr_ok else None, h5ad if h5ad_ok else None, ok)


def load_expr(path: Path) -> pd.DataFrame:
    if path.suffix in {".parquet", ".pq"}:
        df = pd.read_parquet(path)
    else:
        df = pd.read_csv(path, index_col=0)
    if "__index_level_0__" in df.columns:
        df = df.set_index("__index_level_0__")
    # genes on rows
    if df.shape[0] < df.shape[1] and df.shape[0] < 500:
        # likely samples×genes — transpose if looks like samples as index
        pass
    df.index = [str(g).upper() for g in df.index]
    return df.apply(pd.to_numeric, errors="coerce")


def score_abundance(expr: pd.DataFrame, samples: list[str]) -> pd.DataFrame:
    rows = {}
    used = {}
    for name, genes in ABUND_MARKERS.items():
        present = [g for g in genes if g in expr.index]
        used[name] = {"n_present": len(present), "n_listed": len(genes), "genes": present}
        if not present:
            rows[name] = pd.Series(np.nan, index=samples)
        else:
            mat = expr.loc[present, samples]
            rows[name] = mat.apply(zscore, axis=1).mean(axis=0)
    out = pd.DataFrame({
        "Endo_abundance": rows["Endothelial"],
        "CAF_abundance": rows["CAF"],
        "Epithelial_abundance": rows["Epithelial"],
    })
    print("Abundance genes used:", json.dumps(used, indent=2))
    return out, used


def derive_response_signatures(adata) -> dict:
    """SCC-only, within-compartment tertile high vs low TGF-β → top50 DE."""
    import scanpy as sc
    import gseapy as gp

    obs_c = CONFIG["OBS_COMPARTMENT"]
    obs_h = CONFIG["OBS_HISTOLOGY"]
    obs_tgfb = CONFIG["OBS_TGFB"]

    # histology filter
    if obs_h not in adata.obs.columns:
        raise RuntimeError(f"h5ad missing obs['{obs_h}']")
    ad = adata[adata.obs[obs_h].astype(str).str.upper().str.startswith("SCC")].copy()
    print(f"SCC cells for signature derivation: {ad.n_obs} (ADC excluded)")

    # per-cell TGF-β
    if obs_tgfb in ad.obs.columns:
        print(f"Reusing existing per-cell score: {obs_tgfb}")
    else:
        print("Computing per-cell HALLMARK_TGF_BETA_SIGNALING (score_genes fallback)")
        # Prefer MSigDB gene list via gseapy
        lib = gp.get_library(name="MSigDB_Hallmark_2020", organism="Human")
        key = next(k for k in lib if "TGF" in k.upper() and "BETA" in k.upper())
        sc.tl.score_genes(ad, gene_list=lib[key], score_name=obs_tgfb, use_raw=False)

    signatures = {"params": RESP_PARAMS, "sets": {}, "note": "SCC-only; outcome-blind"}
    hallmark = None
    try:
        lib = gp.get_library(name="MSigDB_Hallmark_2020", organism="Human")
        key = next(k for k in lib if "TGF" in k.upper() and "BETA" in k.upper())
        hallmark = set(g.upper() for g in lib[key])
    except Exception:
        hallmark = set()

    for canon, aliases in RESP_PARAMS["compartments"].items():
        mask = ad.obs[obs_c].astype(str).isin(aliases)
        if mask.sum() < 30:
            print(f"  SKIP {canon}: too few cells ({mask.sum()})")
            continue
        sub = ad[mask].copy()
        scores = sub.obs[obs_tgfb].astype(float)
        q1, q2 = scores.quantile([1 / 3, 2 / 3])
        sub.obs["tgfb_tert"] = pd.cut(
            scores, bins=[-np.inf, q1, q2, np.inf], labels=["low", "mid", "high"]
        )
        hl = sub[sub.obs["tgfb_tert"].isin(["low", "high"])].copy()
        sc.tl.rank_genes_groups(
            hl, groupby="tgfb_tert", groups=["high"], reference="low",
            method=RESP_PARAMS["rank_method"],
        )
        de = sc.get.rank_genes_groups_df(hl, group="high")
        # scanpy columns: names, logfoldchanges, pvals_adj
        de = de.rename(columns={"names": "gene", "logfoldchanges": "logFC", "pvals_adj": "padj"})
        de["gene"] = de["gene"].astype(str).str.upper()
        sel = de[(de["logFC"] > RESP_PARAMS["logfc_min"]) & (de["padj"] < RESP_PARAMS["adj_p_max"])]
        sel = sel.head(RESP_PARAMS["top_n"])
        genes = sel["gene"].tolist()
        genes_no = [g for g in genes if g not in hallmark]
        signatures["sets"][canon] = {
            "response": genes,
            "response_noTGF": genes_no,
            "n_cells": int(sub.n_obs),
            "n_high": int((sub.obs["tgfb_tert"] == "high").sum()),
            "n_low": int((sub.obs["tgfb_tert"] == "low").sum()),
            "n_response": len(genes),
            "n_response_noTGF": len(genes_no),
        }
        print(f"  {canon}: response n={len(genes)}, noTGF n={len(genes_no)}")
    return signatures


def ssgsea_score(expr: pd.DataFrame, gene_sets: dict[str, list[str]]) -> pd.DataFrame:
    import gseapy as gp
    # expr: genes × samples
    clean = {k: v for k, v in gene_sets.items() if len(v) >= 5}
    if not clean:
        raise RuntimeError("No gene sets with ≥5 genes for ssGSEA")
    res = gp.ssgsea(
        data=expr,
        gene_sets=clean,
        sample_norm_method="rank",
        outdir=None,
        no_plot=True,
        threads=4,
        seed=SEED,
    )
    tab = res.res2d
    # Name=sample, Term=set, NES or ES
    val_col = "NES" if "NES" in tab.columns else ("ES" if "ES" in tab.columns else None)
    if val_col is None:
        raise RuntimeError(f"Unexpected ssGSEA columns: {tab.columns.tolist()}")
    piv = tab.pivot_table(index="Name", columns="Term", values=val_col, aggfunc="mean")
    return piv


def main():
    np.random.seed(SEED)
    RIGOR.mkdir(parents=True, exist_ok=True)
    expr_path, h5ad_path, ok = gate()
    if not ok:
        sys.exit(2)

    # ── Below only runs when gate passes ──
    import anndata as ad

    master = pd.read_csv(CONFIG["MASTER"])
    expr = load_expr(expr_path)
    # Gate: must look like full genome
    if expr.shape[0] < 5000:
        msg = (
            f"TODO『需全基因矩阵』: {expr_path} has only {expr.shape[0]} genes "
            "(<5000) — treated as subset; refusing to score."
        )
        print(msg)
        (RIGOR / "compartment_build_TODO.md").write_text(msg + "\n", encoding="utf-8")
        sys.exit(2)

    samples = [s for s in master[CONFIG["COL_SAMPLE"]] if s in expr.columns]
    print(f"master ∩ expr samples: {len(samples)}")

    abund, abund_used = score_abundance(expr, samples)

    adata = ad.read_h5ad(h5ad_path)
    signatures = derive_response_signatures(adata)
    CONFIG["SIG_JSON"].parent.mkdir(parents=True, exist_ok=True)
    CONFIG["SIG_JSON"].write_text(json.dumps(signatures, indent=2), encoding="utf-8")

    gs = {}
    mapping = {
        "Endothelial": ("Endo_response", "Endo_response_noTGF"),
        "CAF": ("CAF_response", "CAF_response_noTGF"),
        "Epithelial": ("Epithelial_response", None),
    }
    for canon, (full, notgf) in mapping.items():
        if canon not in signatures["sets"]:
            continue
        gs[full] = signatures["sets"][canon]["response"]
        if notgf:
            gs[notgf] = signatures["sets"][canon]["response_noTGF"]

    scores = ssgsea_score(expr[samples], gs)
    # z-standardize per score across cohort
    for c in scores.columns:
        scores[c] = zscore(scores[c])

    # Build output — patient_id + scores; RT+ filter optional (write all overlapping samples)
    out = master.loc[master[CONFIG["COL_SAMPLE"]].isin(samples),
                     [CONFIG["COL_SAMPLE"], CONFIG["COL_PID"], CONFIG["COL_TGFB"], CONFIG["COL_RT"]]].copy()
    out = out.set_index(CONFIG["COL_SAMPLE"])
    for c in abund.columns:
        out[c] = abund.reindex(out.index)[c]
    for c in scores.columns:
        out[c] = scores.reindex(out.index)[c]

    # column contract (+ sampleId for merges)
    contract_cols = [
        "patient_id", "Endo_response", "CAF_response", "Epithelial_response",
        "Endo_abundance", "CAF_abundance", "Epithelial_abundance",
        "Endo_response_noTGF", "CAF_response_noTGF",
    ]
    out = out.reset_index().rename(columns={CONFIG["COL_PID"]: "patient_id", CONFIG["COL_SAMPLE"]: "sampleId"})
    # ensure all contract cols exist
    for c in contract_cols:
        if c not in out.columns and c != "patient_id":
            out[c] = np.nan
    # Prefer RT+ rows as primary deliverable but keep all scored samples with rt flag
    rt = out[out[CONFIG["COL_RT"]] == "Yes"].copy() if CONFIG["COL_RT"] in out.columns else out
    write_df = rt if len(rt) else out
    write_df[["sampleId", *contract_cols]].to_csv(CONFIG["COMPART_OUT"], index=False)
    print(f"Wrote {CONFIG['COMPART_OUT']} n={len(write_df)}")

    # sanity Spearman vs z_TGFB
    from scipy import stats
    for c in ["Endo_response", "CAF_response", "Epithelial_response",
              "Endo_abundance", "CAF_abundance"]:
        if c in write_df.columns and CONFIG["COL_TGFB"] in write_df.columns:
            sub = write_df[[c, CONFIG["COL_TGFB"]]].dropna()
            if len(sub) > 10:
                r, p = stats.spearmanr(sub[c], sub[CONFIG["COL_TGFB"]])
                print(f"Spearman {c} vs z_TGFB: ρ={r:.3f} p={p:.3g} n={len(sub)}")


if __name__ == "__main__":
    main()
