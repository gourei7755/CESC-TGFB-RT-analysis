#!/usr/bin/env python3
"""Shared helpers for rigor pack (Task 4 → 2 → 3 → 1)."""

from __future__ import annotations

import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter

warnings.filterwarnings("ignore")

BASE = Path(__file__).resolve().parent.parent
OUT = BASE / "results" / "rigor"
FIG = OUT / "figures"
SEED = 42

CONFIG = {
    "MASTER": OUT / "master_rigor.csv",
    "COMPART": BASE / "results" / "rtplus_compartment_scores.csv",
    "EXPR_FULL": BASE / "data" / "cesc_expr_full.parquet",
    "EXPR_STROMAL": BASE / "data" / "cesc_expr_stromal_genes.parquet",
    "GSE44001_SCORES": BASE / "results" / "refinement" / "gse44001_ssgsea_scores.csv",
    "GSE44001_SERIES": BASE / "data" / "geo_screen" / "GSE44001_series_matrix.txt.gz",
    # column map (real names after enrichment)
    "COL_ID": "sampleId",
    "COL_PID": "patient_id",
    "COL_TGFB": "z_TGFB",
    "COL_PFS_T": "pfs_months",
    "COL_PFS_E": "pfs_event",
    "COL_AGE": "AGE",
    "COL_STAGE": "stage_advanced_bin",  # 1=advanced III/IV, 0=early
    "COL_HISTO": "histology_scc",  # 1=SCC, 0=ADC/other
    "COL_RT": "treatment_rt",
    "COL_OUTCOME": "primary_therapy_outcome_success",
    "COL_PROG": "progression_type",
    "COL_ENDO": "Endo_response",
    "COL_CAF": "CAF_response",
    "COL_ENDO_AB": "Endo_abundance",
    "COL_CAF_AB": "CAF_abundance",
    "COL_ENDO_NOTGF": "Endo_response_noTGF",
    "COL_CAF_NOTGF": "CAF_response_noTGF",
}


def zscore(s: pd.Series) -> pd.Series:
    s = pd.to_numeric(s, errors="coerce")
    sd = s.std(ddof=0)
    return (s - s.mean()) / sd if sd and np.isfinite(sd) else s * 0.0


def load_master() -> pd.DataFrame:
    df = pd.read_csv(CONFIG["MASTER"])
    df = df[pd.to_numeric(df[CONFIG["COL_PFS_T"]], errors="coerce") > 0].copy()
    df[CONFIG["COL_TGFB"]] = zscore(df[CONFIG["COL_TGFB"]])
    df["AGE_perSD"] = zscore(df[CONFIG["COL_AGE"]])
    return df


def load_compart(df: pd.DataFrame) -> tuple[pd.DataFrame, list[str]]:
    """Merge Endo/CAF response (+ abundance/noTGF) if present. Returns (df, primary exposures)."""
    exposures = [CONFIG["COL_TGFB"]]
    path = Path(CONFIG["COMPART"])
    if not path.exists():
        return df, exposures
    comp = pd.read_csv(path)
    # flexible id
    id_col = "sampleId" if "sampleId" in comp.columns else (
        "patient_id" if "patient_id" in comp.columns else None
    )
    if id_col is None:
        return df, exposures
    score_cols = [
        CONFIG["COL_ENDO"], CONFIG["COL_CAF"], "Epithelial_response",
        CONFIG["COL_ENDO_AB"], CONFIG["COL_CAF_AB"], "Epithelial_abundance",
        CONFIG["COL_ENDO_NOTGF"], CONFIG["COL_CAF_NOTGF"],
    ]
    keep = [id_col] + [c for c in score_cols if c in comp.columns]
    left_key = CONFIG["COL_ID"] if id_col == "sampleId" else CONFIG["COL_PID"]
    m = df.merge(comp[keep], left_on=left_key, right_on=id_col, how="left")
    if id_col != left_key and id_col in m.columns:
        m = m.drop(columns=[id_col])
    # z-standardize all numeric score columns after merge
    for c in score_cols:
        if c in m.columns:
            m[c] = zscore(m[c])
    for c in [CONFIG["COL_ENDO"], CONFIG["COL_CAF"]]:
        if c in m.columns and m[c].notna().sum() >= 20:
            exposures.append(c)
    return m, exposures


def cox_table(df: pd.DataFrame, covars: list[str], label: str) -> list[dict]:
    use = df[[CONFIG["COL_PFS_T"], CONFIG["COL_PFS_E"], *covars]].dropna()
    rows = []
    if use[CONFIG["COL_PFS_E"]].sum() < 5 or len(use) < 20:
        rows.append({
            "model": label, "term": ",".join(covars), "hr": np.nan, "hr_low": np.nan,
            "hr_high": np.nan, "p": np.nan, "n": len(use),
            "events": int(use[CONFIG["COL_PFS_E"]].sum()) if len(use) else 0,
            "note": "underpowered/skipped",
        })
        return rows
    try:
        cph = CoxPHFitter()
        cph.fit(use, duration_col=CONFIG["COL_PFS_T"], event_col=CONFIG["COL_PFS_E"])
    except Exception as e:
        rows.append({
            "model": label, "term": ",".join(covars), "hr": np.nan, "hr_low": np.nan,
            "hr_high": np.nan, "p": np.nan, "n": len(use),
            "events": int(use[CONFIG["COL_PFS_E"]].sum()), "note": f"fit_failed:{e}",
        })
        return rows
    for term in covars:
        s = cph.summary.loc[term]
        rows.append({
            "model": label, "term": term,
            "hr": float(s["exp(coef)"]),
            "hr_low": float(s["exp(coef) lower 95%"]),
            "hr_high": float(s["exp(coef) upper 95%"]),
            "p": float(s["p"]),
            "n": len(use), "events": int(use[CONFIG["COL_PFS_E"]].sum()),
            "concordance": float(cph.concordance_index_),
            "note": "",
        })
    return rows


def fmt_hr(r: dict | pd.Series | None) -> str:
    if r is None or (isinstance(r, dict) and not np.isfinite(r.get("hr", np.nan))):
        return "NA"
    if isinstance(r, pd.Series):
        r = r.to_dict()
    return f"HR {r['hr']:.2f} (95% CI {r['hr_low']:.2f}–{r['hr_high']:.2f}), p={r['p']:.3g}, n={int(r['n'])}, events={int(r['events'])}"
