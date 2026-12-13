#!/usr/bin/env python3
"""Tier-2 analyses on the locked TGF-beta / EMT scores in TCGA-CESC radiotherapy-treated (RT+) patients.

  step0  tidy RT+ clinical table (age, advanced-stage flag, HPV labels)          -> results/reanalysis/clinical_RTpos.csv
  step6  Cox models of the TGF-beta score with a molecular / transcriptional HPV covariate -> step6_cox_hpv.csv
  step3  cross-pathway view of the continuous-score preranked GSEA (self sets removed)     -> step3_gsea_{cross,focus}_z_TGFB.csv
  step5  CAF and endothelial marker scores and their correlation with the TGF-beta/EMT scores
                                                                                -> step5_stromal_scores.csv, step5_stromal_correlations.csv

Inputs: results/master_table.csv, results/extended/master_extended.csv, data/tcga_cesc_nature2017_hpv.csv,
        data/cesc_expr_stromal_genes.parquet (scripts/rebuild_inputs.py), results/gsea/gsea_prerank_corr_z_tgfb_rtplus.csv
        (scripts/run_tgfb_gsea.py). Scores are the locked ssGSEA z-scores; they are never recomputed here.
"""
from __future__ import annotations

import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from lifelines import CoxPHFitter
from scipy import stats

warnings.filterwarnings("ignore")

BASE = Path(__file__).resolve().parent.parent
OUT = BASE / "results" / "reanalysis"
DATA = BASE / "data"
RESULTS = BASE / "results"

CFG = {
    "clinical_rtpos": OUT / "clinical_RTpos.csv",
    "master": RESULTS / "master_table.csv",
    "master_ext": RESULTS / "extended" / "master_extended.csv",
    "gsea_tgfb": RESULTS / "gsea" / "gsea_prerank_corr_z_tgfb_rtplus.csv",
    "hpv_nature": DATA / "tcga_cesc_nature2017_hpv.csv",
    "expr_cache": DATA / "cesc_expr_stromal_genes.parquet",
}

API = "https://www.cbioportal.org/api"
TCGA_STUDY = "cesc_tcga_pan_can_atlas_2018"
EXPR_PROFILE = f"{TCGA_STUDY}_rna_seq_v2_mrna_median_Zscores"
SAMPLE_LIST = f"{TCGA_STUDY}_rna_seq_v2_mrna"

CAF_CORE = ["COL1A1", "COL1A2", "PDGFRB", "FAP"]
CAF_BROAD = CAF_CORE + ["ACTA2", "DCN", "LUM", "COL3A1", "THY1", "PDGFRA", "MMP2", "FN1"]
ENDO_MARKERS = ["PECAM1", "VWF", "CDH5", "CLDN5", "ENG", "KDR"]
STROMAL_FETCH = sorted(set(CAF_BROAD + ENDO_MARKERS))

SELF_SETS = {"HALLMARK_TGF_BETA_SIGNALING", "REACTOME_SIGNALING_BY_TGF_BETA_FAMILY_MEMBERS", "REACTOME_SIGNALING_BY_TGF_BETA_RECEPTOR_COMPLEX"}
FOCUS_KEYWORDS = ["EMT", "EPITHELIAL_MESENCHYMAL", "ECM", "EXTRACELLULAR_MATRIX", "COLLAGEN", "INTEGRIN", "FOCAL_ADHESION"]


def log(msg: str) -> None:
    print(msg)


def zscore(s: pd.Series) -> pd.Series:
    sd = s.std(ddof=0)
    return (s - s.mean()) / sd if sd and not np.isnan(sd) else s * 0


def mean_z(expr: pd.DataFrame, genes: list[str], samples: list[str]) -> pd.Series:
    present = [g for g in genes if g in expr.index]
    if not present:
        return pd.Series(np.nan, index=samples)
    mat = expr.loc[present, samples].apply(pd.to_numeric, errors="coerce")
    return mat.apply(zscore, axis=1).mean(axis=0)


def api_post(path: str, payload: dict):
    r = requests.post(f"{API}{path}", json=payload, timeout=300)
    r.raise_for_status()
    return r.json()


def fetch_gene_expr(symbols: list[str], cache: Path) -> pd.DataFrame:
    """cBioPortal RNA-seq v2 mRNA median z-scores, genes x samples (cached as parquet)."""
    if cache.exists():
        return pd.read_parquet(cache)
    genes = api_post("/genes/fetch?geneIdType=HUGO_GENE_SYMBOL&projection=SUMMARY", symbols)
    gene_map = {g["hugoGeneSymbol"]: g["entrezGeneId"] for g in genes}
    entrez = [gene_map[g] for g in symbols if g in gene_map]
    rev = {v: k for k, v in gene_map.items()}
    records = []
    for i in range(0, len(entrez), 40):
        records.extend(api_post(f"/molecular-profiles/{EXPR_PROFILE}/molecular-data/fetch",
                                {"entrezGeneIds": entrez[i:i + 40], "sampleListId": SAMPLE_LIST}))
    mat = pd.DataFrame(records).pivot_table(index="entrezGeneId", columns="sampleId", values="value", aggfunc="mean")
    mat.index = [rev.get(int(i), str(i)) for i in mat.index]
    mat = mat.loc[~mat.index.duplicated(keep="first")].apply(pd.to_numeric, errors="coerce")
    cache.parent.mkdir(parents=True, exist_ok=True)
    mat.to_parquet(cache)
    return mat


def step0_clinical() -> pd.DataFrame:
    log("=== Step 0: RT+ clinical table ===")
    OUT.mkdir(parents=True, exist_ok=True)
    master = pd.read_csv(CFG["master"])
    ext = pd.read_csv(CFG["master_ext"]) if CFG["master_ext"].exists() else master
    rt = master[master["rt"] == "Yes"].copy()
    clin = rt.merge(ext[["sampleId", "age", "stage_advanced", "PATH_T_STAGE", "PATH_N_STAGE", "hpv_proxy"]], on="sampleId", how="left", suffixes=("", "_ext"))
    if CFG["hpv_nature"].exists():
        hpv_raw = pd.read_csv(CFG["hpv_nature"])
        hpv = hpv_raw[["patient", "CLIN:HPV_status", "CLIN:HPV_Hcall", "CLIN:clinStage"]].copy()
        hpv["hpv_nature"] = hpv["CLIN:HPV_status"].map({"positive": "HPV+", "negative": "HPV-"})
        hpv["stage_nature"] = hpv["CLIN:clinStage"]
        clin = clin.merge(hpv[["patient", "hpv_nature", "stage_nature"]], left_on="patientId", right_on="patient", how="left")
    else:
        clin["hpv_nature"] = np.nan
        clin["stage_nature"] = np.nan
    clin["stage"] = clin["stage_nature"].fillna(clin["PATH_T_STAGE"].astype(str) + "_" + clin["PATH_N_STAGE"].astype(str))
    clin["HPV"] = clin["hpv_nature"].fillna(clin["hpv_proxy"])
    clin["PFS_time"] = clin["pfs_months"]
    clin["PFS_event"] = clin["pfs_event"]
    clin["RT"] = "Yes"
    keep = ["sampleId", "patientId", "PFS_time", "PFS_event", "age", "stage", "stage_advanced", "HPV", "hpv_nature", "hpv_proxy", "RT",
            "z_TGFB", "z_EMT", "HALLMARK_TGF_BETA_SIGNALING", "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"]
    clin_out = clin[[c for c in keep if c in clin.columns]].copy()
    clin_out.to_csv(CFG["clinical_rtpos"], index=False)
    log(f"wrote {CFG['clinical_rtpos']} {clin_out.shape}")
    return clin_out


def step6_cox_hpv(clin: pd.DataFrame) -> pd.DataFrame:
    log("=== Step 6: HPV-adjusted Cox ===")
    rows = []
    d = clin.dropna(subset=["PFS_time", "PFS_event", "z_TGFB", "age"]).copy()
    d["stage_cov"] = pd.to_numeric(d["stage_advanced"], errors="coerce") if "stage_advanced" in d.columns else np.nan
    if "stage_nature" in d.columns:
        adv = d["stage_nature"].astype(str).str.contains("III|IV", case=False, na=False).astype(float)
        d["stage_cov"] = d["stage_cov"].fillna(adv)
    d["stage_cov"] = d["stage_cov"].fillna(0.0)
    n_nature = int(d["hpv_nature"].notna().sum()) if "hpv_nature" in d.columns else 0

    def _hr_bounds(cph: CoxPHFitter, term: str):
        s = cph.summary.loc[term]
        low_key = next(k for k in s.index if "lower" in k.lower() and "exp" in k.lower())
        high_key = next(k for k in s.index if "upper" in k.lower() and "exp" in k.lower())
        hr_low, hr_high = float(s[low_key]), float(s[high_key])
        if not np.isfinite(hr_low):
            hr_low = np.nan
        if not np.isfinite(hr_high) or hr_high > 1e6:
            hr_high = np.nan
        return float(s["exp(coef)"]), hr_low, hr_high, float(s["p"])

    def fit(sub: pd.DataFrame, cols: list[str], label: str, note: str = ""):
        use = sub[["PFS_time", "PFS_event"] + cols].dropna()
        keep = [c for c in cols if use[c].nunique(dropna=True) >= 2]
        if not keep or use["PFS_event"].sum() < 5 or len(use) < 20:
            rows.append({"model": label, "term": ",".join(cols), "hr": np.nan, "hr_low": np.nan, "hr_high": np.nan, "p": np.nan,
                         "n": len(use), "events": int(use["PFS_event"].sum()), "note": note or "underpowered / skipped"})
            return
        cph = CoxPHFitter().fit(use[["PFS_time", "PFS_event"] + keep], duration_col="PFS_time", event_col="PFS_event")
        for term in keep:
            hr, lo, hi, p = _hr_bounds(cph, term)
            rows.append({"model": label, "term": term, "hr": hr, "hr_low": lo, "hr_high": hi, "p": p, "n": len(use), "events": int(use["PFS_event"].sum()), "note": note})

    if "hpv_nature" in d.columns and n_nature >= 20:
        nat = d[d["hpv_nature"].notna()].copy()
        nat["hpv_pos"] = (nat["hpv_nature"] == "HPV+").astype(float)
        caveat = f"Nature HPV; HPV- n={(nat['hpv_nature'] == 'HPV-').sum()} (sensitivity if <10)"
        fit(nat, ["z_TGFB", "stage_cov", "age", "hpv_pos"], "RT+ Nature-HPV | z_TGFB + stage + age + HPV", caveat)
        fit(nat, ["z_TGFB", "stage_cov", "age"], "RT+ Nature-HPV | z_TGFB + stage + age", "no HPV covariate")
    if "hpv_proxy" in d.columns:
        prox = d[d["hpv_proxy"].isin(["HPV+", "HPV-"])].copy()
        prox["hpv_pos"] = (prox["hpv_proxy"] == "HPV+").astype(float)
        fit(prox, ["z_TGFB", "stage_cov", "age", "hpv_pos"], "RT+ proxy-HPV | z_TGFB + stage + age + HPV", "transcriptional HPV proxy - not PathSeq/Nature")
    out = pd.DataFrame(rows)
    out.to_csv(OUT / "step6_cox_hpv.csv", index=False)
    return out


def step3_continuous_gsea() -> pd.DataFrame:
    log("=== Step 3: continuous-score preranked GSEA (cross-pathway) ===")
    path = CFG["gsea_tgfb"]
    if not path.exists():
        log(f"  MISSING GSEA table {path} (run scripts/run_tgfb_gsea.py)")
        return pd.DataFrame()
    g = pd.read_csv(path)
    g["is_self"] = g["Term"].isin(SELF_SETS) | g["Term"].str.contains("TGF_BETA_SIGNALING", case=False, na=False)
    cross = g[~g["is_self"]].copy()
    mask = False
    for k in FOCUS_KEYWORDS:
        mask = mask | cross["Term"].str.contains(k, case=False, na=False)
    focus = cross[mask].sort_values("FDR q-val", kind="stable").head(30)
    cross.sort_values("FDR q-val", kind="stable").head(40).to_csv(OUT / "step3_gsea_cross_z_TGFB.csv", index=False)
    focus.to_csv(OUT / "step3_gsea_focus_z_TGFB.csv", index=False)
    return focus


def step5_stromal_scores(clin: pd.DataFrame) -> pd.DataFrame:
    log("=== Step 5: CAF / endothelial marker scores ===")
    expr = fetch_gene_expr(STROMAL_FETCH, CFG["expr_cache"])
    samples = [s for s in clin["sampleId"] if s in expr.columns]
    d = clin[clin["sampleId"].isin(samples)].set_index("sampleId").copy()
    d["CAF_core"] = mean_z(expr, CAF_CORE, samples)
    d["CAF_broad"] = mean_z(expr, CAF_BROAD, samples)
    d["Endo_score"] = mean_z(expr, ENDO_MARKERS, samples)
    rows = []
    for caf_col in ["CAF_core", "CAF_broad", "Endo_score"]:
        for y in ["z_EMT", "z_TGFB"]:
            sub = d[[caf_col, y]].dropna()
            r, p = stats.spearmanr(sub[caf_col], sub[y])
            rows.append({"stromal": caf_col, "target": y, "rho": r, "p": p, "n": len(sub)})
    out = pd.DataFrame(rows)
    out.to_csv(OUT / "step5_stromal_correlations.csv", index=False)
    d.reset_index()[["sampleId", "CAF_core", "CAF_broad", "Endo_score", "z_EMT", "z_TGFB"]].to_csv(OUT / "step5_stromal_scores.csv", index=False)
    return out


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    clin = step0_clinical()
    step6_cox_hpv(clin)
    step3_continuous_gsea()
    step5_stromal_scores(clin)


if __name__ == "__main__":
    main()
