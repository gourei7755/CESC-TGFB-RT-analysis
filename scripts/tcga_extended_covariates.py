#!/usr/bin/env python3
"""TCGA-CESC covariates used in the adjusted models: pathologic stage-based "advanced stage" flag (pathologic T2b, T3-T4 or N1),
age, and a transcriptional HPV proxy (two-component Gaussian mixture on z-scored CDKN2A and CDKN2B expression).

Input : results/master_table.csv (scripts/tcga_scores.py); cBioPortal API (clinical attributes, RNA-seq z-scores)
Output: results/extended/master_extended.csv, data/clinical_stage_hpv_covariates.csv
"""
from __future__ import annotations

import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from sklearn.mixture import GaussianMixture

warnings.filterwarnings("ignore")

BASE = Path(__file__).resolve().parent.parent
DATA = BASE / "data"
RESULTS = BASE / "results" / "extended"

TCGA_STUDY = "cesc_tcga_pan_can_atlas_2018"
EXPR_PROFILE = f"{TCGA_STUDY}_rna_seq_v2_mrna_median_Zscores"
SAMPLE_LIST = f"{TCGA_STUDY}_rna_seq_v2_mrna"
API = "https://www.cbioportal.org/api"
HPV_PROXY_GENES = ["CDKN2A", "CDKN2B", "KRT5", "DSG3"]
STAGE_ATTRS = ["PATH_T_STAGE", "PATH_N_STAGE", "GRADE", "AGE"]


def api_get(path, params=None):
    r = requests.get(f"{API}{path}", params=params, timeout=120)
    r.raise_for_status()
    return r.json()


def api_post(path, payload):
    r = requests.post(f"{API}{path}", json=payload, timeout=300)
    r.raise_for_status()
    return r.json()


def fetch_clinical_patient(attrs: list[str]) -> pd.DataFrame:
    rows = []
    meta = api_get(f"/studies/{TCGA_STUDY}/clinical-attributes")
    attr_meta = {a["clinicalAttributeId"]: a for a in meta if a["clinicalAttributeId"] in attrs}
    for attr in attrs:
        if attr not in attr_meta or not attr_meta[attr].get("patientAttribute"):
            continue
        page = 0
        while True:
            data = api_get(f"/studies/{TCGA_STUDY}/clinical-data",
                           params={"clinicalDataType": "PATIENT", "attributeId": attr, "pageSize": 1000, "pageNumber": page})
            if not data:
                break
            rows.extend(data)
            if len(data) < 1000:
                break
            page += 1
    return pd.DataFrame(rows).pivot_table(index="patientId", columns="clinicalAttributeId", values="value", aggfunc="first")


def fetch_gene_expression(symbols: list[str]) -> pd.DataFrame:
    genes = api_post("/genes/fetch?geneIdType=HUGO_GENE_SYMBOL&projection=SUMMARY", symbols)
    rev = {g["entrezGeneId"]: g["hugoGeneSymbol"] for g in genes}
    entrez = list(rev.keys())
    records = []
    for i in range(0, len(entrez), 15):
        records.extend(api_post(f"/molecular-profiles/{EXPR_PROFILE}/molecular-data/fetch",
                                {"entrezGeneIds": entrez[i:i + 15], "sampleListId": SAMPLE_LIST}))
    mat = pd.DataFrame(records).pivot_table(index="sampleId", columns="entrezGeneId", values="value", aggfunc="mean")
    mat.columns = [rev.get(c, str(c)) for c in mat.columns]
    return mat


def parse_stage_advanced(t_stage, n_stage) -> float:
    t = str(t_stage or "").upper().strip()
    n = str(n_stage or "").upper().strip()
    if not t or t in ("NA", "NAN", "[NOT AVAILABLE]"):
        return np.nan
    if t.startswith("T3") or t.startswith("T4"):
        return 1.0
    if t in ("T2B",) or n in ("N1",):
        return 1.0
    if t.startswith("T") and t not in ("TX",):
        return 0.0
    return np.nan


def estimate_hpv_status(master: pd.DataFrame, hpv_expr: pd.DataFrame) -> pd.DataFrame:
    m = master.merge(hpv_expr, left_on="sampleId", right_index=True, how="left")
    for g in HPV_PROXY_GENES:
        if g in m.columns:
            m[f"z_{g}"] = (m[g] - m[g].mean()) / m[g].std(ddof=0)
    feat = m[["z_CDKN2A", "z_CDKN2B"]].dropna()
    if len(feat) >= 30:
        gmm = GaussianMixture(n_components=2, random_state=42).fit(feat)
        comp = gmm.predict(feat)
        means = [feat.loc[comp == k, "z_CDKN2A"].mean() for k in (0, 1)]
        hpv_cluster = 0 if means[0] > means[1] else 1
        m.loc[feat.index, "hpv_cluster"] = comp
        m["hpv_proxy"] = np.where(m["hpv_cluster"] == hpv_cluster, "HPV+", "HPV-")
    else:
        m["hpv_proxy"] = np.where(m["z_CDKN2A"] >= m["z_CDKN2A"].median(), "HPV+", "HPV-")
    m["hpv_score"] = m[["z_CDKN2A", "z_CDKN2B"]].mean(axis=1) - 0.5 * m.get("z_KRT5", 0)
    return m


def main(master_path: Path = BASE / "results" / "master_table.csv", out_dir: Path = RESULTS):
    out_dir.mkdir(parents=True, exist_ok=True)
    DATA.mkdir(parents=True, exist_ok=True)
    master = pd.read_csv(master_path)
    clin = fetch_clinical_patient(STAGE_ATTRS)
    clin.to_csv(DATA / "clinical_stage_hpv_covariates.csv")
    master = master.drop(columns=[c for c in clin.columns if c in master.columns], errors="ignore")
    master = master.merge(clin, left_on="patientId", right_index=True, how="left")
    master["age"] = pd.to_numeric(master["AGE"], errors="coerce")
    master["stage_advanced"] = [parse_stage_advanced(t, n) for t, n in zip(master.get("PATH_T_STAGE"), master.get("PATH_N_STAGE"))]
    master = estimate_hpv_status(master, fetch_gene_expression(HPV_PROXY_GENES))
    master.to_csv(out_dir / "master_extended.csv", index=False)
    print(master["hpv_proxy"].value_counts().to_dict(), "->", out_dir / "master_extended.csv")


if __name__ == "__main__":
    import sys
    main(*(Path(a) for a in sys.argv[1:3]))
