#!/usr/bin/env python3
"""TCGA-CESC (PanCancer Atlas) TGF-beta and EMT scores, clinical table and master table.

Steps
  1. Clinical data (radiotherapy flag, PFS/OS/DFS, age, histology) and the sample-to-patient map from the cBioPortal API.
  2. cBioPortal RNA-seq v2 mRNA median z-scores of the MSigDB Hallmark TGF-beta signaling and Hallmark EMT genes.
  3. Single-sample GSEA (gseapy, rank sample normalization) -> results/ssgsea_scores.csv.
  4. z-standardization across all samples and survival fields -> results/master_table.csv.

Note: ssGSEA ranks all genes present in the input matrix, so the exact score values depend on the gene universe passed to
ssGSEA. The locked scores in results/master_table.csv (used for every number in the paper) were computed on a
universe of 835 genes, 25 genes larger than the 810-gene universe of the seven Hallmark sets used here; a fresh run of this
script correlates with the locked z_TGFB and z_EMT at r = 0.999 (scripts/check_score_recomputation.py). All downstream
analyses read the locked table results/master_table.csv.
"""
from __future__ import annotations

import warnings
from pathlib import Path

import gseapy as gp
import numpy as np
import pandas as pd
import requests

warnings.filterwarnings("ignore")

BASE = Path(__file__).resolve().parent.parent
DATA = BASE / "data"
RESULTS = BASE / "results"

TCGA_STUDY = "cesc_tcga_pan_can_atlas_2018"
EXPR_PROFILE = f"{TCGA_STUDY}_rna_seq_v2_mrna_median_Zscores"
SAMPLE_LIST = f"{TCGA_STUDY}_rna_seq_v2_mrna"
API = "https://www.cbioportal.org/api"

# Seven Hallmark sets: TGF-beta and EMT are the exposures; the other five define the background gene universe of the ssGSEA ranking.
MSIGDB_SETS = {
    "HALLMARK_TGF_BETA_SIGNALING": "TGFB",
    "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION": "EMT",
    "HALLMARK_DNA_REPAIR": "DDR",
    "HALLMARK_HYPOXIA": "Hypoxia",
    "HALLMARK_ANGIOGENESIS": "Angiogenesis",
    "HALLMARK_TNFA_SIGNALING_VIA_NFKB": "TNFA_NFKB",
    "HALLMARK_IL6_JAK_STAT3_SIGNALING": "IL6_STAT3",
}
CLIN_ATTRS = ["RADIATION_THERAPY", "PFS_MONTHS", "PFS_STATUS", "DFS_MONTHS", "DFS_STATUS", "OS_MONTHS", "OS_STATUS",
              "AJCC_PATHOLOGIC_TUMOR_STAGE", "AGE", "HISTOLOGICAL_DIAGNOSIS"]


def api_get(path, params=None):
    r = requests.get(f"{API}{path}", params=params, timeout=120)
    r.raise_for_status()
    return r.json()


def api_post(path, payload):
    r = requests.post(f"{API}{path}", json=payload, timeout=300)
    r.raise_for_status()
    return r.json()


def fetch_clinical(study_id: str, attrs: list[str]) -> pd.DataFrame:
    meta = api_get(f"/studies/{study_id}/clinical-attributes")
    attr_meta = {a["clinicalAttributeId"]: a for a in meta if a["clinicalAttributeId"] in attrs}
    patient_rows, sample_rows = [], []
    for attr in attrs:
        if attr not in attr_meta:
            continue
        is_patient = bool(attr_meta[attr].get("patientAttribute"))
        page = 0
        while True:
            data = api_get(f"/studies/{study_id}/clinical-data",
                           params={"clinicalDataType": "PATIENT" if is_patient else "SAMPLE", "projection": "SUMMARY",
                                   "attributeId": attr, "pageSize": 1000, "pageNumber": page})
            if not data:
                break
            (patient_rows if is_patient else sample_rows).extend(data)
            if len(data) < 1000:
                break
            page += 1
    frames = []
    if patient_rows:
        frames.append(pd.DataFrame(patient_rows).pivot_table(index="patientId", columns="clinicalAttributeId", values="value", aggfunc="first"))
    if sample_rows:
        frames.append(pd.DataFrame(sample_rows).pivot_table(index="sampleId", columns="clinicalAttributeId", values="value", aggfunc="first"))
    out = frames[0]
    for f in frames[1:]:
        out = out.join(f, how="outer")
    return out


def fetch_sample_patient_map(study_id: str) -> pd.DataFrame:
    samples = api_get(f"/studies/{study_id}/samples", params={"projection": "SUMMARY"})
    return pd.DataFrame(samples)[["sampleId", "patientId"]]


def fetch_expression_matrix(gene_symbols: list[str], cache: Path) -> pd.DataFrame:
    if cache.exists():
        return pd.read_parquet(cache)
    genes = api_post("/genes/fetch?geneIdType=HUGO_GENE_SYMBOL&projection=SUMMARY", gene_symbols)
    gene_map = {g["hugoGeneSymbol"]: g["entrezGeneId"] for g in genes}
    entrez = [gene_map[g] for g in gene_symbols if g in gene_map]
    rev = {v: k for k, v in gene_map.items()}
    records = []
    for i in range(0, len(entrez), 15):
        records.extend(api_post(f"/molecular-profiles/{EXPR_PROFILE}/molecular-data/fetch",
                                {"entrezGeneIds": entrez[i:i + 15], "sampleListId": SAMPLE_LIST}))
    df = pd.DataFrame(records)
    mat = df.pivot_table(index="entrezGeneId", columns="sampleId", values="value", aggfunc="mean")
    mat.index = [rev.get(i, str(i)) for i in mat.index]
    mat = mat.loc[mat.index.drop_duplicates(keep="first")]
    cache.parent.mkdir(parents=True, exist_ok=True)
    mat.to_parquet(cache)
    return mat


def load_msigdb_gene_sets() -> dict[str, list[str]]:
    gmt = gp.Msigdb().get_gmt(category="h.all", dbver="2023.2.Hs") or {}
    return {name: list(gmt[name]) for name in MSIGDB_SETS}


def run_ssgsea(expr: pd.DataFrame, gene_sets: dict[str, list[str]]) -> pd.DataFrame:
    data = expr.apply(pd.to_numeric, errors="coerce").fillna(0)
    lines = []
    for name, genes in gene_sets.items():
        present = [g for g in genes if g in data.index]
        if len(present) >= 3:
            lines.append(f"{name}\tna\t" + "\t".join(present))
    DATA.mkdir(parents=True, exist_ok=True)
    gmt_path = DATA / "gene_sets.gmt"
    gmt_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    res = gp.ssgsea(data=data, gene_sets=str(gmt_path), outdir=None, sample_norm_method="rank", no_plot=True, threads=4, verbose=False, min_size=3)
    scores = res.res2d.pivot(index="Name", columns="Term", values="NES")
    scores.index.name = "sampleId"
    return scores.reset_index()


def zscore_series(s: pd.Series) -> pd.Series:
    return (s - s.mean()) / s.std(ddof=0) if s.std(ddof=0) else s * 0


def parse_rt(val):
    if pd.isna(val):
        return np.nan
    v = str(val).strip()
    if v in ("Yes", "YES"):
        return "Yes"
    if v in ("No", "NO"):
        return "No"
    if "Yes" in v and "No" not in v.replace("Yes", ""):
        return "Yes"
    return np.nan


def parse_event_status(val) -> int | None:
    if pd.isna(val) or ":" not in str(val):
        return None
    return 1 if str(val).split(":", 1)[0].strip() == "1" else 0


def build_master(scores: pd.DataFrame, clin: pd.DataFrame, sp_map: pd.DataFrame) -> pd.DataFrame:
    merged = scores.merge(sp_map, on="sampleId", how="left").merge(clin, left_on="patientId", right_index=True, how="left")
    for col, short in MSIGDB_SETS.items():
        merged[f"z_{short}"] = zscore_series(merged[col])
    merged["rt"] = merged["RADIATION_THERAPY"].map(parse_rt)
    merged["rt_yes"] = merged["rt"] == "Yes"
    merged["rt_no"] = merged["rt"] == "No"
    for time_col, status_col, t_out, e_out in [("PFS_MONTHS", "PFS_STATUS", "pfs_months", "pfs_event"),
                                               ("OS_MONTHS", "OS_STATUS", "os_months", "os_event"),
                                               ("DFS_MONTHS", "DFS_STATUS", "dfs_months", "dfs_event")]:
        merged[t_out] = pd.to_numeric(merged[time_col], errors="coerce")
        merged[e_out] = merged[status_col].apply(parse_event_status)
    for col in ["z_TGFB", "z_EMT", "z_DDR", "z_Hypoxia"]:
        merged[f"{col}_high"] = merged[col] >= merged[col].median()
    return merged


def main(out_dir: Path = RESULTS):
    out_dir.mkdir(parents=True, exist_ok=True)
    DATA.mkdir(parents=True, exist_ok=True)
    clin = fetch_clinical(TCGA_STUDY, CLIN_ATTRS)
    sp_map = fetch_sample_patient_map(TCGA_STUDY)
    gene_sets = load_msigdb_gene_sets()
    genes = sorted({g for gs in gene_sets.values() for g in gs})
    expr = fetch_expression_matrix(genes, DATA / "cesc_expr_genes_v2.parquet")
    scores = run_ssgsea(expr, gene_sets)
    scores.to_csv(out_dir / "ssgsea_scores.csv", index=False)
    master = build_master(scores, clin, sp_map)
    master.to_csv(out_dir / "master_table.csv", index=False)
    print(f"wrote {out_dir / 'master_table.csv'} {master.shape}")


if __name__ == "__main__":
    import sys
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else RESULTS)
