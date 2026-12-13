#!/usr/bin/env python3
"""Prep TCGA-CESC full-gene bulk matrix → data/cesc_expr_full.parquet

cBioPortal datahub S3 returned AccessDenied → use UCSC Xena fallback:
  data/raw_bulk/TCGA-CESC.star_tpm.tsv.gz + gencode.v36.annotation.gtf.gene.probemap

Xena star_tpm values are already log-scale (max≈12); do NOT re-log.
Columns written as sample barcodes matching master `sampleId` (TCGA-XX-XXXX-01).
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parent.parent
RAW = BASE / "data" / "raw_bulk"
OUT = BASE / "data" / "cesc_expr_full.parquet"
MASTER = BASE / "results" / "master_table.csv"
SEED = 42

NEED = [
    "PECAM1", "VWF", "CDH5", "COL1A1", "COL1A2", "PDGFRB", "FAP", "EPCAM",
    "SMAD7", "SERPINE1", "SKIL", "JUNB",
]


def main():
    np.random.seed(SEED)
    tpm_path = RAW / "TCGA-CESC.star_tpm.tsv.gz"
    map_path = RAW / "gencode.v36.annotation.gtf.gene.probemap"
    cbio_mrna = RAW / "cesc_tcga_pan_can_atlas_2018" / "data_mrna_seq_v2_rsem.txt"

    if cbio_mrna.exists():
        print("Using cBioPortal RSEM:", cbio_mrna)
        expr = prep_cbio(cbio_mrna)
    elif tpm_path.exists() and map_path.exists():
        print("Using Xena star_tpm fallback:", tpm_path)
        expr = prep_xena(tpm_path, map_path)
    else:
        print("TODO: neither cBio RSEM nor Xena TPM+probeMap present under data/raw_bulk/")
        sys.exit(2)

    # Acceptence
    missing = [g for g in NEED if g not in expr.index]
    if missing:
        print("ASSERT FAIL — marker genes missing (still a subset?):", missing)
        sys.exit(2)
    print(f"ASSERT OK — all {len(NEED)} marker/TGF genes present")

    master = pd.read_csv(MASTER)
    # master sampleId like TCGA-2W-A8YY-01
    inter = len(set(master["sampleId"]) & set(expr.columns))
    rt = master[master["rt"] == "Yes"]
    inter_rt = len(set(rt["sampleId"]) & set(expr.columns))
    print(f"matrix shape genes×samples = {expr.shape}")
    print(f"overlap master sampleId: {inter}/{len(master)}; RT+: {inter_rt}/{len(rt)}")
    if inter_rt < 0.8 * len(rt):
        print("WARNING: RT+ overlap <80% — check barcode formatting")

    OUT.parent.mkdir(parents=True, exist_ok=True)
    expr.to_parquet(OUT)
    print(f"Wrote {OUT}")


def prep_cbio(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t")
    # Hugo_Symbol, Entrez_Gene_Id, then samples
    if "Hugo_Symbol" not in df.columns:
        raise RuntimeError(f"Unexpected cBio columns: {df.columns[:5].tolist()}")
    df = df[df["Hugo_Symbol"].notna() & (df["Hugo_Symbol"].astype(str).str.strip() != "")]
    df["Hugo_Symbol"] = df["Hugo_Symbol"].astype(str).str.upper()
    sample_cols = [c for c in df.columns if c.startswith("TCGA-")]
    # tumor only: sample type 01
    tumor = [c for c in sample_cols if len(c.split("-")) >= 4 and c.split("-")[3][:2] == "01"]
    df = df[["Hugo_Symbol"] + tumor]
    # collapse duplicate symbols by mean
    mat = df.groupby("Hugo_Symbol")[tumor].mean()
    # rename columns to TCGA-XX-XXXX-01
    new_cols = {}
    for c in mat.columns:
        parts = c.split("-")
        new_cols[c] = "-".join(parts[:3] + [parts[3][:2]])  # TCGA-XX-XXXX-01
    mat = mat.rename(columns=new_cols)
    # if duplicate patients, keep first
    mat = mat.loc[:, ~mat.columns.duplicated(keep="first")]
    mat = np.log2(mat.astype(float) + 1.0)
    return mat


def prep_xena(tpm_path: Path, map_path: Path) -> pd.DataFrame:
    print("Loading TPM (may take a minute)...")
    expr = pd.read_csv(tpm_path, sep="\t", index_col=0)
    # index = Ensembl_ID with version
    print("raw shape", expr.shape, "index eg", expr.index[:2].tolist(), "col eg", expr.columns[:2].tolist())
    pmap = pd.read_csv(map_path, sep="\t")
    # id = ENSG..., gene = symbol
    pmap = pmap.rename(columns={"id": "ensembl", "gene": "symbol"})
    pmap["ensembl"] = pmap["ensembl"].astype(str)
    pmap["symbol"] = pmap["symbol"].astype(str).str.upper()
    # strip version on both sides for join
    expr = expr.copy()
    expr["_eid"] = expr.index.astype(str).str.split(".").str[0]
    pmap["_eid"] = pmap["ensembl"].str.split(".").str[0]
    pmap = pmap.drop_duplicates("_eid", keep="first")
    merged = expr.reset_index(drop=True).merge(pmap[["_eid", "symbol"]], on="_eid", how="inner")
    merged = merged[merged["symbol"].notna() & (merged["symbol"] != "") & (merged["symbol"] != "NAN")]
    sample_cols = [c for c in merged.columns if c.startswith("TCGA-")]
    # tumor 01 only
    tumor = [c for c in sample_cols if len(c.split("-")) >= 4 and c.split("-")[3][:2] == "01"]
    mat = merged.groupby("symbol")[tumor].mean()
    # rename to TCGA-XX-XXXX-01
    new_cols = {}
    for c in mat.columns:
        parts = c.split("-")
        new_cols[c] = "-".join(parts[:3] + [parts[3][:2]])
    mat = mat.rename(columns=new_cols)
    mat = mat.loc[:, ~mat.columns.duplicated(keep="first")]
    # already log-scale — do not re-log
    print("NOTE: Xena star_tpm already log-scale; skipping log2(x+1)")
    return mat.astype(float)


if __name__ == "__main__":
    main()
