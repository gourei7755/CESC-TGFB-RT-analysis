"""Download or rebuild the small public inputs that are not stored in the repository (data/ is git-ignored).

  data/tcga_cesc_nature2017_hpv.csv        TCGA 2017 cervical cancer clinical / HPV table (Nature 543:378-384, Supplementary Table 1)
  data/cesc_expr_stromal_genes.parquet     cBioPortal mRNA z-scores of the CAF / endothelial marker genes (RT+ stromal scores)
  data/cesc_expr_emt_genes.parquet         cBioPortal mRNA z-scores of the Hallmark EMT genes (EMT / CAF overlap analysis)

Run from the repository root:  python scripts/rebuild_inputs.py
Requires pandas, openpyxl, requests, pyarrow, gseapy.
"""
import hashlib
import io
import zipfile
from pathlib import Path

import pandas as pd
import requests

import reanalysis_tier2 as t2

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
NATURE_URL = ("https://static-content.springer.com/esm/art%3A10.1038%2Fnature21386/MediaObjects/"
              "41586_2017_BFnature21386_MOESM213_ESM.zip")
NATURE_ZIP_SHA256 = "759fc6869be8099cce92ecd4021ab05dcffb1756f9cd7df5625521b8e162abff"
NATURE_MEMBER = "Table Files - Revised Manuscript 2/Supplemental Table 1-CESC_Data_Summary_Table_Supplement_V2.xlsx"


def sha(b):
    return hashlib.sha256(b).hexdigest()


def nature2017():
    out = DATA / "tcga_cesc_nature2017_hpv.csv"
    if out.exists():
        print("exists:", out)
        return
    local = DATA / NATURE_URL.rsplit("/", 1)[1]  # optional: a manually downloaded copy in data/
    b = local.read_bytes() if local.exists() else requests.get(NATURE_URL, timeout=300).content
    assert sha(b) == NATURE_ZIP_SHA256, "supplement zip checksum differs"
    x = zipfile.ZipFile(io.BytesIO(b)).read(NATURE_MEMBER)
    df = pd.read_excel(io.BytesIO(x), sheet_name="supplemental table", header=1)
    df = df.rename(columns={df.columns[0]: "sample"})
    df.insert(0, "patient", df["sample"].astype(str).str[:12])
    DATA.mkdir(parents=True, exist_ok=True)
    df.to_csv(out, index=False)
    print("wrote", out, df.shape)


def stromal_expr():
    out = DATA / "cesc_expr_stromal_genes.parquet"
    if not out.exists():
        print("wrote", out, t2.fetch_gene_expr(t2.STROMAL_FETCH, out).shape)


def emt_expr():
    import gseapy as gp
    out = DATA / "cesc_expr_emt_genes.parquet"
    if not out.exists():
        genes = sorted((gp.Msigdb().get_gmt(category="h.all", dbver="2023.2.Hs") or {})["HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"])
        print("wrote", out, t2.fetch_gene_expr(genes, out).shape)


if __name__ == "__main__":
    nature2017()
    stromal_expr()
    emt_expr()
