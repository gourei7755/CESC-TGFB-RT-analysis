#!/usr/bin/env python3
"""GSE44001 (n = 300, early-stage cervical cancer, radical hysterectomy): ssGSEA scores for the external validation (Figure 1 / Table 2).

Parses the GEO series matrix (platform GPL14951), collapses probes to gene symbols, builds the clinical table (disease-free survival,
stage, tumor size) and computes ssGSEA scores of the Hallmark TGF-beta signaling and Hallmark EMT gene sets (gseapy, rank normalization),
z-standardized across the 300 tumors. The Cox / Kaplan-Meier analyses are in scripts/external_validation_gse44001.py.

Input : data/geo_screen/GSE44001_series_matrix.txt.gz, data/geo_screen/GPL14951_annot_raw.txt.gz
Output: results/refinement/gse44001_ssgsea_scores.csv
"""

from __future__ import annotations

import re
import warnings
from pathlib import Path

import gseapy as gp
import numpy as np
import pandas as pd
from scipy import stats

warnings.filterwarnings("ignore")

BASE = Path(__file__).resolve().parent.parent
DATA = BASE / "data" / "geo_screen"
RESULTS = BASE / "results" / "refinement"

SERIES_MATRIX = DATA / "GSE44001_series_matrix.txt.gz"
ANNOT_RAW = DATA / "GPL14951_annot_raw.txt.gz"
GENE_MATRIX = DATA / "GSE44001_gene_matrix.csv"
META_CSV = DATA / "GSE44001_sample_meta.csv"

MSIGDB_SETS = [
    "HALLMARK_TGF_BETA_SIGNALING",
    "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
]
SHORT_NAMES = {
    "HALLMARK_TGF_BETA_SIGNALING": "TGFB",
    "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION": "EMT",
}

# Advanced early-stage marker: bulky/locally larger disease within the operable range.
ADVANCED_STAGES = {"IB2", "IIA"}


# --------------------------------------------------------------------------------------
# Parsing
# --------------------------------------------------------------------------------------
def parse_series_matrix() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Return (expr[probe x gsm], meta[gsm rows])."""
    import gzip

    gsms: list[str] = []
    char_rows: list[list[str]] = []
    expr_lines: list[str] = []
    in_table = False

    with gzip.open(SERIES_MATRIX, "rt", encoding="latin-1") as fh:
        for line in fh:
            if line.startswith("!Sample_geo_accession"):
                gsms = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                char_rows.append([x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]])
            elif line.startswith("!series_matrix_table_begin"):
                in_table = True
            elif line.startswith("!series_matrix_table_end"):
                in_table = False
            elif in_table:
                expr_lines.append(line.rstrip("\n"))

    # metadata
    meta = {"gsm": gsms}
    for row in char_rows:
        # each cell looks like "key: value"; infer key from first non-empty cell
        key = None
        for cell in row:
            if ":" in cell:
                key = cell.split(":", 1)[0].strip().lower()
                break
        if key is None:
            continue
        vals = [c.split(":", 1)[1].strip() if ":" in c else np.nan for c in row]
        meta[key] = vals
    meta_df = pd.DataFrame(meta)

    # expression table
    header = expr_lines[0].split("\t")
    header = [h.strip().strip('"') for h in header]
    rows = []
    index = []
    for ln in expr_lines[1:]:
        parts = ln.split("\t")
        if len(parts) < 2:
            continue
        index.append(parts[0].strip().strip('"'))
        rows.append([pd.to_numeric(p.strip().strip('"'), errors="coerce") for p in parts[1:]])
    expr = pd.DataFrame(rows, index=index, columns=header[1:])
    expr.index.name = "probe"
    return expr, meta_df


def load_probe_to_symbol() -> dict[str, str]:
    import gzip

    mapping: dict[str, str] = {}
    in_table = False
    id_idx = sym_idx = None
    opener = gzip.open if ANNOT_RAW.suffix == ".gz" else open
    with opener(ANNOT_RAW, "rt", encoding="latin-1") as fh:
        for line in fh:
            if line.startswith("!platform_table_begin"):
                in_table = True
                continue
            if line.startswith("!platform_table_end"):
                break
            if in_table:
                cols = line.rstrip("\n").split("\t")
                if id_idx is None:
                    id_idx = cols.index("ID")
                    sym_idx = cols.index("Symbol")
                    continue
                if len(cols) <= sym_idx:
                    continue
                probe, sym = cols[id_idx].strip(), cols[sym_idx].strip()
                if probe and sym and sym not in {"", "NA"}:
                    mapping[probe] = sym
    return mapping


def build_gene_matrix() -> pd.DataFrame:
    if GENE_MATRIX.exists() and META_CSV.exists():
        return pd.read_csv(GENE_MATRIX).set_index("gene_symbol")

    expr, meta_df = parse_series_matrix()
    mapping = load_probe_to_symbol()

    expr = expr[expr.index.isin(mapping)].copy()
    expr["gene_symbol"] = [mapping[p] for p in expr.index]
    # collapse probes to genes by max mean intensity (most informative probe)
    expr["_mean"] = expr.drop(columns=["gene_symbol"]).mean(axis=1)
    expr = expr.sort_values("_mean", ascending=False).drop_duplicates("gene_symbol", keep="first")
    gene_expr = expr.drop(columns=["_mean"]).set_index("gene_symbol")

    gene_expr.to_csv(GENE_MATRIX)
    meta_df.to_csv(META_CSV, index=False)
    return gene_expr


def build_clinical(meta_df: pd.DataFrame) -> pd.DataFrame:
    df = meta_df.copy()
    df.columns = [c.strip().lower() for c in df.columns]

    def find_col(keys):
        for c in df.columns:
            if any(k in c for k in keys):
                return c
        return None

    stage_col = find_col(["stage"])
    dfs_col = find_col(["disease_free_survival", "dfs)_(months", "dfs_(months", "dfs"])
    status_col = find_col(["status_of_dfs", "status"])
    size_col = find_col(["largest diameter", "diameter"])

    out = pd.DataFrame({"gsm": df["gsm"]})
    out["stage"] = df[stage_col].astype(str).str.strip() if stage_col else np.nan
    out["dfs_months"] = pd.to_numeric(df[dfs_col], errors="coerce") if dfs_col else np.nan
    out["dfs_event"] = pd.to_numeric(df[status_col], errors="coerce") if status_col else np.nan
    out["tumor_size"] = pd.to_numeric(df[size_col], errors="coerce") if size_col else np.nan
    out["stage_advanced"] = out["stage"].isin(ADVANCED_STAGES).astype(int)
    return out


# --------------------------------------------------------------------------------------
# Scoring
# --------------------------------------------------------------------------------------
def load_msigdb_gene_sets() -> dict[str, list[str]]:
    msig = gp.Msigdb()
    gmt_h = msig.get_gmt(category="h.all", dbver="2023.2.Hs") or {}
    gmt_r = msig.get_gmt(category="c2.cp.reactome", dbver="2023.2.Hs") or {}
    pool = {**gmt_h, **gmt_r}
    return {name: list(pool[name]) for name in MSIGDB_SETS if name in pool}


def run_ssgsea(expr: pd.DataFrame, gene_sets: dict[str, list[str]], gmt_path: Path) -> pd.DataFrame:
    present_genes = set(expr.index)
    data = expr.apply(pd.to_numeric, errors="coerce").fillna(0)
    gmt_lines = []
    for name, genes in gene_sets.items():
        present = [g for g in genes if g in present_genes]
        if len(present) >= 3:
            gmt_lines.append(f"{name}\tna\t" + "\t".join(present))
    gmt_path.write_text("\n".join(gmt_lines) + "\n", encoding="utf-8")

    res = gp.ssgsea(
        data=data,
        gene_sets=str(gmt_path),
        outdir=None,
        sample_norm_method="rank",
        no_plot=True,
        threads=4,
        verbose=False,
        min_size=3,
    )
    scores = res.res2d.pivot(index="Name", columns="Term", values="NES")
    scores.index.name = "gsm"
    return scores.reset_index()


def zscore_series(s: pd.Series) -> pd.Series:
    sd = s.std(ddof=0)
    return (s - s.mean()) / sd if sd else s * 0


def run_gse44001_ssgsea() -> pd.DataFrame:
    gene_expr = build_gene_matrix()
    meta_df = pd.read_csv(META_CSV)
    clin = build_clinical(meta_df)
    gene_sets = load_msigdb_gene_sets()

    scores = run_ssgsea(gene_expr, gene_sets, DATA / "GSE44001_gene_sets.gmt")
    for col in list(scores.columns):
        if col in MSIGDB_SETS:
            scores[f"z_{SHORT_NAMES.get(col, col)}"] = zscore_series(scores[col])

    merged = scores.merge(clin, on="gsm", how="left")
    merged.to_csv(RESULTS / "gse44001_ssgsea_scores.csv", index=False)
    return merged


def main():
    RESULTS.mkdir(parents=True, exist_ok=True)
    scores = run_gse44001_ssgsea()
    print(f"scored samples: {scores.shape[0]}; DFS events: {int(scores['dfs_event'].sum())}")
    print(f"stage counts: {scores['stage'].value_counts().to_dict()}")
    print(f"Saved to {RESULTS / 'gse44001_ssgsea_scores.csv'}")


if __name__ == "__main__":
    main()
