"""Auxiliary counts quoted in the revision: RT+ histology (2.6) and max TGFB3 % expressing outside fibroblasts/CAFs (3.3)."""
import os, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
os.chdir(ROOT / "results" / "analysis")  # these scripts read/write their tables with paths relative to results/analysis
import sys, pandas as pd
import rigor_common as rc
m = rc.load_master(); rt = m[m.treatment_rt == 1]
h = rt.histologic_diagnosis.value_counts().rename_axis("histology").reset_index(name="n"); h.to_csv("rt_histology_counts.csv", index=False); print(h.to_string(), len(rt))
a = pd.read_csv("sc_tgfb_ligands_all3.csv")
rows = [dict(gene=g, max_pct_other=a[(a.gene == g) & (a.cell_type != "Fibroblast/CAF")].pct_expressing.max()) for g in ["TGFB1", "TGFB2", "TGFB3"]]
pd.DataFrame(rows).to_csv("sc_tgfb3_max_other.csv", index=False); print(rows)
