"""Gene overlap and cell counts: published SCC-only signatures vs signatures re-derived from all three samples."""
import os, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
os.chdir(ROOT / "results" / "analysis")  # these scripts read/write their tables with paths relative to results/analysis
import json, pandas as pd
pub = json.load(open(str(ROOT / "results/rigor/compartment_signatures.json")))["sets"]
v = json.load(open("sc_signatures_variants.json"))
rows = []
for c in ["Endothelial", "CAF", "Epithelial"]:
    a, b = pub[c]["response"], v["SCC_plus_ADC"][c]["response"]
    rows.append(dict(compartment=c, n_cells_scc_only=v["SCC_only_repro"][c]["n_cells"], n_cells_all3=v["SCC_plus_ADC"][c]["n_cells"],
                     n_genes_published=len(a), n_genes_all3=len(b), n_shared=len(set(a) & set(b)), n_changed=len(set(b) - set(a)),
                     n_genes_all3_noTGF=len(v["SCC_plus_ADC"][c]["response_noTGF"]), scc_repro_shared=len(set(v["SCC_only_repro"][c]["response"]) & set(a))))
t = pd.DataFrame(rows); t.to_csv("sc_signature_overlap.csv", index=False); print(t.to_string())
