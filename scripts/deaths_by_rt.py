"""Table 1 'Deaths' row: OS events among the 281 PFS-analytic patients by radiotherapy status (load_analytic path)."""
import os, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
os.chdir(ROOT / "results" / "analysis")  # these scripts read/write their tables with paths relative to results/analysis
import importlib.util, pandas as pd
R = str(ROOT) + "/"
spec = importlib.util.spec_from_file_location("t3", R + "scripts/reanalysis_tier3.py"); t3 = importlib.util.module_from_spec(spec); spec.loader.exec_module(t3)
d = t3.load_analytic(); d = d[d.PFS_time > 0].copy(); d["OS_event"] = pd.to_numeric(d.os_event, errors="coerce")
grp = d.rt.where(d.rt.isin(["Yes", "No"]), "Unknown").map({"Yes": "RT+", "No": "RT-", "Unknown": "RT status unknown"})
rows = []
for g in ["RT+", "RT-", "RT status unknown"]:
    s = d[grp == g]; rows.append(dict(group=g, n=len(s), deaths=int(s.OS_event.sum()), pct=100 * s.OS_event.sum() / len(s)))
rows.append(dict(group="Total", n=len(d), deaths=int(d.OS_event.sum()), pct=100 * d.OS_event.sum() / len(d)))
t = pd.DataFrame(rows); t["cell"] = t.apply(lambda r: f"{r.deaths} ({r.pct:.1f})", axis=1); t.to_csv("deaths_by_rt.csv", index=False); print(t.to_string())
