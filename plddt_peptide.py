#!/usr/bin/env python3
"""펩타이드(체인 B) 원자 평균 pLDDT (5개 모델) — 보고서 Table 1 / Fig. 4 수치 재현.
full_data_*.json 의 atom_chain_ids, atom_plddts 사용.  실행: python scripts/plddt_peptide.py
"""
import glob, json, os, csv
import numpy as np
ROOT = os.path.join(os.path.dirname(__file__), "..")
out = []
for name, folder in {"NRF2 ETGE": "ETGE", "p62 WT": "p62WT", "p62 pS349": "p62pS349"}.items():
    means, m0 = [], None
    for f in sorted(glob.glob(os.path.join(ROOT, "data", "af3", folder, "*_full_data_*.json"))):
        d = json.load(open(f))
        pl = np.array([p for c, p in zip(d["atom_chain_ids"], d["atom_plddts"]) if c == "B"])
        means.append(pl.mean())
        if m0 is None: m0 = pl
    out.append([name, round(np.mean(means), 2), round(np.std(means, ddof=1), 2), round(means[0], 2), round(m0.min(), 2), round(m0.max(), 2)])
    print(out[-1])
os.makedirs(os.path.join(ROOT, "results"), exist_ok=True)
with open(os.path.join(ROOT, "results", "peptide_plddt.csv"), "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f); w.writerow(["condition", "mean_5models", "sd", "mean_model0", "min_model0", "max_model0"]); w.writerows(out)
