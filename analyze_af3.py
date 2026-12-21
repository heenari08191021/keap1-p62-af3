#!/usr/bin/env python3
"""AF3 결과(ETGE / p62 WT / p62 pS349) 비교: ipTM, 계면 최소 PAE, 산성기/인산기-Arg 거리, Fig.3 생성.
실행(저장소 루트에서):  python scripts/analyze_af3.py
필요: numpy, matplotlib, biopython
"""
import glob, json, os, csv
import numpy as np
import matplotlib.pyplot as plt
from Bio.PDB import MMCIFParser

ROOT = os.path.join(os.path.dirname(__file__), "..")
COND = {"NRF2 ETGE": "ETGE", "p62 WT": "p62WT", "p62 pS349": "p62pS349"}
ARGS = (380, 415, 483)          # KEAP1 UniProt numbering (전장 서열을 입력했으므로 AF3 번호와 동일)
ARG_N = ("NE", "NH1", "NH2")    # 구아니디늄 질소
# 펩타이드(체인 B) 내 비교 대상 원자: ETGE=Glu79(7번)/Glu82(10번) 카르복실 O, WT=Ser(8번) OG/O, pS349=인산기 O
def target_atoms(name, B):
    res = {r.id[1]: r for r in B}
    if name == "NRF2 ETGE":
        return [a for k in (7, 10) for a in res[k] if a.get_id() in ("OE1", "OE2")]
    if name == "p62 pS349":
        return [a for a in res[8] if a.get_id() in ("O1P", "O2P", "O3P")]
    return [a for a in res[8] if a.get_id() in ("OG", "O")]

rows, ip, dist = [], {}, {}
for name, folder in COND.items():
    d = os.path.join(ROOT, "data", "af3", folder)
    sc = sorted(glob.glob(os.path.join(d, "*_summary_confidences_*.json")))
    ip[name] = [json.load(open(f))["iptm"] for f in sc]
    pae0 = json.load(open(sc[0]))["chain_pair_pae_min"]
    D = []
    for cif in sorted(glob.glob(os.path.join(d, "*_model_*.cif"))):
        m = MMCIFParser(QUIET=True).get_structure("x", cif)[0]
        A, B = m["A"], m["B"]
        t = target_atoms(name, B)
        D.append([min(np.linalg.norm(a.coord - b.coord) for a in A[k] if a.get_id() in ARG_N for b in t) for k in ARGS])
    dist[name] = np.array(D)
    rows.append([name, len(ip[name]), round(np.mean(ip[name]), 3), round(np.std(ip[name], ddof=1), 3),
                 pae0[0][1], pae0[1][0], *np.round(dist[name].mean(0), 2)])

os.makedirs(os.path.join(ROOT, "results"), exist_ok=True)
with open(os.path.join(ROOT, "results", "af3_summary.csv"), "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["condition", "n_models", "ipTM_mean", "ipTM_sd", "PAEmin_AtoB_model0", "PAEmin_BtoA_model0",
                "dist_Arg380_A", "dist_Arg415_A", "dist_Arg483_A"])
    w.writerows(rows)
for r in rows: print(r)

plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
cols = ["#4C72B0", "#BBBBBB", "#C44E52"]
fig, ax = plt.subplots(1, 2, figsize=(9, 3.6))
for i, n in enumerate(COND):
    ax[0].bar(i, np.mean(ip[n]), yerr=np.std(ip[n], ddof=1), capsize=3, color=cols[i], edgecolor="k", lw=.6, width=.6)
    ax[0].text(i, np.mean(ip[n]) + 0.03, f"{np.mean(ip[n]):.2f}", ha="center")
ax[0].set_xticks(range(3)); ax[0].set_xticklabels(["NRF2\nETGE", "p62\nWT", "p62\npS349"])
ax[0].set_ylim(0, 1.05); ax[0].set_ylabel("Interface ipTM"); ax[0].axhline(.8, ls="--", c="gray", lw=.8)
ax[0].set_title("(a) ipTM (mean ± SD, 5 models)", fontsize=10)
lab = {"NRF2 ETGE": "ETGE (Glu79/Glu82 carboxylate O)", "p62 WT": "p62 WT (Ser8 OG/O)", "p62 pS349": "p62 pS349 (phosphate O)"}
w = .26
for j, n in enumerate(COND):
    ax[1].bar(np.arange(3) + (j - 1) * w, dist[n].mean(0), w, yerr=dist[n].std(0, ddof=1), capsize=2,
              color=cols[j], edgecolor="k", lw=.6, label=lab[n])
ax[1].axhline(4, ls="--", c="gray", lw=.8); ax[1].set_xticks(range(3)); ax[1].set_xticklabels([f"Arg{k}" for k in ARGS])
ax[1].set_ylabel("Min. distance to Arg guanidinium N (Å)"); ax[1].legend(frameon=False, fontsize=7.5, loc="upper left")
ax[1].set_ylim(0, 14); ax[1].set_title("(b) Acidic/phospho group – Arg distances", fontsize=10)
plt.tight_layout(); plt.savefig(os.path.join(ROOT, "figures", "fig_results.png"), dpi=300)
