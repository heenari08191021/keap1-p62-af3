#!/usr/bin/env python3
"""
AlphaFold Server(AF3) 결과 비교: ipTM 막대그래프 + 계면 거리 히트맵 + 인산기-Arg 거리.

사용법
  python af3_analysis.py --demo                 # 형식 확인용 (가짜 수치, 제출 금지)
  python af3_analysis.py --config jobs.json     # 실제 결과

jobs.json 예시
{
  "kelch_offset": 320,          # Kelch 구간을 321부터 잘라 넣었다면 320 (AF3 번호 + offset = UniProt 번호)
  "kelch_chain": "A",
  "pep_chain": "B",
  "jobs": {
    "NRF2 ETGE":   {"folder": "fold_etge"},
    "NRF2 DLG":    {"folder": "fold_dlg"},
    "p62 WT":      {"folder": "fold_p62wt"},
    "p62 pS349":   {"folder": "fold_p62ps349"},
    "p62 S349A":   {"folder": "fold_p62s349a"},
    "Designed":    {"folder": "fold_design"}
  }
}
folder 안에는 서버에서 받은 *_model_0.cif ~ model_4.cif, *_summary_confidences_0~4.json 이 있어야 함.
"""
import argparse, glob, json, os
import numpy as np
import matplotlib.pyplot as plt

# 양전하/극성 포켓 잔기 (UniProt 번호 기준). 반드시 3WDZ 논문/구조로 확인 후 수정할 것.
POCKET = [363, 380, 382, 414, 415, 483, 508, 525, 530, 555, 556, 572, 577, 602]
ARG_KEY = [380, 415, 483]
ARG_ATOMS = ("NE", "NH1", "NH2")
PHOS_ATOMS = ("O1P", "O2P", "O3P")  # SEP(phosphoserine)의 인산 산소

plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})


def load_scores(folder):
    """모델 5개의 (ipTM, pTM) 배열 반환."""
    rows = []
    for f in sorted(glob.glob(os.path.join(folder, "*summary_confidences_*.json"))):
        d = json.load(open(f))
        rows.append((d["iptm"], d["ptm"]))
    return np.array(rows)


def pocket_distances(cif, kelch_chain, pep_chain, offset):
    """포켓 잔기별 펩타이드까지 최소 거리(Å), 그리고 인산 산소-Arg 질소 최소 거리."""
    from Bio.PDB import MMCIFParser
    model = MMCIFParser(QUIET=True).get_structure("m", cif)[0]
    pep_atoms = list(model[pep_chain].get_atoms())
    res_min, phos_arg = {}, {}
    for r in model[kelch_chain]:
        num = r.id[1] + offset
        if num in POCKET:
            res_min[num] = min(np.linalg.norm(a.coord - b.coord) for a in r for b in pep_atoms)
        if num in ARG_KEY:
            ds = [np.linalg.norm(a.coord - b.coord)
                  for a in r if a.get_id() in ARG_ATOMS
                  for b in pep_atoms if b.get_id() in PHOS_ATOMS]
            phos_arg[num] = min(ds) if ds else np.nan
    return res_min, phos_arg


def collect_real(cfg):
    names, scores, dist, phos = [], [], [], []
    for name, j in cfg["jobs"].items():
        names.append(name)
        scores.append(load_scores(j["folder"]))
        cif = sorted(glob.glob(os.path.join(j["folder"], "*model_0.cif")))[0]  # 최고 순위 모델
        rm, pa = pocket_distances(cif, cfg.get("kelch_chain", "A"), cfg.get("pep_chain", "B"), cfg["kelch_offset"])
        dist.append([rm.get(r, np.nan) for r in POCKET])
        phos.append([pa.get(r, np.nan) for r in ARG_KEY])
    return names, scores, np.array(dist), np.array(phos)


def collect_demo():
    rng = np.random.default_rng(0)
    names = ["NRF2 ETGE", "NRF2 DLG", "p62 WT", "p62 pS349", "p62 S349A", "Designed"]
    scores = [np.column_stack([rng.uniform(.5, .9, 5), rng.uniform(.5, .9, 5)]) for _ in names]
    dist = rng.uniform(2.5, 9, (len(names), len(POCKET)))
    phos = rng.uniform(2.6, 8, (len(names), len(ARG_KEY)))
    return names, scores, dist, phos


def plot_all(names, scores, dist, phos, tag=""):
    colors = ["#4C72B0", "#8FAADC", "#BBBBBB", "#C44E52", "#E8A0A2", "#55A868"]
    # (a) ipTM
    fig, ax = plt.subplots(figsize=(6, 3.6))
    m = [s[:, 0].mean() for s in scores]
    sd = [s[:, 0].std(ddof=1) if len(s) > 1 else 0 for s in scores]
    ax.bar(names, m, yerr=sd, capsize=3, color=colors[:len(names)], edgecolor="k", linewidth=.6)
    for i, s in enumerate(scores):
        ax.scatter([i] * len(s), s[:, 0], s=10, color="k", zorder=3)
    ax.set_ylabel("ipTM (mean ± SD, 5 models)")
    ax.set_ylim(0, 1)
    ax.set_title(f"KEAP1 Kelch – peptide interface confidence {tag}")
    plt.xticks(rotation=30, ha="right")
    fig.tight_layout(); fig.savefig("fig_iptm.png", dpi=300)

    # (b) 포켓 잔기-펩타이드 최소거리 히트맵
    fig, ax = plt.subplots(figsize=(7, 3.4))
    im = ax.imshow(dist, cmap="viridis_r", vmin=2, vmax=10, aspect="auto")
    ax.set_xticks(range(len(POCKET))); ax.set_xticklabels([f"{r}" for r in POCKET], rotation=60)
    ax.set_yticks(range(len(names))); ax.set_yticklabels(names)
    ax.set_xlabel("KEAP1 residue (UniProt numbering)")
    ax.set_title(f"Minimum distance to bound peptide (Å) {tag}")
    fig.colorbar(im, ax=ax, label="Å")
    fig.tight_layout(); fig.savefig("fig_pocket_heatmap.png", dpi=300)

    # (c) 인산기 산소 - Arg 질소 거리 (pS349 vs 나머지; 인산기 없는 펩타이드는 NaN)
    fig, ax = plt.subplots(figsize=(4.6, 3.4))
    w = 0.25
    for k, r in enumerate(ARG_KEY):
        ax.bar(np.arange(len(names)) + (k - 1) * w, phos[:, k], w, label=f"Arg{r}")
    ax.axhline(4.0, ls="--", c="gray", lw=.8)  # 염다리 기준(~4 Å)
    ax.set_xticks(range(len(names))); ax.set_xticklabels(names, rotation=30, ha="right")
    ax.set_ylabel("Phosphate O – Arg N (Å)")
    ax.legend(frameon=False)
    ax.set_title(f"Salt-bridge geometry {tag}")
    fig.tight_layout(); fig.savefig("fig_phos_arg.png", dpi=300)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--demo", action="store_true")
    ap.add_argument("--config")
    a = ap.parse_args()
    if a.demo:
        plot_all(*collect_demo(), tag="[DEMO - NOT REAL DATA]")
    else:
        plot_all(*collect_real(json.load(open(a.config))))
    print("saved: fig_iptm.png, fig_pocket_heatmap.png, fig_phos_arg.png")
