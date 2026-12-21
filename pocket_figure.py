#!/usr/bin/env python3
"""포켓 확대 그림(Fig.5): KEAP1 Arg380/415/483 측쇄와 펩타이드 산성기/인산기, 주요 N–O 거리.
세 모델(model_0)을 Kelch Cα로 정렬해 같은 시점에서 비교.  실행: python scripts/pocket_figure.py
"""
import glob, os, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from Bio.PDB import MMCIFParser, Superimposer

ROOT = os.path.join(os.path.dirname(__file__), "..")
CONDS = [("NRF2 ETGE", "ETGE"), ("p62 WT", "p62WT"), ("p62 pS349", "p62pS349")]
ELEV, AZIM = (float(sys.argv[1]), float(sys.argv[2])) if len(sys.argv) > 2 else (20, 40)
ARG = {380: "R380", 415: "R415", 483: "R483"}
ARGN = ("NE", "NH1", "NH2")
COL = {"C": "#9a9a9a", "N": "#3050f8", "O": "#e8312a", "P": "#ff8c00", "S": "#d4b000"}

def load(folder):
    cif = sorted(glob.glob(os.path.join(ROOT, "data", "af3", folder, "*_model_0.cif")))[0]
    return MMCIFParser(QUIET=True).get_structure("x", cif)[0]

def site_atoms(name, B):
    r = {x.id[1]: x for x in B}
    if name == "NRF2 ETGE":   s1, s2, n1, n2 = r[7], r[10], "E79", "E82"
    elif name == "p62 WT":    s1, s2, n1, n2 = r[8], r[11], "S349", "E352"
    else:                     s1, s2, n1, n2 = r[8], r[11], "pS349", "E352"
    f1 = ("OE1", "OE2") if name == "NRF2 ETGE" else (("O1P", "O2P", "O3P") if name == "p62 pS349" else ("OG",))
    f2 = ("OE1", "OE2")
    return ([a for a in s1 if a.get_id() in f1], [a for a in s2 if a.get_id() in f2], n1, n2, s1, s2)

ref = load("ETGE")
refCA = [r["CA"] for r in ref["A"] if 330 <= r.id[1] <= 609 and "CA" in r]
def aligned(model):
    ca = [r["CA"] for r in model["A"] if 330 <= r.id[1] <= 609 and "CA" in r]
    sup = Superimposer(); sup.set_atoms(refCA, ca); sup.apply(list(model.get_atoms()))
    return model

def bonds(atoms):
    out = []
    for i, a in enumerate(atoms):
        for b in atoms[i + 1:]:
            if np.linalg.norm(a.coord - b.coord) < 1.9 and a.get_parent() is b.get_parent() or \
               (np.linalg.norm(a.coord - b.coord) < 1.6 and a.get_parent() is not b.get_parent()
                and {a.get_id(), b.get_id()} == {"C", "N"}):
                out.append((a, b))
    return out

fig = plt.figure(figsize=(12.5, 3.6))
for k, (name, folder) in enumerate(CONDS):
    m = aligned(load(folder)); A, B = m["A"], m["B"]
    s1, s2, n1, n2, r1, r2 = site_atoms(name, B)
    pocket_pep = [r for r in B if r.id[1] in ({6, 7, 8, 9, 10, 11} if name != "NRF2 ETGE" else {6, 7, 8, 9, 10})]
    arg_atoms = [a for k_ in ARG for a in A[k_] if a.get_id() not in ("N", "C", "O", "CA")]
    pep_atoms = [a for r in pocket_pep for a in r if a.element != "H"]
    allat = arg_atoms + pep_atoms
    ctr = np.mean([a.coord for a in arg_atoms], axis=0)
    ax = fig.add_subplot(1, 3, k + 1, projection="3d")
    for a, b in bonds(allat):
        ax.plot(*zip(a.coord - ctr, b.coord - ctr), color="#c9a227" if a.get_parent().get_parent().id == "B" else "#7a8fb5", lw=2.2, solid_capstyle="round")
    for a in allat:
        ax.scatter(*(a.coord - ctr), s=26, color=COL.get(a.element, "k"), edgecolor="k", linewidth=.3, depthshade=False)
    # 거리선: Arg380–site2, Arg415/483–site1
    for num, targets in ((380, s2), (415, s1), (483, s1)):
        best = min(((np.linalg.norm(a.coord - t.coord), a, t) for a in A[num] if a.get_id() in ARGN for t in targets), key=lambda x: x[0])
        d, a, t = best
        ax.plot(*zip(a.coord - ctr, t.coord - ctr), ls="--" if d <= 3.6 else ":", color="k" if d <= 3.6 else "gray", lw=1.2)
        mid = (a.coord + t.coord) / 2 - ctr
        ax.text(*mid, f"{d:.1f}", fontsize=8, ha="center", va="center", color="k" if d <= 3.6 else "gray",
                bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=.85))
        cz = A[num]["CZ"].coord - ctr; u = cz / np.linalg.norm(cz)
        ax.text(*(cz + 3.2 * u), ARG[num], fontsize=9, fontweight="bold", color="#2b3f78", ha="center")
    for sa, nn in ((s1, n1), (s2, n2)):
        c = np.mean([a.coord for a in sa], axis=0) - ctr; u = c / np.linalg.norm(c)
        ax.text(*(c + np.array([0, 0, -3.0]) + 1.2 * np.array([-u[0], -u[1], 0])), nn, fontsize=9, fontweight="bold", color="#8a6d00", ha="center")
    ax.set_title(name, fontsize=11)
    ax.view_init(elev=ELEV, azim=AZIM); ax.set_axis_off()
    lim = 8.5; ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_zlim(-lim, lim); ax.set_box_aspect((1, 1, 1), zoom=1.45)
fig.subplots_adjust(left=0.02, right=0.98, bottom=-0.14, top=0.98, wspace=-0.06)
out = os.path.join(ROOT, "figures", "fig5_pocket_closeup.png")
plt.savefig(out, dpi=300, bbox_inches="tight", pad_inches=0.25); from PIL import Image, ImageChops
im = Image.open(out).convert("RGB"); bb = ImageChops.difference(im, Image.new("RGB", im.size, (255, 255, 255))).getbbox()
im.crop((max(bb[0]-30, 0), max(bb[1]-30, 0), min(bb[2]+30, im.size[0]), min(bb[3]+30, im.size[1]))).save(out)
print("saved", out)
