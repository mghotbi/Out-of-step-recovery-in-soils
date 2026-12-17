#!/usr/bin/env python3
"""Exact Spearman tests for Fig. 4 (community shift and richness against domestication rank).
The domestication ranking has ties (two genotypes in three of the classes), so the P value is obtained by enumerating all 3,628,800
orderings of the ten genotype values (two-sided: share with |rho| at least as large as observed), not from the t approximation.
Usage (from the repository root, after analysis/R/01_microbiome.R): python analysis/python/02_exact_spearman_microbiome.py
-> results/microbiome_spearman_exact.csv"""
import numpy as np, pandas as pd
from itertools import permutations
from scipy import stats
G = [f"G{i}" for i in range(1, 11)]; rank = np.array([0, 0, 1, 1, 2, 3, 3, 4, 5, 6], float)
rx = stats.rankdata(rank); rx = rx - rx.mean(); PERM = np.array(list(permutations(range(10))), dtype=np.int8)          # 3,628,800 x 10
def exact(y):
    ry = stats.rankdata(y); ry = ry - ry.mean(); den = np.sqrt((rx ** 2).sum() * (ry ** 2).sum()); r = (rx * ry).sum() / den
    allr = (ry[PERM] * rx).sum(1) / den; return r, float((np.abs(allr) >= abs(r) - 1e-12).mean()), stats.spearmanr(rank, y)[1]
rows = []
sh = pd.read_csv("results/microbiome_shift.csv")
for m in ["16S", "ITS", "nosZ", "acdS"]:
    r, p, pt = exact(sh[m].to_numpy()); rows.append(dict(panel="b", quantity=f"community shift, {m}", rho=r, P_exact=p, P_t_approx=pt))
ri = pd.read_csv("results/microbiome_richness.csv")
for m, pan in (("16S", "c"), ("nosZ", "d"), ("acdS", "e"), ("ITS", "-")):
    for t in ("control", "flooding"):
        y = ri[(ri.marker == m) & (ri.Treatment == t)].groupby("Genotype").richness.mean().reindex(G).to_numpy(); r, p, pt = exact(y)
        rows.append(dict(panel=pan if t == "control" else "-", quantity=f"richness, {m}, {t}", rho=r, P_exact=p, P_t_approx=pt, means="; ".join(f"{v:.0f}" for v in y)))
R = pd.DataFrame(rows); R.to_csv("results/microbiome_spearman_exact.csv", index=False); pd.set_option("display.width", 250); print(R.drop(columns=["means"]).round(4).to_string(index=False))
