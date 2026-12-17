#!/usr/bin/env python3
"""Exact Spearman tests for Figs. 2 and 3 (soil chemistry, SPAD): genotype means against domestication rank, per treatment.
Ties in the ranking (two genotypes in three classes) -> P from all 3,628,800 orderings of the ten values (two-sided).
Writes results/soil_plant_spearman_exact.csv."""
import numpy as np, pandas as pd
from itertools import permutations
from scipy import stats
G = [f"G{i}" for i in range(1, 11)]; rank = np.array([0, 0, 1, 1, 2, 3, 3, 4, 5, 6], float)
rx = stats.rankdata(rank); rx = rx - rx.mean(); PERM = np.array(list(permutations(range(10))), dtype=np.int8)
def exact(y):
    ry = stats.rankdata(y); ry = ry - ry.mean(); den = np.sqrt((rx ** 2).sum() * (ry ** 2).sum()); r = (rx * ry).sum() / den
    return r, float((np.abs((ry[PERM] * rx).sum(1) / den) >= abs(r) - 1e-12).mean())
soil = pd.read_csv("data/soil_data.csv", index_col=0); soil = soil[soil["Class."] != "Bulk"]
plant = pd.read_csv("data/plant_data.csv", index_col=0); plant = plant[plant["Class"].str.strip() != "Bulk"]
rows = []
for df, col, var in ((soil, "Iron.Fe.", "Fe"), (soil, "Manganese.Mn..", "Mn"), (soil, "Ammonium.Nitrogen", "NH4"), (soil, "Nitrate.Nitrogen.NO3N.", "NO3"), (plant, "SPAD", "SPAD")):
    for t in ("Control", "Flooding"):
        d = df[df.Treatment == t]; y = d.groupby("Genotype")[col].mean().reindex(G).to_numpy(); r, p = exact(y)
        rows.append(dict(variable=var, Treatment=t, n_pots=int(d[col].notna().sum()), rho=r, P_exact=p, means="; ".join(f"{v:.2f}" for v in y)))
R = pd.DataFrame(rows); R.to_csv("results/soil_plant_spearman_exact.csv", index=False); print(R.drop(columns="means").round(4).to_string(index=False))
