#!/usr/bin/env python3
"""Figures 2-4: soil redox chemistry, leaf chlorophyll and the rhizosphere microbiome along the domestication gradient.
Usage (from the repository root): python analysis/python/03_figures.py  ->  figures/Fig2_soil_redox.*, figures/Fig3_leaf_chlorophyll.*, figures/Fig4_rhizosphere_microbiome.*
Style: Arial 7 pt (ticks 6.5 pt), lowercase bold panel letters 8 pt; text, axes and reference lines black; control black open circles,
flooding blue filled circles; x axis = the ten genotypes in domestication order, grouped by class (colour tiles, class abbreviations).
Statistics drawn in the panels are exact Spearman correlations of genotype means with domestication rank (soil_plant_spearman_exact.csv,
microbiome_spearman_exact.csv) and the exact PERMANOVA tests of the re-analysis (microbiome_variance_partition.csv); conventions go in the legends."""
import numpy as np, pandas as pd, matplotlib as mpl, matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.interpolate import PchipInterpolator
import figstyle as S
S.apply(); MM = S.MM; INK = "#000000"; BLUE = "#2F6DB5"; FS, FT = 7, 6.5
mpl.rcParams.update({"font.size": FS, "axes.labelsize": FS, "xtick.labelsize": FT, "ytick.labelsize": FT, "legend.fontsize": FS,
                     "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.2, "ytick.major.size": 2.2,
                     "hatch.linewidth": 0.6, "hatch.color": INK})
G = S.ORDER; CL = [S.CLASS_OF[g] for g in G]; rank = np.array([S.RANK[c] for c in CL]); gcol = [S.CLASS_COL[c] for c in CL]
ABBR = ["WP", "WR", "ML", "AL", "IL", "MI", "CH"]
xpos = np.arange(10) + np.cumsum(np.r_[0, np.diff(rank) > 0]) * 0.5            # genotypes, with a gap between classes
cx = np.array([xpos[rank == k].mean() for k in range(7)])
TRT = {"Control": dict(c=INK, fc="white"), "Flooding": dict(c=BLUE, fc=BLUE)}
def pfmt(p): return "P < 0.001" if p < 0.001 else f"P = {p:.3f}" if p < 0.1 else f"P = {p:.2f}"
def rtxt(r, p): return f"ρ = {r:+.2f}, {pfmt(p)}".replace("-", "−")
def letter(fig, ax, s, dx=-9.0):
    fig.text(ax.get_position().x0 + dx * MM / fig.get_figwidth(), ax.get_position().y1 + 2.2 * MM / fig.get_figheight(), s, fontsize=8, fontweight="bold", ha="left", va="bottom")
def genotype_axis(ax, labels=False, xlabel=True, lfs=5.5):
    """x axis: class tiles under the genotypes, class abbreviations below, no spine."""
    ax.spines["bottom"].set_visible(False); ax.set_xticks([]); ax.set_xlim(xpos[0] - 0.7, xpos[-1] + 0.7); tr = ax.get_xaxis_transform()
    for k in range(7):
        xs = xpos[rank == k]; ax.add_patch(plt.Rectangle((xs.min() - 0.42, -0.055), xs.max() - xs.min() + 0.84, 0.045, transform=tr, color=S.CLASS_COL[S.CLASSES[k]], lw=0, clip_on=False))
        if labels: ax.text(cx[k], -0.085, ABBR[k], transform=tr, ha="center", va="top", fontsize=lfs)
    if xlabel: ax.text(0.5, -0.2 if labels else -0.1, XLAB, transform=ax.transAxes, ha="center", va="top", fontsize=FS)
XLAB = "Genotypes"
def means(df, col, trt):
    g = df[df.Treatment == trt].groupby("Genotype")[col]; return g.mean().reindex(G).to_numpy(), g.sem().reindex(G).to_numpy()
def save(fig, stem):
    for ext in ("pdf", "png"): fig.savefig(f"figures/{stem}.{ext}", dpi=600 if ext == "png" else None)
    print(stem)

# ---------- data
soil = pd.read_csv("data/soil_data.csv", index_col=0); soil = soil[soil["Class."] != "Bulk"]
plant = pd.read_csv("data/plant_data.csv", index_col=0); plant = plant[plant["Class"].str.strip() != "Bulk"]
GP = pd.read_csv("results/soil_plant_gam_predictions.csv"); EX23 = pd.read_csv("results/soil_plant_spearman_exact.csv").set_index(["variable", "Treatment"])
tx = np.linspace(xpos[0] - 0.25, xpos[-1] + 0.25, 300); trk = PchipInterpolator(cx, np.arange(7), extrapolate=True)(tx)
rng = np.random.default_rng(3)

def series(ax, df, col, var, trt, off):
    st = TRT[trt]; q = EX23.loc[(var, trt)]; sig = q.P_exact < 0.05
    g = GP[(GP.variable == var) & (GP.Treatment == trt)]; f, lo, hi = (np.interp(trk, g["rank"], g[k]) for k in ("fit", "lo", "hi"))
    ax.fill_between(tx, lo, hi, color=st["c"], alpha=0.10, lw=0, zorder=0.5)
    ax.plot(tx, f, color=st["c"], lw=1.0, ls="-" if sig else (0, (3, 2)), zorder=2)
    d = df[(df.Treatment == trt) & df[col].notna()]; XG = dict(zip(G, xpos))
    ax.scatter(d.Genotype.map(XG) + off + rng.uniform(-0.07, 0.07, len(d)), d[col], s=1.6, color=st["c"], alpha=0.35, lw=0, zorder=1)
    y, e = means(df, col, trt); ax.errorbar(xpos + off, y, e, fmt="none", ecolor=st["c"], elinewidth=0.6, capsize=0, zorder=3)
    ax.scatter(xpos + off, y, s=10, facecolor=st["fc"], edgecolor=st["c"], lw=0.7, zorder=4)
def stat_rows(ax, var, x=0.0, y=1.15, dy=0.095):
    for k, t in enumerate(("Control", "Flooding")):
        q = EX23.loc[(var, t)]; yy = y - dy * k
        ax.scatter([x + 0.02], [yy], s=9, transform=ax.transAxes, facecolor=TRT[t]["fc"], edgecolor=TRT[t]["c"], lw=0.7, clip_on=False)
        ax.text(x + 0.06, yy, rtxt(q.rho, q.P_exact), transform=ax.transAxes, ha="left", va="center", fontsize=FT)
def key(fig, y, x=0.5):
    h = [Line2D([], [], color=TRT[t]["c"], lw=1.0, marker="o", ms=3.2, mfc=TRT[t]["fc"], mec=TRT[t]["c"], mew=0.7, label=t) for t in TRT]
    fig.legend(handles=h, loc="center", ncol=2, bbox_to_anchor=(x, y), handlelength=2.0, columnspacing=1.8, borderpad=0, handletextpad=0.5)

# ---------- Fig. 2: soil redox chemistry (160 x 56 mm)
fig = plt.figure(figsize=(160 * MM, 50 * MM)); gs = fig.add_gridspec(1, 4, left=0.065, right=0.995, top=0.77, bottom=0.235, wspace=0.42)
SOIL = [("Iron.Fe.", "Fe", "Extractable Fe (mg kg$^{-1}$)", (0, 650), [0, 200, 400, 600]),
        ("Manganese.Mn..", "Mn", "Extractable Mn (mg kg$^{-1}$)", (0, 250), [0, 100, 200]),
        ("Ammonium.Nitrogen", "NH4", "NH$_4^+$–N (mg kg$^{-1}$)", (0, 16), [0, 5, 10, 15]),
        ("Nitrate.Nitrogen.NO3N.", "NO3", "NO$_3^-$–N (mg kg$^{-1}$)", (0, 12.5), [0, 4, 8, 12])]
for k, (col, var, yl, ylim, ticks) in enumerate(SOIL):
    ax = fig.add_subplot(gs[0, k])
    for t, off in (("Control", -0.15), ("Flooding", 0.15)): series(ax, soil, col, var, t, off)
    ax.set_ylim(*ylim); ax.set_yticks(ticks); ax.spines["left"].set_bounds(ticks[0], ticks[-1]); ax.set_ylabel(yl, labelpad=1.5)
    genotype_axis(ax, labels=True, xlabel=False); stat_rows(ax, var); letter(fig, ax, "abcd"[k], -9.5)
fig.text(0.53, 0.03, XLAB, ha="center", va="bottom", fontsize=FS); key(fig, 0.955, 0.53); save(fig, "Fig2_soil_redox")

# ---------- Fig. 3: SPAD (93 x 52 mm)
fig = plt.figure(figsize=(93 * MM, 50 * MM)); ax = fig.add_axes([0.13, 0.2, 0.85, 0.66])
for t, off in (("Control", -0.15), ("Flooding", 0.15)): series(ax, plant, "SPAD", "SPAD", t, off)
ax.set_ylim(10, 45); ax.set_yticks([10, 20, 30, 40]); ax.spines["left"].set_bounds(10, 40); ax.set_ylabel("Leaf chlorophyll (SPAD)", labelpad=1.5)
genotype_axis(ax, labels=True, xlabel=False); fig.text(0.555, 0.015, XLAB, ha="center", va="bottom", fontsize=FS)
for k, t in enumerate(("Control", "Flooding")):
    q = EX23.loc[("SPAD", t)]; yy = 1.10 - 0.085 * k
    ax.plot([0.0, 0.06], [yy, yy], transform=ax.transAxes, color=TRT[t]["c"], lw=1.0, clip_on=False)
    ax.scatter([0.03], [yy], s=10, transform=ax.transAxes, facecolor=TRT[t]["fc"], edgecolor=TRT[t]["c"], lw=0.7, clip_on=False, zorder=5)
    ax.text(0.085, yy, t, transform=ax.transAxes, ha="left", va="center", fontsize=FS); ax.text(0.3, yy, rtxt(q.rho, q.P_exact), transform=ax.transAxes, ha="left", va="center", fontsize=FS)
save(fig, "Fig3_leaf_chlorophyll")

# ---------- Fig. 4: microbiome (160 x 100 mm)
EX = pd.read_csv("results/microbiome_spearman_exact.csv").set_index("quantity"); RI = pd.read_csv("results/microbiome_richness.csv")
VP = pd.read_csv("results/microbiome_variance_partition.csv").set_index("marker"); SH = pd.read_csv("results/microbiome_shift.csv").set_index("Genotype").reindex(G)
fig = plt.figure(figsize=(160 * MM, 92 * MM))
top = fig.add_gridspec(1, 3, left=0.075, right=0.995, top=0.93, bottom=0.62, wspace=0.36)
bot = fig.add_gridspec(1, 2, left=0.155, right=0.995, top=0.45, bottom=0.1, wspace=0.36, width_ratios=[1.2, 1])
def by_genotype(ax, y, e, key_, ylab, ymax, ticks):
    q = EX.loc[key_]; sig = q.P_exact < 0.05; b = np.polyfit(rank, y, 1); xr = np.array([-0.25, 6.25])
    ax.plot(PchipInterpolator(np.arange(7), cx, extrapolate=True)(xr), np.polyval(b, xr), color=INK, lw=0.8, ls="-" if sig else (0, (3, 2)), zorder=1)
    if e is not None: ax.errorbar(xpos, y, e, fmt="none", ecolor=gcol, elinewidth=0.7, zorder=2)
    ax.scatter(xpos, y, s=14, c=gcol, edgecolor=INK, lw=0.4, zorder=3)
    ax.set_ylim(0, ymax); ax.set_yticks(ticks); ax.spines["left"].set_bounds(ticks[0], ticks[-1]); ax.set_ylabel(ylab, labelpad=1.5)
    ax.text(0.03, 1.03, rtxt(q.rho, q.P_exact), transform=ax.transAxes, ha="left", va="bottom", fontsize=FT)
for k, (m, ylab, ymax, ticks) in enumerate((("16S", "16S richness (ASVs)", 3000, [0, 1000, 2000, 3000]),
                                             ("nosZ", "$\\it{nosZ}$ richness (ASVs)", 400, [0, 100, 200, 300, 400]),
                                             ("acdS", "$\\it{acdS}$ richness (ASVs)", 200, [0, 50, 100, 150, 200]))):
    a = RI[(RI.marker == m) & (RI.Treatment == "control")].groupby("Genotype").richness
    ax = fig.add_subplot(top[0, k]); by_genotype(ax, a.mean().reindex(G).to_numpy(), a.sem().reindex(G).to_numpy(), f"richness, {m}, control", ylab, ymax, ticks)
    genotype_axis(ax, labels=True, xlabel=(k == 1)); letter(fig, ax, "abc"[k], -11)
# d: variance partition
ax = fig.add_subplot(bot[0, 0])
TERMS = [("flooding", "Flooding", BLUE, "flooding_P_within_genotype"), ("class", "Domestication class", "#333333", "class_P_exact"),
         ("class_x_flooding", "Class × flooding", "#A6A6A6", "class_x_flooding_P_exact")]
MK = ["16S", "ITS", "nosZ", "acdS"]
for r, m in enumerate(MK):
    left = 0
    for t, nm, colr, pc in TERMS:
        v = 100 * VP.loc[m, f"{t}_R2"]; sig = VP.loc[m, pc] < 0.05
        ax.barh(r, v, left=left, height=0.62, color=colr if sig else "white", edgecolor=colr, lw=0.7, hatch=None if sig else "//////", hatchcolor=colr)
        left += v
ax.set_yticks(range(4)); ax.set_yticklabels(["Bacteria and\narchaea (16S)", "Fungi (ITS)", "$\\it{nosZ}$", "$\\it{acdS}$"]); ax.invert_yaxis(); ax.tick_params(axis="y", length=0)
ax.set_xlim(0, 50); ax.set_xticks([0, 10, 20, 30, 40, 50]); ax.set_xlabel("Variation in community composition explained (%)", labelpad=2); ax.spines["left"].set_visible(False)
ax.legend([plt.Rectangle((0, 0), 1, 1, fc=c_, ec=c_) for _, _, c_, _ in TERMS] + [plt.Rectangle((0, 0), 1, 1, fc="white", ec=INK, lw=0.7, hatch="//////")], [nm for _, nm, _, _ in TERMS] + ["Not significant"], loc="lower right", handlelength=1.0, handleheight=0.9, handletextpad=0.4, labelspacing=0.3, borderpad=0, frameon=False)
letter(fig, ax, "d", -22)
# e: community shift
ax = fig.add_subplot(bot[0, 1]); by_genotype(ax, SH["16S"].to_numpy(), None, "community shift, 16S", "Community shift under\nflooding (Bray–Curtis, 16S)", 0.25, [0, 0.05, 0.1, 0.15, 0.2, 0.25])
genotype_axis(ax, labels=True); letter(fig, ax, "e", -13); save(fig, "Fig4_rhizosphere_microbiome")
