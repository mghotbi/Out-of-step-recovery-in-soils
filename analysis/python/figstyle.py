"""Shared style for the preliminary-data figures (Nature-style: 183 mm wide,
7 pt sans, lowercase bold panel letters, no chart junk)."""
import matplotlib as mpl

MM = 1 / 25.4
INK = "#000000"; MUTED = "#6B7780"; GRID = "#E8ECEF"
TRT = {"Control": "#8A9199", "Herbivory": "#D9891E", "Flooding": "#2F6DB5", "Dual stress": "#A8324E"}
ORDER = ["G1", "G2", "G3", "G4", "G5", "G6", "G7", "G8", "G9", "G10"]
CLASS_OF = {"G1": "Wild progenitor", "G2": "Wild progenitor", "G3": "Wild relative", "G4": "Wild relative",
            "G5": "Mexican landrace", "G6": "American landrace", "G7": "American landrace",
            "G8": "Inbred landrace", "G9": "Modern inbred", "G10": "Conventional hybrid"}
CLASSES = ["Wild progenitor", "Wild relative", "Mexican landrace", "American landrace",
           "Inbred landrace", "Modern inbred", "Conventional hybrid"]
# ordered ramp, wild (green) -> modern (rust); position always carries the order too
CLASS_COL = dict(zip(CLASSES, ["#1F5A4E", "#3F8F78", "#86B88F", "#CDBB6A", "#E0994A", "#C96A35", "#9C3B26"]))
RANK = {c: i for i, c in enumerate(CLASSES)}


def apply():
    mpl.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
        "font.size": 7, "axes.labelsize": 7, "axes.titlesize": 7.5, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
        "legend.fontsize": 6.5, "axes.linewidth": 0.6, "axes.edgecolor": INK, "axes.labelcolor": INK,
        "xtick.color": INK, "ytick.color": INK, "text.color": INK, "xtick.major.width": 0.6,
        "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
        "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
        "pdf.fonttype": 42, "svg.fonttype": "none", "savefig.dpi": 400, "figure.dpi": 150})


def panel(ax, letter, dx=-0.02, dy=1.04):
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=9.5, fontweight="bold", va="bottom", ha="right")


def fmt_p(p):
    return "P < 0.001" if p < 0.001 else f"P = {p:.3f}" if p < 0.01 else f"P = {p:.2f}"
