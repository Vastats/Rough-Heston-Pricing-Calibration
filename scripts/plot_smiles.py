"""Plot rough Heston against Heston implied volatilities from results/four_pricers.csv (written by main_compare).

Usage: python scripts/plot_smiles.py      (needs matplotlib)
"""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
PANELS = [(7, "1 week"), (30, "1 month"), (365, "1 year"), (730, "2 years")]
SERIES = [("rough_flat", "Rough Heston", "#257de0"), ("heston_flat", "Heston", "#f47230")]
INK, MUTED, GRID = "#191919", "#666666", "#e1e0d9"


def strike_range(days):
    # At one week, implied volatilities outside this range are rounding noise
    return (0.85, 1.15) if days == 7 else (0.70, 1.30)


with open(ROOT / "results" / "four_pricers.csv") as f:
    rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]

plt.rcParams.update({"font.family": "sans-serif", "font.size": 10, "text.color": INK,
                     "axes.labelcolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED})
fig, axes = plt.subplots(1, 4, figsize=(11, 3.4), sharey=True, sharex=True)
for ax, (days, title) in zip(axes, PANELS):
    lo, hi = strike_range(days)
    sel = [r for r in rows if r["days"] == days and lo - 1e-9 <= r["strike"] <= hi + 1e-9]
    for key, label, color in SERIES:
        ax.plot([r["strike"] for r in sel], [100 * r[key] for r in sel], color=color, lw=2, label=label,
                solid_capstyle="round")
    ax.set_title(title, loc="left", fontsize=11, color=INK)
    ax.set_xlabel("Strike / spot")
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    ax.tick_params(length=0)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color(GRID)
axes[0].set_ylabel("Implied volatility (%)")
handles, labels = axes[0].get_legend_handles_labels()
fig.legend(handles, labels, loc="upper right", ncol=2, frameon=False)
fig.tight_layout(rect=(0, 0, 1, 0.93))
out = ROOT / "docs" / "figures" / "smiles.png"
out.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(out, dpi=160, facecolor="white")
print(out)
