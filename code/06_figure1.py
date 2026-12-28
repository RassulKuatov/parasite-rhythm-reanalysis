"""06_figure1.py

Figure 1 of the paper. Panels B and C are read from the result tables produced
by scripts 01, 02 and 03, and panel D from results/power_table.csv (script 05).
The line on the first bar of panel A is read from results/metacycle_sensitivity.csv
(script 00b). The remaining numbers of panel A are small sets of numbers printed
by scripts 00, 07 and 01; they are listed in the CONSTANTS block below with the
script that prints each one, so nothing here is a value without a source.

Outputs: figure1.png (300 dpi) and figure1.pdf (vector, for submission)
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

RESULTS = "../results"
OUT = "../figures"

# ---------------------------- CONSTANTS -------------------------------------
# Panel A, all three as a percentage of genes rhythmic in MATCHED hosts.
LADDER = [
    ("Two methods,\nintersection",   1376 / 2820 * 100),  # 00_metacycle_reproduction.R
    ("One method,\nintersection",     943 / 3284 * 100),  # 07_cosinor_ladder.py
    ("Differential\nrhythmicity test", 264 / 3896 * 100), # 01_subudhi_matched.R
]
REPORTED = 58          # the figure given in the original study

# Panel D: (label, n, median r in the data, r detectable at 80% power), read from
# results/power_table.csv, which 05_power.R writes in this row order.
DESIGN_LABELS = ["matched host", "mismatched host", "WT host, DD", "arrhythmic host, DD",
                 "long-period host, DD", "night-fed host", "spread-fed host"]
pt = pd.read_csv(f"{RESULTS}/power_table.csv")
assert len(pt) == len(DESIGN_LABELS)
DESIGNS = [(lab, int(r.n), r.r_median, r.r80_exact) for lab, r in zip(DESIGN_LABELS, pt.itertuples())]

# Panel A, first bar: range of the share lost across the four detection settings
# of 00b_metacycle_sensitivity.R (log2 CPM or TMM + voom, period window or fixed 24 h).
sens = pd.read_csv(f"{RESULTS}/metacycle_sensitivity.csv")
SENS_LO, SENS_HI = sens.lost_percent.min(), sens.lost_percent.max()

# Panel B: the full-design result, printed by 03_rijoferreira.R
FULL_WT = (872, 990, 1527, 2)        # same, change, loss, gain
# ----------------------------------------------------------------------------

# Palette: grey carries context, blue carries the highlighted series.
# Checked for colour-vision deficiency (dE 22.7 protan, 25.0 normal) and
# separable in greyscale, which matters for the print edition.
GREY, ACC, DARK = "#858585", "#17457a", "#2b2b2b"
plt.rcParams.update({
    "font.size": 8, "font.family": "DejaVu Sans",
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.linewidth": 0.7, "axes.edgecolor": "#444444",
    "xtick.major.width": 0.7, "ytick.major.width": 0.7,
    "xtick.color": "#444444", "ytick.color": "#444444",
    "axes.labelcolor": DARK, "text.color": DARK,
})


def panel(ax, letter):
    ax.text(-0.17, 1.06, letter, transform=ax.transAxes,
            fontsize=10, fontweight="bold", va="bottom", ha="left", color="black")


def to_hours(radians):
    return radians / (2 * np.pi) * 24


def wrap(x):
    return (x + 12) % 24 - 12


fig = plt.figure(figsize=(7.2, 6.0))
gs = fig.add_gridspec(2, 2, hspace=0.52, wspace=0.30)

# ---- A: the three rungs ----
ax = fig.add_subplot(gs[0, 0])
labels = [a for a, _ in LADDER]
vals = [v for _, v in LADDER]
bars = ax.bar(labels, vals, color=[GREY, GREY, ACC], width=0.62)
for i, (b, v) in enumerate(zip(bars, vals)):
    x = b.get_x() + b.get_width() / 2
    if i == 0:   # the line on this bar spans the sensitivity range, so the value sits inside the bar
        ax.text(x, SENS_LO - 2.0, f"{v:.0f}", ha="center", va="top", fontsize=8,
                color="white", zorder=6)
    else:
        ax.text(x, v + 1.6, f"{v:.0f}", ha="center", fontsize=8)
x0 = bars[0].get_x() + bars[0].get_width() / 2
ax.vlines(x0, SENS_LO, SENS_HI, color=DARK, lw=1.1, zorder=5)
ax.hlines([SENS_LO, SENS_HI], x0 - 0.07, x0 + 0.07, color=DARK, lw=1.1, zorder=5)
ax.axhline(REPORTED, color=DARK, ls="--", lw=0.8)
ax.text(2.48, REPORTED + 1.5, "original report", ha="right", fontsize=7, color=DARK)
ax.set_ylabel("genes scored as having lost\nrhythmicity (%)")
ax.set_ylim(0, 70)
ax.tick_params(axis="x", length=0, pad=4, labelsize=7)
panel(ax, "A")

# ---- B: resampling of the wild-type group ----
ax = fig.add_subplot(gs[0, 1])
rs = pd.read_csv(f"{RESULTS}/rf_resampling.csv")
rep = rs[["same", "change", "loss", "gain"]].values.astype(float)
pct = rep / rep.sum(axis=1, keepdims=True) * 100
full = np.array(FULL_WT, float)
fullp = full / full.sum() * 100
for i in range(3):
    x = np.random.RandomState(i).normal(i, 0.055, len(pct))
    ax.scatter(x, pct[:, i], s=15, color=GREY, zorder=3, edgecolor="none")
    ax.hlines(np.median(pct[:, i]), i - 0.24, i + 0.24, color=ACC, lw=2.2, zorder=4)
    ax.scatter([i], [fullp[i]], marker="D", s=26, color="black", zorder=5)
ax.set_xticks(range(3)); ax.set_xticklabels(["same", "changed", "lost"])
ax.set_ylabel("share of rhythmic genes (%)")
ax.set_ylim(0, 88); ax.set_yticks(np.arange(0, 61, 20))
ax.tick_params(axis="x", length=0, pad=4)
ax.scatter([], [], s=15, color=GREY, label=f"subsampled WT, $n$=20 ({len(pct)} draws)")
ax.plot([], [], color=ACC, lw=2.2, label="median of draws")
ax.scatter([], [], marker="D", s=26, color="black", label="full WT, 57 vs 20")
ax.legend(frameon=False, fontsize=6.4, loc="upper center",
          bbox_to_anchor=(0.5, 1.04), handletextpad=0.5, labelspacing=0.3)
panel(ax, "B")

# ---- C: phase-shift spectra ----
ax = fig.add_subplot(gs[1, 0])
d1 = pd.read_csv(f"{RESULTS}/subudhi_matched_result.csv")
d1 = d1[d1.rhythmic_in_Matched & d1.rhythmic_in_Mismatched]
s1 = wrap(to_hours(d1.Mismatched_phase) - to_hours(d1.Matched_phase))
d2 = pd.read_csv(f"{RESULTS}/subudhi_sr10ko_result.csv")
d2 = d2[d2.rhythmic_in_Pchwild & d2.rhythmic_in_PchSR10KO]
s2 = wrap(to_hours(d2.PchSR10KO_phase) - to_hours(d2.Pchwild_phase))
bins = np.arange(-12, 12.5, 1)
ax.hist(s2, bins=bins, color=GREY, alpha=0.9, label="SR10 knockout")
ax.hist(s1, bins=bins, color=ACC, alpha=0.82, label="host mismatch")
ax.axvline(0, color=DARK, lw=0.8, ls="--")
ax.axvline(-12, color=DARK, lw=0.8, ls=":")
top = max(np.histogram(s1, bins)[0].max(), np.histogram(s2, bins)[0].max())
ax.set_ylim(0, top * 1.55)
ax.text(-11.4, top * 1.44, "reversed\nhost light", fontsize=6.2, color=DARK, ha="left", va="bottom")
ax.text(0.6, top * 1.44, "no shift", fontsize=6.2, color=DARK, ha="left", va="bottom")
ax.set_xlabel("phase shift (h)"); ax.set_ylabel("genes")
ax.set_xticks(np.arange(-12, 13, 4))
ax.legend(frameon=False, fontsize=6.4, loc="upper left",
          bbox_to_anchor=(0.0, 0.78), handletextpad=0.6, labelspacing=0.3)
panel(ax, "C")

# ---- D: detection threshold against the real signal ----
ax = fig.add_subplot(gs[1, 1])
y = np.arange(len(DESIGNS))[::-1]
ax.barh(y, [d[3] for d in DESIGNS], color=GREY, height=0.5)
ax.scatter([d[2] for d in DESIGNS], y, color=ACC, s=20, zorder=4)
ax.set_yticks(y)
ax.set_yticklabels([f"{d[0]}  ({d[1]})" for d in DESIGNS], fontsize=6.7)
ax.set_xlabel("effect size $r$")
ax.set_xlim(0, 2.6); ax.set_ylim(-1.55, len(DESIGNS) - 0.4)
ax.tick_params(axis="y", length=0)
ax.legend(handles=[Patch(facecolor=GREY, edgecolor="none", label="detectable at 80% power"),
                   Line2D([], [], marker="o", color=ACC, lw=0, markersize=4.5,
                          label="median $r$ observed")],
          frameon=False, fontsize=6.4, loc="lower right",
          bbox_to_anchor=(1.03, -0.02), handletextpad=0.5, labelspacing=0.35)
panel(ax, "D")

fig.savefig(f"{OUT}/figure1.png", dpi=300, bbox_inches="tight")
fig.savefig(f"{OUT}/figure1.pdf", bbox_inches="tight")

print("A:", [f"{v:.1f}%" for v in vals], f"| sensitivity range {SENS_LO:.1f}-{SENS_HI:.1f}%")
print("B medians:", [f"{np.median(pct[:, i]):.1f}%" for i in range(3)],
      "| ranges:", [f"{pct[:, i].min():.1f}-{pct[:, i].max():.1f}" for i in range(3)],
      "| full WT:", [f"{v:.1f}%" for v in fullp[:3]])
print(f"C: mismatch {np.median(s1):+.2f} h (n={len(s1)}), "
      f"sr10KO {np.median(s2):+.2f} h (n={len(s2)})")
