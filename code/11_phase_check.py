"""11_phase_check.py

Independent check of the phase shift between matched and mismatched hosts.
The shift reported by compareRhythms (script 01) is compared with the shift
obtained from a plain cosinor fit written here, which does not use the package.

Both phases are those of the fitted cosine, in hours on a 24 h cycle. The check
reports the median of each estimate and the share of genes for which the two
agree to within 2 h.

Inputs : data/GSE132625_Matched_mismatched_count.txt
         results/subudhi_matched_result.csv   (script 01)
Output : printed report
"""
import re
import numpy as np
import pandas as pd

DATA_DIR = "../data"
COUNTS = f"{DATA_DIR}/GSE132625_Matched_mismatched_count.txt"
RESULT = "../results/subudhi_matched_result.csv"

d = pd.read_csv(COUNTS, sep="\t")
c = d.set_index(d.columns[0])
cols = list(c.columns)

day = np.array([float(re.search(r"_D(\d)T", x).group(1)) for x in cols])
hh = np.array([float(re.search(r"_D\dT(\d{2})\d{2}_", x).group(1)) for x in cols])
mm = np.array([float(re.search(r"_D\dT\d{2}(\d{2})_", x).group(1)) for x in cols])
h = (day - 1) * 24 + hh + mm / 60
h = h - h.min()
g = np.array([re.match(r"^(Matched|Mismatched)_", x).group(1) for x in cols])

keep = c.mean(axis=1) >= 10
X = c[keep].to_numpy(float)
genes = c.index[keep]
Y = np.log2(X / X.sum(axis=0) * 1e6 + 1)


def phase_hours(Y, t):
    """Phase of y = m + a cos(2 pi t / 24) + b sin(2 pi t / 24), in hours, 0 to 24."""
    D = np.column_stack([np.ones(len(t)), np.cos(2 * np.pi * t / 24), np.sin(2 * np.pi * t / 24)])
    coef, *_ = np.linalg.lstsq(D, Y.T, rcond=None)
    return (np.arctan2(coef[2], coef[1]) / (2 * np.pi) * 24) % 24


pm = pd.Series(phase_hours(Y[:, g == "Matched"], h[g == "Matched"]), index=genes)
px = pd.Series(phase_hours(Y[:, g == "Mismatched"], h[g == "Mismatched"]), index=genes)

cr = pd.read_csv(RESULT).set_index("id")
cr = cr[cr.rhythmic_in_Matched & cr.rhythmic_in_Mismatched]
ids = cr.index.intersection(genes)


def to_hours(rad):
    return rad / (2 * np.pi) * 24


def wrap(x):
    return (x + 12) % 24 - 12


mine = wrap((px[ids] - pm[ids]).to_numpy())
theirs = wrap((to_hours(cr.loc[ids, "Mismatched_phase"]) - to_hours(cr.loc[ids, "Matched_phase"])).to_numpy())

print(f"genes rhythmic in both conditions: {len(ids)}")
print(f"median shift, own cosinor fit : {np.median(mine):+.2f} h")
print(f"median shift, compareRhythms  : {np.median(theirs):+.2f} h")
print(f"difference of the medians     : {abs(np.median(mine) - np.median(theirs)):.2f} h")
print(f"genes where the two agree within 2 h: {100 * np.mean(np.abs(wrap(mine - theirs)) < 2):.0f}%")
