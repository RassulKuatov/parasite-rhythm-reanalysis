"""07_cosinor_ladder.py

Rung 2 of Figure 1A: a single cosinor fit per gene per condition, then the same
Venn comparison. This isolates how much of the apparent loss of rhythmicity
comes from requiring two detection methods to agree, before any differential
test is applied.

Input : data/GSE132625_Matched_mismatched_count.txt
Output: printed counts
"""
import re
import numpy as np
import pandas as pd
from scipy import stats

DATA_DIR = "../data"
COUNTS = f"{DATA_DIR}/GSE132625_Matched_mismatched_count.txt"

d = pd.read_csv(COUNTS, sep="\t")
cols = list(d.columns[1:])
counts = d[cols].values.astype(float)

keep = counts.mean(axis=1) >= 10
counts = counts[keep]
print("genes kept (mean count >= 10):", counts.shape[0], "of", len(keep))

lcpm = np.log2(counts / counts.sum(axis=0) * 1e6 + 1)

grp, hrs = [], []
for c in cols:
    g, day, hh, mm, _ = re.match(
        r"^(Matched|Mismatched)_D(\d)T(\d{2})(\d{2})_[Rr]ep(\d)$", c).groups()
    grp.append(g)
    hrs.append((int(day) - 1) * 24 + int(hh) + int(mm) / 60)
grp, hrs = np.array(grp), np.array(hrs)


def cosinor(Y, t, period=24.0):
    """y = m + a*cos + b*sin, fitted by least squares, F test against m alone."""
    X = np.column_stack([np.ones_like(t),
                         np.cos(2 * np.pi * t / period),
                         np.sin(2 * np.pi * t / period)])
    beta, *_ = np.linalg.lstsq(X, Y.T, rcond=None)
    rss = ((Y.T - X @ beta) ** 2).sum(axis=0)
    tss = ((Y.T - Y.mean(axis=1)) ** 2).sum(axis=0)
    n, p = len(t), 3
    F = ((tss - rss) / (p - 1)) / (rss / (n - p))
    a, b = beta[1], beta[2]
    return stats.f.sf(F, p - 1, n - p), np.hypot(a, b), np.arctan2(b, a) / (2 * np.pi) * 24


res = {}
for g in ["Matched", "Mismatched"]:
    sel = grp == g
    t = hrs[sel] - hrs[sel].min()
    pv, amp, ph = cosinor(lcpm[:, sel], t)
    res[g] = dict(p=pv, amp=amp, phase=ph)
    print(f"{g}: n={sel.sum()}  rhythmic at p<0.05: {int((pv < 0.05).sum())}")

rM, rX = res["Matched"]["p"] < 0.05, res["Mismatched"]["p"] < 0.05
lost = rM & ~rX
print("\nRUNG 2  single cosinor, p<0.05, Venn comparison")
print(f"  rhythmic in matched      : {rM.sum()}")
print(f"  rhythmic in mismatched   : {rX.sum()}")
print(f"  rhythmic only in matched : {lost.sum()}")
print(f"  as % of matched-rhythmic : {100 * lost.sum() / rM.sum():.1f}%")

both = rM & rX
dphi = (res["Mismatched"]["phase"][both] - res["Matched"]["phase"][both] + 12) % 24 - 12
print(f"\n  rhythmic in both   : {both.sum()}")
print(f"  median phase shift : {np.median(dphi):+.2f} h")
