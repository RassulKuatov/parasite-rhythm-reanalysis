"""08_periodogram.py

Free-running period of each group in GSE145855. A cosinor model is fitted at
every period from 20 to 30 h and the number of genes reaching p < 0.01 is
recorded, together with the median proportion of variance explained.

The peaks are flat: over 72 h of sampling the counts at 23, 24, 25 and 26 h
differ by about 2% in wild-type hosts. Read this as consistent with the host
genotype, not as a measurement of the period.

Inputs : data/GSE145855_PChabaudi_Ferreira_RPKM_All_203Samples.txt
         metadata/GSE145855_samples.csv
Output : printed table
"""
import numpy as np
import pandas as pd
from scipy import stats

DATA_DIR = "../data"
RPKM = f"{DATA_DIR}/GSE145855_PChabaudi_Ferreira_RPKM_All_203Samples.txt"
MAP = "../metadata/GSE145855_samples.csv"

r = pd.read_csv(RPKM, sep="\t")
mp = pd.read_csv(MAP)
sc = [c for c in r.columns if c.endswith("_RPKM")]
mat = r.set_index("Geneid")[sc]

groups = {
    "WT, DD":          (mp.group == "WT") & (mp.light == "DD") &
                       (mp.feed == "ad_libitum") & (mp["pool"] == "single"),
    "long-period, DD": (mp.group == "LongPeriod") & (mp.light == "DD"),
    "arrhythmic, DD":  (mp.group == "Arrhythmic") & (mp.light == "DD"),
    "night-fed, LD":   (mp.group == "WT") & (mp.light == "LD") & (mp.feed == "nighttime_fed"),
    "spread-fed, LD":  (mp.group == "WT") & (mp.light == "LD") & (mp.feed == "spread-out_fed"),
}
periods = np.arange(20.0, 30.01, 0.25)


def scan(Y, t):
    n = len(t)
    rss0 = ((Y.T - Y.mean(axis=1)) ** 2).sum(axis=0)
    nsig, med_r2 = [], []
    for P in periods:
        D = np.column_stack([np.ones(n), np.cos(2 * np.pi * t / P), np.sin(2 * np.pi * t / P)])
        coef, *_ = np.linalg.lstsq(D, Y.T, rcond=None)
        rss1 = ((Y.T - D @ coef) ** 2).sum(axis=0)
        F = ((rss0 - rss1) / 2) / (rss1 / (n - 3))
        nsig.append(int((stats.f.sf(F, 2, n - 3) < 0.01).sum()))
        med_r2.append(float(np.median(1 - rss1 / rss0)))
    return np.array(nsig), np.array(med_r2)


print(f"{'group':18s} {'n':>3s} {'span':>6s} {'best by count':>14s} {'best by var':>12s}")
rows = {}
for name, sel in groups.items():
    s = mp[sel]
    X = mat[s.column.tolist()]
    kp = X.mean(axis=1) >= 1
    Y = np.log2(X[kp].values + 1)
    t = s.time.values.astype(float)
    nsig, med_r2 = scan(Y, t)
    rows[name] = nsig
    print(f"{name:18s} {len(t):3d} {t.max() - t.min():5.0f}h "
          f"{periods[nsig.argmax()]:13.2f}h {periods[med_r2.argmax()]:11.2f}h")

print("\ngenes with p<0.01 by period (1 h steps) - note how flat these are:")
idx = [i for i, P in enumerate(periods) if abs(P - round(P)) < 1e-9]
print(f"{'period':18s}" + "".join(f"{int(periods[i]):6d}" for i in idx))
for name, nsig in rows.items():
    print(f"{name:18s}" + "".join(f"{nsig[i]:6d}" for i in idx))
