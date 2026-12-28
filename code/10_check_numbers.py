"""10_check_numbers.py

Compares every number quoted in the Results of the paper with the result tables
written by scripts 00 to 05 and 09. Each line shows the value computed from the
tables next to the value printed in the paper. The last line says whether all of
them agree.

Run from the code/ folder, after the other scripts have written their tables to
../results/. No raw data are read here.

Inputs : ../results/*.csv
Output : printed report
"""
import numpy as np
import pandas as pd

R = "../results"
ok = True

# range of the share lost across the four detection settings, as printed in the paper
LO_PAPER, HI_PAPER = 47, 55


def chk(label, got, want, tol=0.0):
    """Print one comparison. want is the value printed in the paper."""
    global ok
    good = abs(got - want) <= tol
    ok &= good
    print(f"  {'OK ' if good else 'BAD'}  {label:58s} computed {got:<10g} paper {want:g}")


def hours(rad):
    return rad / (2 * np.pi) * 24


def wrap(x):
    return (x + 12) % 24 - 12


# ---------------------------------------------------------------------------
print("== GSE132625, matched vs mismatched hosts: direct test (script 01) ==")
d = pd.read_csv(f"{R}/subudhi_matched_result.csv")
c = d.category.value_counts()
for k, w in [("same", 617), ("change", 3015), ("loss", 264), ("gain", 30)]:
    chk(f"class {k}", int(c[k]), w)
rhy_m = int(c["same"] + c["change"] + c["loss"])
chk("rhythmic in matched hosts (same + change + loss)", rhy_m, 3896)
chk("loss, % of matched-rhythmic", round(100 * c["loss"] / rhy_m, 1), 6.8, 0.05)

both = d[d.rhythmic_in_Matched & d.rhythmic_in_Mismatched]
chk("genes rhythmic in both", len(both), 3550)
dp = wrap(hours(both.Mismatched_phase) - hours(both.Matched_phase))
chk("median phase shift, h", round(float(np.median(dp)), 1), -5.3, 0.05)
chk("% of genes shifted by 3 to 9 h", round(100 * float(((dp > -9) & (dp < -3)).mean())), 85)
chk("% within 3 h of no shift", round(100 * float((dp.abs() < 3).mean())), 9)
chk("% beyond 9 h", round(100 * float((dp.abs() > 9).mean())), 6)
chk("median amplitude, matched", round(float(both.Matched_amp.median()), 2), 2.08, 0.005)
chk("median amplitude, mismatched", round(float(both.Mismatched_amp.median()), 2), 1.32, 0.005)
chk("amplitude ratio", round(float(both.Mismatched_amp.median() / both.Matched_amp.median()), 2), 0.64, 0.005)

lost = d[d.category == "loss"]
chk("median amplitude of 'loss' genes, matched", round(float(lost.Matched_amp.median()), 2), 1.56, 0.005)
chk("median amplitude of 'loss' genes, mismatched", round(float(lost.Mismatched_amp.median()), 2), 0.34, 0.005)

# ---------------------------------------------------------------------------
print("\n== Detection rule of the original study (script 00) ==")
m = pd.read_csv(f"{R}/metacycle_rhythmic.csv")
rm_, rx_ = m.rhythmic_matched.values, m.rhythmic_mismatched.values
chk("rhythmic in matched hosts", int(rm_.sum()), 2820)
chk("rhythmic in mismatched hosts", int(rx_.sum()), 1937)
chk("rhythmic in matched only (lost by the list comparison)", int((rm_ & ~rx_).sum()), 1376)
chk("as % of matched-rhythmic", round(100 * (rm_ & ~rx_).sum() / rm_.sum(), 1), 48.8, 0.05)

print("\n  What the direct test says about the 1376 genes the list comparison scored as lost")
cat = d.set_index("id").category.reindex(m.id[rm_ & ~rx_])
cc = cat.value_counts(dropna=False)
for k, w in [("change", 955), ("loss", 157), ("same", 150), ("gain", 5)]:
    chk(f"  classified {k}", int(cc.get(k, 0)), w)
chk("  not retained by the rhythmicity filter", int(cat.isna().sum()), 109)
chk("  % classified change", round(100 * int(cc.get("change", 0)) / len(cat)), 69)

# ---------------------------------------------------------------------------
print("\n== Four detection settings (script 00b) ==")
s = pd.read_csv(f"{R}/metacycle_sensitivity.csv")
for _, r in s.iterrows():
    print(f"       setting {int(r.setting)}: {r.label}: {int(r.matched_only)} of "
          f"{int(r.rhythmic_matched)} lost = {r.lost_percent:.1f}%")
chk("setting 1 reproduces script 00 (matched-only)", int(s.matched_only.iloc[0]), 1376)
chk("lowest share lost across the four settings, %", round(float(s.lost_percent.min())), LO_PAPER)
chk("highest share lost across the four settings, %", round(float(s.lost_percent.max())), HI_PAPER)

# ---------------------------------------------------------------------------
print("\n== Threshold grid (script 04) ==")
t = pd.read_csv(f"{R}/threshold_sensitivity.csv")
for fdr, want in [(0.01, 167), (0.05, 264), (0.10, 314)]:
    chk(f"loss at FDR {fdr}, cutoff 0.5",
        int(t[(t.rhythm_fdr == fdr) & (t.amp_cutoff == 0.5)].loss.iloc[0]), want)
chk("loss at cutoff 0, summed over the three FDRs", int(t[t.amp_cutoff == 0.0].loss.sum()), 0)
t5 = t[t.rhythm_fdr == 0.05].set_index("amp_cutoff")
for cut, want in [(0.25, 2.0), (0.5, 6.8), (0.75, 14.7), (1.0, 25.5)]:
    chk(f"loss, % of matched-rhythmic, FDR 0.05, cutoff {cut}",
        round(float(t5.loc[cut, "loss_pct_of_matched"]), 1), want, 0.05)
for fdr, want in [(0.01, 4.8), (0.05, 6.8), (0.10, 7.7)]:
    chk(f"loss, % of matched-rhythmic, FDR {fdr}, cutoff 0.5",
        round(float(t[(t.rhythm_fdr == fdr) & (t.amp_cutoff == 0.5)].loss_pct_of_matched.iloc[0]), 1),
        want, 0.05)

# ---------------------------------------------------------------------------
print("\n== GSE132643, wild type vs SR10 knockout (script 02) ==")
d2 = pd.read_csv(f"{R}/subudhi_sr10ko_result.csv")
c2 = d2.category.value_counts()
chk("% of classified genes unchanged", round(100 * c2["same"] / len(d2)), 91)
b2 = d2[d2.rhythmic_in_Pchwild & d2.rhythmic_in_PchSR10KO]
chk("genes rhythmic in both", len(b2), 3980)
dp2 = wrap(hours(b2.PchSR10KO_phase) - hours(b2.Pchwild_phase))
chk("median phase shift, h", round(float(np.median(dp2)), 2), -0.03, 0.005)
chk("% within 3 h of no shift", round(100 * float((dp2.abs() < 3).mean())), 97)
chk("median amplitude, wild type", round(float(b2.Pchwild_amp.median()), 2), 2.29, 0.005)
chk("median amplitude, knockout", round(float(b2.PchSR10KO_amp.median()), 2), 1.80, 0.005)
chk("amplitude ratio", round(float(b2.PchSR10KO_amp.median() / b2.Pchwild_amp.median()), 2), 0.78, 0.005)

# ---------------------------------------------------------------------------
print("\n== GSE145855, % of genes rhythmic in at least one group (script 03) ==")
for f, name, want in [("rf_arrhythmic", "wild type vs arrhythmic", dict(same=26, change=29, loss=45)),
                      ("rf_longperiod", "wild type vs long-period", dict(same=2, change=89, loss=7)),
                      ("rf_feeding", "night-fed vs spread-fed", dict(same=97, loss=2))]:
    x = pd.read_csv(f"{R}/{f}.csv")
    cc = x.category.value_counts()
    tot = len(x) - int(cc.get("arrhy", 0))
    for k, w in want.items():
        chk(f"{name}: % {k}", round(100 * int(cc.get(k, 0)) / tot), w)
    ph = [col for col in x.columns if col.endswith("_phase")]
    am = [col for col in x.columns if col.endswith("_amp")]
    ch = x[x.category == "change"]
    if f == "rf_feeding":
        chk(f"{name}: % change (one decimal)", round(100 * len(ch) / tot, 1), 0.6, 0.05)
        chk(f"{name}: genes in the change class", len(ch), 26)
    if f == "rf_arrhythmic":
        dd = wrap(hours(ch[ph[1]]) - hours(ch[ph[0]]))
        chk(f"{name}: median shift among change genes, h", round(abs(float(np.median(dd))), 1), 3.5, 0.05)
    if f == "rf_longperiod":
        dd = wrap(hours(ch[ph[1]]) - hours(ch[ph[0]]))
        chk(f"{name}: median shift among change genes, h", round(abs(float(np.median(dd))), 1), 5.6, 0.05)
        chk(f"{name}: median per-gene amplitude ratio",
            round(float(np.median(ch[am[1]] / ch[am[0]])), 2), 0.99, 0.005)

print("\n== Resampling, ten draws of 20 wild-type samples (script 03) ==")
rs = pd.read_csv(f"{R}/rf_resampling.csv")
rh = rs[["same", "change", "loss", "gain"]].values.astype(float)
pc = rh / rh.sum(axis=1, keepdims=True) * 100
chk("median % loss", round(float(np.median(pc[:, 2]))), 30)
chk("lowest % same", round(float(pc[:, 0].min())), 23)
chk("highest % same", round(float(pc[:, 0].max())), 51)
chk("lowest % change", round(float(pc[:, 1].min())), 27)
chk("highest % change", round(float(pc[:, 1].max())), 47)
full = pd.read_csv(f"{R}/rf_arrhythmic.csv").category.value_counts()
chk("full wild-type group: % loss", round(100 * int(full["loss"]) /
                                          int(full[["same", "change", "loss", "gain"]].sum())), 45)

# ---------------------------------------------------------------------------
print("\n== Power (script 05) ==")
p = pd.read_csv(f"{R}/power_table.csv").set_index("design")
for design, r_med, r80, pw in [("Subudhi Matched", 1.25, 1.14, 0.87),
                               ("Subudhi Mismatched", 0.95, 1.04, 0.72),
                               ("RF WT, DD", 1.24, 0.60, None),
                               ("RF arrhythmic, DD", 1.06, 1.08, None),
                               ("RF long-period, DD", 1.13, 0.75, None),
                               ("RF night-fed", 1.61, 0.93, None),
                               ("RF spread-fed", 1.47, 0.96, None)]:
    chk(f"{design}: median r present", round(float(p.loc[design, "r_median"]), 2), r_med, 0.005)
    chk(f"{design}: r detectable at 80% power", round(float(p.loc[design, "r80_exact"]), 2), r80, 0.005)
    if pw is not None:
        chk(f"{design}: power at the median r", round(float(p.loc[design, "power_exact"]), 2), pw, 0.005)
diff = (p.r80_circapower - p.r80_exact).abs()
chk("designs of GSE145855: largest difference from CircaPower", round(float(diff.iloc[2:].max()), 2), 0.01)
chk("Subudhi matched: CircaPower threshold lower by", round(float(diff.iloc[0]), 2), 0.08, 0.005)
chk("Subudhi mismatched: CircaPower threshold lower by", round(float(diff.iloc[1]), 2), 0.03, 0.005)

# ---------------------------------------------------------------------------
print("\n== GSE284425, P. berghei (script 09) ==")
b = pd.read_csv(f"{R}/bento_result.csv")
rhythmic = int(b.category.isin(["same", "change", "loss", "gain"]).sum())
chk("genes classified", len(b), 2606)
chk("genes left unclassified", 3584 - len(b), 978)
chk("rhythmic in at least one condition", rhythmic, 1054)
chk("% unchanged among those", round(100 * int((b.category == "same").sum()) / rhythmic), 85)

print()
print("ALL NUMBERS MATCH" if ok else "*** MISMATCH ABOVE ***")
