"""Consistency checks on Supplementary Files 4 and 5 that need no random-number generator.

Reads the transcriptions supplementary_file_4_s002.csv and supplementary_file_5_s005.csv, and
figure_comparison.csv (written by make_overlays.py). Prints numbered observations.
Run:  python checks.py
"""

import csv
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
s4 = list(csv.DictReader(open(HERE / "supplementary_file_4_s002.csv", encoding="utf-8")))
s5 = list(csv.DictReader(open(HERE / "supplementary_file_5_s005.csv", encoding="utf-8")))
COLS = ["CT(PTK2B)", "CT(GAPDH)", "∆CT", "∆∆CT", "2^(-∆∆CT)"]
X = {g: np.array([[float(r[c]) for c in COLS] for r in s4 if r["group"] == g]) for g in ("Patient", "Control")}
CT, GAP, DCT, DDCT, FC = range(5)
mean3 = {g: X[g].reshape(-1, 3, 5).mean(axis=1) for g in X}        # mean of each sample's 3 replicates
e = np.array([float(r["expression"]) for r in s5])
age = np.array([float(r["Age"]) for r in s5])
smp = np.array([r["sample"] for r in s5])
gt = np.array([r["genotype"] for r in s5])

k = 0


def obs(text):
    global k
    k += 1
    print(f"{k}. {text}")


print("Supplementary File 4 (s002.xlsx)\n")
for g in X:
    n = len(X[g])
    cal = X[g][:, DCT] - X[g][:, DDCT]
    obs(f"{g}s: {n} replicate rows = {n // 3} samples x 3. ∆CT - ∆∆CT = {cal.min():.12f} to {cal.max():.12f}"
        f" in every row (one fixed calibrator, 5.24). 2^(-∆∆CT) = 2^(-(∆∆CT)) to "
        f"{np.abs(X[g][:, FC] - 2 ** -X[g][:, DDCT]).max():.1e}; CT(GAPDH) = CT(PTK2B) - ∆CT to "
        f"{np.abs(X[g][:, GAP] - (X[g][:, CT] - X[g][:, DCT])).max():.1e}.")
cm = X["Control"][:, DCT].mean()
obs(f"The Methods say 'The mean ΔCt value of the control group was used as the calibrator.' The mean control "
    f"∆CT in the file is {cm:.4f} (also {mean3['Control'][:, DCT].mean():.4f} over sample means), not 5.24. "
    f"With {cm:.4f} as calibrator the control fold changes would average "
    f"{np.mean(2 ** -(X['Control'][:, DCT] - cm)):.3f}, not {X['Control'][:, FC].mean():.3f}.")
for g, txt in (("Patient", "2.83 ± 0.05"), ("Control", "1.22 ± 0.10")):
    v, m = X[g][:, FC], mean3[g][:, FC]
    obs(f"{g} fold change (Results: '{txt}'): replicate values mean {v.mean():.4f}, SD {v.std(ddof=1):.4f}, "
        f"SE {v.std(ddof=1) / np.sqrt(len(v)):.4f}; sample means mean {m.mean():.4f}, SD {m.std(ddof=1):.4f}, "
        f"SE {m.std(ddof=1) / np.sqrt(len(m)):.4f}.")
rep_sd_ct = {g: np.median(X[g][:, CT].reshape(-1, 3).std(axis=1, ddof=1)) for g in X}
rep_sd_dct = {g: np.median(X[g][:, DCT].reshape(-1, 3).std(axis=1, ddof=1)) for g in X}
obs("Technical triplicates: median SD of CT(PTK2B) within a sample = "
    f"{rep_sd_ct['Patient']:.3f} (patients) and {rep_sd_ct['Control']:.3f} (controls) cycles, but median SD of "
    f"∆CT = {rep_sd_dct['Patient']:.3f} and {rep_sd_dct['Control']:.3f}. CT(PTK2B) and CT(GAPDH) correlate "
    f"r = {np.corrcoef(X['Patient'][:, CT], X['Patient'][:, GAP])[0, 1]:.4f} (patients) and "
    f"{np.corrcoef(X['Control'][:, CT], X['Control'][:, GAP])[0, 1]:.4f} (controls) across replicates.")
zp = (X["Patient"][:798, FC] - 2.83) / 0.2
zc = (X["Control"][:798, FC] - 1.22) / 0.1
obs(f"Rows 1-798 of the two 2^(-∆∆CT) columns are the same standard scores: (patient - 2.83)/0.2 and "
    f"(control - 1.22)/0.1 differ by at most {np.abs(zp - zc).max():.1e}; r = {np.corrcoef(zp, zc)[0, 1]:.12f}.")
pmax, cmin = mean3["Patient"][:, DCT].max(), mean3["Control"][:, DCT].min()
obs(f"Results: 'optimal cutoff of 4.344478' for ∆Ct. Highest patient sample-mean ∆CT {pmax:.6f}, lowest "
    f"control {cmin:.6f}; midpoint {(pmax + cmin) / 2:.6f}. (Replicate values: midpoint "
    f"{(X['Patient'][:, DCT].max() + X['Control'][:, DCT].min()) / 2:.6f}.)")
cmax, pmin = mean3["Control"][:, FC].max(), mean3["Patient"][:, FC].min()
obs(f"Results: 'The optimal cutoff value determined by Youden index was 1.95'. Highest control sample-mean fold "
    f"change {cmax:.4f}, lowest patient {pmin:.4f}; midpoint {(cmax + pmin) / 2:.4f}. "
    f"(Supplementary File 5: midpoint {(e[smp == 'Control'].max() + e[smp == 'Patient'].min()) / 2:.4f}.)")
obs(f"Results: group 'β = 1.61'. Difference of the sample-mean fold changes in File 4: "
    f"{mean3['Patient'][:, FC].mean() - mean3['Control'][:, FC].mean():.4f}; in File 5: "
    f"{e[smp == 'Patient'].mean() - e[smp == 'Control'].mean():.4f}.")
n1, n0 = 266, 273
obs(f"Results: 'ΔDeviance = 747.12'. The null deviance of 266 patients and 273 controls is "
    f"{-2 * (n1 * np.log(n1 / 539) + n0 * np.log(n0 / 539)):.2f}, which is the whole of it when the model "
    f"separates the groups completely; it counts samples (539), not replicate rows (1,617).")

print("\nSupplementary File 5 (s005.xlsx)\n")
paper = {("Control", "TT"): "0.999 ± 0.047", ("Control", "TC"): "1.22 ± 0.144", ("Control", "CC"): "1.39 ± 0.019",
         ("Patient", "TT"): "2.74 ± 0.133", ("Patient", "TC"): "3.32 ± 0.122", ("Patient", "CC"): "2.65 ± 0.124"}
parts = []
for (s, g), txt in paper.items():
    v = e[(smp == s) & (gt == g)]
    parts.append(f"{s} {g} n = {len(v)}: {v.mean():.4f} ± {v.std(ddof=1):.4f} SD (SE {v.std(ddof=1) / np.sqrt(len(v)):.4f}); "
                 f"paper '{txt}'")
obs("Genotype groups (Results) against the file: " + "; ".join(parts) + ". The ± values equal the SDs; the "
    "Figure 3 legend says the bars are 'mean values ± standard errors'. Group sizes equal Table 1 "
    "(TT 192/218, TC 68/52, CC 6/3).")
for s in ("Control", "Patient"):
    a = age[smp == s]
    obs(f"Age, {s.lower()}s: n = {len(a)}, sorted ascending: {bool(np.all(np.diff(a) >= 0))}; "
        f"{int(np.sum(a == np.round(a)))} whole-number ages, {len(a) - int(np.sum(a == np.round(a)))} not; mean {a.mean():.4f}, "
        f"range {a.min():g}-{a.max():.2f}. Genotype groups occupy consecutive age ranges: "
        + ", ".join(f"{g} {age[(smp == s) & (gt == g)].min():.2f}-{age[(smp == s) & (gt == g)].max():.2f}"
                    for g in ("TT", "TC", "CC")) + ".")
t = stats.ttest_ind(age[smp == "Patient"], age[smp == "Control"])
w = stats.ttest_ind(age[smp == "Patient"], age[smp == "Control"], equal_var=False)
obs(f"Age, patients vs controls: Student t p = {t.pvalue:.4f}, Welch p = {w.pvalue:.4f}; the Results give "
    "'p = 0.4475' and Supplementary File 3 shows means 76.44 (controls) and 75.99 (patients).")
r = stats.linregress(age, e)
obs(f"Results: 'β = −0.0037, p = 0.458, R 2 = 0.001' for age vs expression in the combined cohort. With File 5's "
    f"Age and expression: β = {r.slope:.4f}, p = {r.pvalue:.3f}, R² = {r.rvalue ** 2:.4f}. (File 4 has no ages.)")
obs(f"The two files hold different values for the same 539 people: patient mean fold change "
    f"{mean3['Patient'][:, FC].mean():.4f} (File 4 sample means) vs {e[smp == 'Patient'].mean():.4f} (File 5); "
    f"controls {mean3['Control'][:, FC].mean():.4f} vs {e[smp == 'Control'].mean():.4f}.")

print("\nFigures (figure_comparison.csv, from make_overlays.py; tolerance ±0.01)\n")
fc_rows = list(csv.DictReader(open(HERE / "figure_comparison.csv", encoding="utf-8")))
for fig, lab in (("1A", "replicate values (3 per sample)"), ("1A", "mean of each sample's 3 replicates"),
                 ("3", "per sample")):
    sel = [x for x in fc_rows if x["figure"] == fig and x["file_values"] == lab]
    read = [x for x in sel if x["agrees"] != ""]
    agree = [x for x in read if x["agrees"] == "1"]
    worst = max(read, key=lambda x: abs(float(x["difference"])))
    obs(f"Figure {fig} vs {sel[0]['file']} ({lab}): {len(agree)} of {len(read)} readable box statistics agree; "
        f"largest difference {worst['box']} {worst['statistic']}: published {worst['published']}, "
        f"file {worst['file_value']}.")
