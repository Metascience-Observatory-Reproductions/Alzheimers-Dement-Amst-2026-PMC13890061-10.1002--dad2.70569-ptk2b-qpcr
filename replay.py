"""Regenerate the qPCR values of Supplementary Files 4 and 5 of PMC13890061 with NumPy only.

Paper: Ehsani R, Rasadi A, Sarimohammadlee S, Saberi A, Ajamian F. "Inflammatory PTK2B mRNA is
highly overexpressed in the peripheral blood mononuclear cells of patients with late-onset
Alzheimer's disease". Alzheimer's & Dementia: Diagnosis, Assessment & Disease Monitoring 18(4),
e70569, 2026. https://doi.org/10.1002/dad2.70569

Published values (transcribed in this repository):
  supplementary_file_4_s002.csv  DAD2-18-e70569-s002.xlsx, Sheet1: 1,617 replicate rows x 5 columns
  supplementary_file_5_s005.csv  DAD2-18-e70569-s005.xlsx, Sheet1: 539 rows, column `expression`

The recipe, in R (R's default generator: Mersenne-Twister, normals by inversion):

  set.seed(777)                                   # Supplementary File 4, patients
  fc <- rnorm(798, 2.83, 0.2);  ct <- rnorm(798, 25, 1.1)
  set.seed(777)                                   # Supplementary File 4, controls
  fc <- rnorm(819, 1.22, 0.1);  ct <- rnorm(819, 27, 1.4)
  # both groups: ddct = -log2(fc); dct = ddct + 5.24; gapdh = ct - dct
  set.seed(123)                                   # Supplementary File 5, one stream, sheet order
  rnorm(218, 0.999, 0.05); rnorm(52, 1.23, 0.15); rnorm(3, 1.274, 0.14)    # controls TT, TC, CC
  rnorm(192, 2.742, 0.13); rnorm(68, 3.303, 0.14); rnorm(6, 2.566, 0.14)   # patients TT, TC, CC

R's generator is implemented below from its documented algorithm (set.seed scrambling, Mersenne
Twister, two 32-bit uniforms per normal, Wichura's AS241 inverse normal). `Rscript replay.R` does
the same with R itself.

The workbooks store 15 significant digits. A cell counts as reproduced when the generated double,
written with 15 significant digits, equals the published value exactly.

Run:  python replay.py      (needs only numpy; writes compare.csv; exits non-zero on any mismatch)
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
S4 = HERE / "supplementary_file_4_s002.csv"
S5 = HERE / "supplementary_file_5_s005.csv"


# ---------------------------------------------------------------- R's RNG, in NumPy -------
def r_set_seed(seed):
    """R's set.seed(seed) for the default Mersenne-Twister: scramble, then load the state."""
    s = seed & 0xFFFFFFFF
    for _ in range(50):
        s = (69069 * s + 1) & 0xFFFFFFFF
    words = []
    for _ in range(625):
        s = (69069 * s + 1) & 0xFFFFFFFF
        words.append(s)
    key = np.array(words[1:], dtype=np.uint32)   # words[0] is R's dummy[0] (mti), reset to 624
    rs = np.random.RandomState()
    rs.set_state(("MT19937", key, 624, 0, 0.0))
    return rs


def unif_rand(rs, n):
    """n uniforms in (0, 1) as R's unif_rand(): 32-bit word * 2^-32, nudged off 0 and 1."""
    w = rs.randint(0, 2**32, size=n, dtype=np.uint32).astype(np.float64)
    u = w * 2.3283064365386963e-10
    i32 = 2.328306437080797e-10
    return np.where(u <= 0.0, 0.5 * i32, np.where(1.0 - u <= 0.0, 1.0 - 0.5 * i32, u))


def _poly(coefs, x):
    r = 0.0
    for c in reversed(coefs):
        r = r * x + c
    return r


def qnorm(p):
    """Wichura's AS241 (PPND16), as in R's qnorm()."""
    q = p - 0.5
    if abs(q) <= 0.425:
        r = 0.180625 - q * q
        return q * _poly([3.3871328727963666080, 1.3314166789178437745e+2, 1.9715909503065514427e+3,
                          1.3731693765509461125e+4, 4.5921953931549871457e+4, 6.7265770927008700853e+4,
                          3.3430575583588128105e+4, 2.5090809287301226727e+3], r) / \
            _poly([1.0, 4.2313330701600911252e+1, 6.8718700749205790830e+2, 5.3941960214247511077e+3,
                   2.1213794301586595867e+4, 3.9307895800092710610e+4, 2.8729085735721942674e+4,
                   5.2264952788528545610e+3], r)
    r = p if q < 0 else 1.0 - p
    r = np.sqrt(-np.log(r))
    if r <= 5.0:
        r -= 1.6
        val = _poly([1.42343711074968357734, 4.63033784615654529590, 5.76949722146069140550,
                     3.64784832476320460504, 1.27045825245236838258, 2.41780725177450611770e-1,
                     2.27238449892691845833e-2, 7.74545014278341407640e-4], r) / \
            _poly([1.0, 2.05319162663775882187, 1.67638483018380384940, 6.89767334985100004550e-1,
                   1.48103976427480074590e-1, 1.51986665636164571966e-2, 5.47593808499534494600e-4,
                   1.05075007164441684324e-9], r)
    else:
        r -= 5.0
        val = _poly([6.65790464350110377720, 5.46378491116411436990, 1.78482653991729133580,
                     2.96560571828504891230e-1, 2.65321895265761230930e-2, 1.24266094738807843860e-3,
                     2.71155556874348757815e-5, 2.01033439929228813265e-7], r) / \
            _poly([1.0, 5.99832206555887937690e-1, 1.36929880922735805310e-1, 1.48753612908506148525e-2,
                   7.86869131145613259100e-4, 1.84631831751005468180e-5, 1.42151175831644588870e-7,
                   2.04426310338993978564e-15], r)
    return -val if q < 0 else val


def rnorm(rs, n, mean, sd):
    """R's rnorm(n, mean, sd) with the default 'Inversion' method: two uniforms per normal."""
    big = 134217728.0
    out = np.empty(n)
    for k in range(n):
        u1, u2 = unif_rand(rs, 2)
        u = float(int(big * u1)) + u2
        out[k] = mean + sd * qnorm(u / big)
    return out


# ---------------------------------------------------------------- the recipe ---------------
CALIBRATOR = 5.24          # dct = ddct + 5.24 in every row of both groups


def file4_group(n, fc_mean, fc_sd, ct_mean, ct_sd):
    rs = r_set_seed(777)
    fc = rnorm(rs, n, fc_mean, fc_sd)            # 2^(-ddCT), draws 0 .. n-1
    ct = rnorm(rs, n, ct_mean, ct_sd)            # CT(PTK2B), draws n .. 2n-1
    ddct = -np.log2(fc)
    dct = ddct + CALIBRATOR
    gapdh = ct - dct
    return {"CT(PTK2B)": ct, "CT(GAPDH)": gapdh, "∆CT": dct, "∆∆CT": ddct, "2^(-∆∆CT)": fc}


gen4 = {"Patient": file4_group(798, 2.83, 0.2, 25, 1.1),
        "Control": file4_group(819, 1.22, 0.1, 27, 1.4)}

# Supplementary File 5: one stream, groups in the sheet's row order
FILE5_GROUPS = [("Control", "TT", 218, 0.999, 0.05), ("Control", "TC", 52, 1.23, 0.15),
                ("Control", "CC", 3, 1.274, 0.14), ("Patient", "TT", 192, 2.742, 0.13),
                ("Patient", "TC", 68, 3.303, 0.14), ("Patient", "CC", 6, 2.566, 0.14)]
rs = r_set_seed(123)
gen5, draw5 = [], []
for sample, genotype, n, mean, sd in FILE5_GROUPS:
    start = len(gen5)
    gen5.extend(rnorm(rs, n, mean, sd))
    draw5.extend(range(start, start + n))


# ---------------------------------------------------------------- compare -----------------
def same15(published_text, g):
    return float(published_text) == float("%.15g" % g)


def diff_text(p, g):
    d = float(p) - g
    return "0" if d == 0 else f"{d:.2e}"


# stream position of each Supplementary File 4 cell (derived columns are not draws)
DRAW4 = {"2^(-∆∆CT)": lambda i, n: i, "CT(PTK2B)": lambda i, n: n + i,
         "CT(GAPDH)": lambda i, n: "", "∆CT": lambda i, n: "", "∆∆CT": lambda i, n: ""}
out, tally = [], {}
COLS4 = ["CT(PTK2B)", "CT(GAPDH)", "∆CT", "∆∆CT", "2^(-∆∆CT)"]
LETTERS = {"Patient": "CDEFG", "Control": "KLMNO"}
rows4 = list(csv.DictReader(open(S4, encoding="utf-8")))
for grp in ("Patient", "Control"):
    rows = [r for r in rows4 if r["group"] == grp]
    assert len(rows) == len(gen4[grp]["CT(PTK2B)"])
    for i, r in enumerate(rows):
        for j, col in enumerate(COLS4):
            g = gen4[grp][col][i]
            ok = same15(r[col], g)
            key = ("s002.xlsx", grp, col)
            t = tally.setdefault(key, [0, 0])
            t[0] += ok
            t[1] += 1
            out.append({"file": "DAD2-18-e70569-s002.xlsx", "cell": f"{LETTERS[grp][j]}{r['sheet_row']}",
                        "group": grp, "sample": r["sample"], "replicate": r["Replicates"], "genotype": "",
                        "column": col, "draw": DRAW4[col](i, len(rows)),
                        "published": r[col], "generated": repr(float(g)), "diff": diff_text(r[col], g)})

rows5 = list(csv.DictReader(open(S5, encoding="utf-8")))
assert len(rows5) == len(gen5) == 539
k = 0
for sample, genotype, n, mean, sd in FILE5_GROUPS:
    for _ in range(n):
        r = rows5[k]
        assert (r["sample"], r["genotype"]) == (sample, genotype)
        g = gen5[k]
        ok = same15(r["expression"], g)
        key = ("s005.xlsx", sample, "expression " + genotype)
        t = tally.setdefault(key, [0, 0])
        t[0] += ok
        t[1] += 1
        out.append({"file": "DAD2-18-e70569-s005.xlsx", "cell": f"A{r['sheet_row']}",
                    "group": sample, "sample": "", "replicate": "", "genotype": genotype,
                    "column": "expression", "draw": draw5[k],
                    "published": r["expression"], "generated": repr(float(g)),
                    "diff": diff_text(r["expression"], g)})
        k += 1

with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0].keys()))
    w.writeheader()
    w.writerows(out)

total = [0, 0]
for (fname, grp, col), (ok, n) in tally.items():
    print(f"{fname:10s} {grp:8s} {col:18s} {ok:4d} of {n:4d}")
    total[0] += ok
    total[1] += n
print(f"{total[0]} of {total[1]} published cells reproduced to all 15 stored digits "
      f"(R set.seed(777) and set.seed(123); rnorm())")
sys.exit(0 if total[0] == total[1] else 1)
