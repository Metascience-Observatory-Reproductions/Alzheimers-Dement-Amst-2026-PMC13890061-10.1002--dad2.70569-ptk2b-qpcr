"""Compare the box plots of Figures 1A and 3 with the values of Supplementary Files 4 and 5.

Both figures are raster images inside the article PDF (sources/10.1002--dad2.70569.pdf, from the
PMC Open Access bucket). For each box this script
  1. reads the published box off the image: the two hinges and the median (black horizontal
     lines beside the box centre) and the whisker ends (the extent of the non-white column
     through the box centre), converted to axis units with the figure's own tick marks;
  2. recomputes the same box from the file, as ggplot2's geom_boxplot draws it (quartiles of
     R's type 7, whiskers to the most extreme value within 1.5 IQR of the hinges);
  3. writes both to figure_comparison.csv.

The article is CC BY-NC-ND 4.0, so published pixels are not redistributed here: the overlays on
the published panels go to sources/overlays_local/ (not committed), and the committed images in
overlays/ are replots from the files with the measured published box positions drawn as dashes.

Run after replay.py (reads compare.csv):  python make_overlays.py
"""

import csv
from pathlib import Path

import fitz
import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "10.1002--dad2.70569.pdf"
LOCAL = HERE / "sources" / "overlays_local"
OUT = HERE / "overlays"
SAMPLE_MEANS = "mean of each sample's 3 replicates"
TOL = 0.01                      # axis units; about 3 px in Figure 1A and 2 px in Figure 3

# ---- figure images and axis calibration (pixel rows of labelled tick marks in each image) ----
# Figure 1: page 5 of the PDF, image xref 37 (1800 x 1462 px). Panel A's y axis is the vertical
# line at x = 155; its tick marks (x = 151-153) sit at rows 246 (label 3.5) and 1081.5 (label 1.0).
FIG1 = dict(page=4, xref=37, y_a=246.0, v_a=3.5, y_b=1081.5, v_b=1.0, axis_x=155,
            ticks=[3.5, 3.0, 2.5, 2.0, 1.5, 1.0], crop=(40, 200, 760, 1200))
# Figure 3: page 7, image xref 66 (981 x 742 px). y axis at x = 43; tick marks (x = 40) at rows
# 232 (label 3) and 611.5 (label 1).
FIG3 = dict(page=6, xref=66, y_a=232.0, v_a=3.0, y_b=611.5, v_b=1.0, axis_x=43,
            ticks=[3.0, 2.0, 1.0], crop=(0, 30, 981, 742))
# box centres (pixel columns), read off the images
FIG1_BOXES = [("Control", 308), ("Patient", 561)]
FIG3_BOXES = [("Control", "CC", 192), ("Control", "TC", 298), ("Control", "TT", 404),
              ("Patient", "CC", 618), ("Patient", "TC", 724), ("Patient", "TT", 830)]


def load_image(fig):
    doc = fitz.open(PDF)
    pix = fitz.Pixmap(doc, fig["xref"])
    if pix.alpha or pix.n > 3:
        pix = fitz.Pixmap(fitz.csRGB, pix)
    return np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, 3).astype(int)


def to_value(fig, y):
    return fig["v_b"] + (fig["y_b"] - y) * (fig["v_a"] - fig["v_b"]) / (fig["y_b"] - fig["y_a"])


def to_pixel(fig, v):
    return fig["y_b"] - (v - fig["v_b"]) * (fig["y_b"] - fig["y_a"]) / (fig["v_a"] - fig["v_b"])


def check_ticks(img, fig):
    """Every labelled tick must fall on a dark tick-mark pixel left of the axis (calibration check)."""
    dark = img.max(axis=2) < 110
    for v in fig["ticks"]:
        y = to_pixel(fig, v)
        rows = range(int(np.floor(y)) - 1, int(np.ceil(y)) + 2)
        assert any(dark[r, fig["axis_x"] - 3] for r in rows), (v, y)


def runs(idx):
    out, s, p = [], None, None
    for i in idx:
        if s is None:
            s = p = i
        elif i == p + 1:
            p = i
        else:
            out.append((s, p))
            s = p = i
    if s is not None:
        out.append((s, p))
    return out


def measure_box(img, cx, guess):
    """Pixel rows of (whisker top, upper hinge, median, lower hinge, whisker bottom) of one box."""
    black = img.max(axis=2) < 110
    lines = [((a + b) / 2, b - a + 1) for a, b in runs(np.where(black[:, cx - 25])[0])]
    lines = [ln for ln in lines if abs(ln[0] - guess) < 60]
    med = max(lines, key=lambda ln: ln[1])[0]               # the median line is the thickest
    above = [y for y, w in lines if y < med]
    below = [y for y, w in lines if y > med]
    upper = max(above) if above else float("nan")           # a box flatter than its median line
    lower = min(below) if below else float("nan")           # has no separate hinge lines
    nonwhite = img[:, cx].min(axis=1) < 235
    top = int(med)
    while nonwhite[top - 1]:
        top -= 1
    bot = int(med)
    while nonwhite[bot + 1]:
        bot += 1
    return [top, upper, med, lower, bot]


def agree(p, q):
    """1 or 0; blank when the published statistic cannot be read off the image."""
    return "" if np.isnan(p) else int(abs(p - q) <= TOL)


def ggbox(v):
    v = np.asarray(v, float)
    q1, m, q3 = np.percentile(v, [25, 50, 75])
    iqr = q3 - q1
    return [v[v <= q3 + 1.5 * iqr].max(), q3, m, q1, v[v >= q1 - 1.5 * iqr].min()]


def read_files():
    s4 = list(csv.DictReader(open(HERE / "supplementary_file_4_s002.csv", encoding="utf-8")))
    s5 = list(csv.DictReader(open(HERE / "supplementary_file_5_s005.csv", encoding="utf-8")))
    cmp_ = list(csv.DictReader(open(HERE / "compare.csv", encoding="utf-8")))
    reproduced = {(r["file"], r["cell"]) for r in cmp_
                  if float(r["published"]) == float("%.15g" % float(r["generated"]))}
    return s4, s5, reproduced


def main():
    s4, s5, reproduced = read_files()
    OUT.mkdir(exist_ok=True)
    LOCAL.mkdir(parents=True, exist_ok=True)
    rows = []
    stats = ["whisker_top", "upper_hinge", "median", "lower_hinge", "whisker_bottom"]

    # ---------------- Figure 1A: Control and Patient, against Supplementary File 4 -------------
    img1 = load_image(FIG1)
    check_ticks(img1, FIG1)
    fc = {g: np.array([float(r["2^(-∆∆CT)"]) for r in s4 if r["group"] == g]) for g in ("Control", "Patient")}
    fc_mean = {g: fc[g].reshape(-1, 3).mean(axis=1) for g in fc}
    n_rep = sum(("DAD2-18-e70569-s002.xlsx", f"{'G' if r['group'] == 'Patient' else 'O'}{r['sheet_row']}")
                in reproduced for r in s4)
    fig1_pub = {}
    for grp, cx in FIG1_BOXES:
        guess = to_pixel(FIG1, fc[grp].mean())
        pub = [to_value(FIG1, y) for y in measure_box(img1, cx, guess)]
        fig1_pub[grp] = pub
        for label, vals in (("replicate values (3 per sample)", fc[grp]),
                            (SAMPLE_MEANS, fc_mean[grp])):
            f = ggbox(vals)
            for s, p, q in zip(stats, pub, f):
                rows.append(dict(figure="1A", box=grp, file="s002.xlsx 2^(-∆∆CT)", file_values=label,
                                 n=len(vals), statistic=s, published=round(p, 3), file_value=round(q, 4),
                                 difference=round(p - q, 3), agrees=agree(p, q)))

    # ---------------- Figure 3: six genotype groups, against Supplementary File 5 ---------------
    img3 = load_image(FIG3)
    check_ticks(img3, FIG3)
    fig3_pub, fig3_vals = {}, {}
    for smp, gt, cx in FIG3_BOXES:
        vals = np.array([float(r["expression"]) for r in s5 if r["sample"] == smp and r["genotype"] == gt])
        fig3_vals[(smp, gt)] = vals
        pub = [to_value(FIG3, y) for y in measure_box(img3, cx, to_pixel(FIG3, np.median(vals)))]
        fig3_pub[(smp, gt)] = pub
        f = ggbox(vals)
        for s, p, q in zip(stats, pub, f):
            rows.append(dict(figure="3", box=f"{smp} {gt}", file="s005.xlsx expression", file_values="per sample",
                             n=len(vals), statistic=s, published=round(p, 3), file_value=round(q, 4),
                             difference=round(p - q, 3), agrees=agree(p, q)))

    with open(HERE / "figure_comparison.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    # ---------------- images -------------------------------------------------------------------
    n3 = sum(r["agrees"] == 1 for r in rows if r["figure"] == "3")
    m3 = sum(r["agrees"] != "" for r in rows if r["figure"] == "3")
    n1 = {lab: sum(r["agrees"] == 1 for r in rows if r["figure"] == "1A" and r["file_values"] == lab)
          for lab in ("replicate values (3 per sample)", SAMPLE_MEANS)}

    # replot of Figure 1A (committed)
    fig, ax = plt.subplots(figsize=(6.4, 5.6), dpi=130)
    for i, grp in enumerate(("Control", "Patient")):
        colour = "#00dd00" if grp == "Control" else "#ff0000"
        for dx, vals, ls in ((-0.2, fc[grp], "-"), (0.2, fc_mean[grp], "--")):
            b = ggbox(vals)
            x = i + dx
            ax.add_patch(plt.Rectangle((x - 0.15, b[3]), 0.3, b[1] - b[3], fc=colour, ec="k", alpha=0.55, ls=ls))
            ax.plot([x - 0.15, x + 0.15], [b[2], b[2]], "k", lw=1.5)
            ax.plot([x, x], [b[1], b[0]], "k", lw=0.8, ls=ls)
            ax.plot([x, x], [b[3], b[4]], "k", lw=0.8, ls=ls)
        for v in fig1_pub[grp]:
            ax.plot([i - 0.42, i + 0.42], [v, v], color="#0044cc", lw=1.2)
    ax.plot([], [], color="#0044cc", label="published box (hinges, median, whisker ends), measured")
    ax.add_patch(plt.Rectangle((0, 0), 0, 0, fc="grey", ec="k", alpha=0.55, label="file: replicate values (left)"))
    ax.add_patch(plt.Rectangle((0, 0), 0, 0, fc="grey", ec="k", ls="--", alpha=0.55,
                               label="file: sample means of 3 replicates (right)"))
    ax.set_xticks([0, 1], ["Control", "Patient"])
    ax.set_xlim(-0.6, 1.6)
    ax.set_ylim(0.8, 3.6)
    ax.set_ylabel("PTK2B expression (2^(-∆∆CT))")
    ax.legend(fontsize=7, loc="center left")
    ax.set_title("Fig. 1A replotted from Supplementary File 4 (s002.xlsx):\n"
                 f"published box statistics within ±{TOL}: {n1['replicate values (3 per sample)']} of 10 "
                 f"(replicates), {n1[SAMPLE_MEANS]} of 10 (sample means)",
                 fontsize=8.5)
    ax.text(0.02, 0.01, f"{n_rep} of 1,617 file values in this panel are reproduced by R set.seed(777); rnorm()",
            transform=ax.transAxes, fontsize=7, color="#b00000")
    fig.tight_layout()
    fig.savefig(OUT / "figure_1a_replot.png")
    plt.close(fig)

    # replot of Figure 3 (committed)
    fig, ax = plt.subplots(figsize=(7.2, 5.4), dpi=130)
    colours = {"CC": "#f4895f", "TC": "#ffffbf", "TT": "#91cf60"}
    xs = {("Control", "CC"): -0.25, ("Control", "TC"): 0.0, ("Control", "TT"): 0.25,
          ("Patient", "CC"): 0.75, ("Patient", "TC"): 1.0, ("Patient", "TT"): 1.25}
    for key, x in xs.items():
        vals = fig3_vals[key]
        b = ggbox(vals)
        ax.add_patch(plt.Rectangle((x - 0.1, b[3]), 0.2, b[1] - b[3], fc=colours[key[1]], ec="#b00000", lw=1.2))
        ax.plot([x - 0.1, x + 0.1], [b[2], b[2]], color="#b00000", lw=2)
        ax.plot([x, x], [b[1], b[0]], color="#b00000", lw=1)
        ax.plot([x, x], [b[3], b[4]], color="#b00000", lw=1)
        for v in fig3_pub[key]:
            if np.isnan(v):
                continue
            ax.plot([x - 0.12, x + 0.12], [v, v], color="#0044cc", lw=1, ls=(0, (2, 1)))
    ax.plot([], [], color="#b00000", label="box recomputed from s005.xlsx (all values reproduced by R)")
    ax.plot([], [], color="#0044cc", ls=(0, (2, 1)), label="published box (hinges, median, whisker ends), measured")
    ax.set_xticks([0, 1], ["Control", "Patient"])
    ax.set_xlim(-0.5, 1.5)
    ax.set_ylim(0.6, 3.8)
    ax.set_ylabel("Fold Change of PTK2B")
    ax.legend(fontsize=7, loc="upper left")
    for key, x in xs.items():
        ax.text(x, 0.68, key[1], ha="center", fontsize=7)
    ax.set_title(f"Fig. 3 replotted from Supplementary File 5 (s005.xlsx):\n{n3} of {m3} published box "
                 f"statistics equal the file's within ±{TOL}", fontsize=9)
    fig.tight_layout()
    fig.savefig(OUT / "figure_3_replot.png")
    plt.close(fig)

    # overlays on the published panels (local only: CC BY-NC-ND)
    for name, img, fig_, boxes in (("figure_1a", img1, FIG1, None), ("figure_3", img3, FIG3, None)):
        x0, y0, x1, y1 = fig_["crop"]
        f, axs = plt.subplots(1, 2, figsize=(12, 6), dpi=110)
        for a in axs:
            a.imshow(img[y0:y1, x0:x1].astype(np.uint8), extent=(x0, x1, y1, y0))
            a.axis("off")
        if name == "figure_1a":
            for grp, cx in FIG1_BOXES:
                for vals, col in ((fc[grp], "#0000ff"), (fc_mean[grp], "#ff00ff")):
                    for v in ggbox(vals):
                        axs[1].plot([cx - 90, cx + 90], [to_pixel(FIG1, v)] * 2, color=col, lw=1)
        else:
            for (smp, gt, cx) in FIG3_BOXES:
                for v in ggbox(fig3_vals[(smp, gt)]):
                    axs[1].plot([cx - 50, cx + 50], [to_pixel(FIG3, v)] * 2, color="#ff0000", lw=1)
        axs[0].set_title("as published")
        axs[1].set_title("with the box statistics recomputed from the file")
        f.tight_layout()
        f.savefig(LOCAL / f"{name}_overlay.png")
        plt.close(f)

    for r in rows:
        print(r["figure"], r["box"], r["file_values"], r["statistic"], r["published"], r["file_value"], r["agrees"])


if __name__ == "__main__":
    main()
