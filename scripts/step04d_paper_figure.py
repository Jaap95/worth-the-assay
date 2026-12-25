#!/usr/bin/env python3
"""
Step 04d - the paper figure, rebuilt with honest labels.

Step 04's figure showed three models, one of which, B, was not what its
label said: Step 04b found that the concatenated forest tracks morphology
alone to within 0.008 balanced accuracy and agrees with it on 95.3% of class
calls. The fingerprint had been crowded out of it. A figure the paper rests
on cannot carry a line labelled "structure + cell profile" that is really a
morphology model, so B is dropped from the figure and kept in DECISIONS.md
as the finding it is.

Four lines, all scored on exactly the same test compounds:

    A  structure alone
    C  structure + cell count alone      the cheap control
    E  late fusion                       separate forests, probabilities averaged
    D  morphology alone                  no fingerprint

and the fusion-weight sweep beside them, which is the clearest evidence this
project produced: the crossover is a dial. Turning the weight on morphology
from 0 to 1 moves the change across distance bands smoothly from the
structure-only decay to the morphology-only rise. Blending a flat weak model
into a decaying strong one flattens the curve whatever the flat model knows.

Fits nothing. Reads Step 04's and Step 04b's predictions, recomputes every
number with the shared estimator, and checks the result against Step 04b's
recorded summary before drawing.

Usage:  .venv/bin/python scripts/step04d_paper_figure.py
"""
from __future__ import annotations

import argparse
import json
import sys
import textwrap
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from step04_cell_data import (                       # noqa: E402
    BAND_EDGES, BOOT_SEED, COUNT_PROXY, FE_BANDS, MIN_PER_CLASS, N_BOOT,
    N_TREES, PRIMARY_SPLIT, SEED, THRESHOLD, BandProfile, Log, utc_now,
)
from step04b_morphology_and_fusion import FUSION_WEIGHT   # noqa: E402

SWEEP = np.round(np.arange(0.0, 1.001, 0.05), 3)

LINES = {
    "A": ("structure alone", "#1f6f8b"),
    "C": ("structure + cell count alone", "#4c9a2a"),
    "E": ("late fusion of the two forests", "#c2185b"),
    "D": ("morphology alone, no structure", "#7b4ea3"),
}
COL_WARN = "#c23b22"
COL_GREY = "#9aa0a6"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--project-root", type=Path,
                    default=Path(__file__).resolve().parent.parent)
    ap.add_argument("--n-boot", type=int, default=N_BOOT)
    args = ap.parse_args()
    root = args.project_root.resolve()
    out = root / "step04d_paper_figure"
    out.mkdir(parents=True, exist_ok=True)
    log = Log(out / "step04d_paper_figure.log")

    log("=" * 78)
    log("Step 04d - the paper figure, rebuilt with honest labels")
    log("=" * 78)
    log(f"  started : {utc_now()}")
    log()
    log(textwrap.fill(
        "Step 04's model B is dropped from the figure. Step 04b showed it "
        "tracks morphology alone to within 0.008 balanced accuracy, agrees "
        "with it on 95.3% of class calls and correlates 0.971 with it, "
        "against 0.439 with structure alone. A line labelled 'structure + "
        "cell profile' that is really a morphology model cannot sit in the "
        "figure the paper rests on. It stays in DECISIONS.md as the finding "
        "it is.", 76, initial_indent="  ", subsequent_indent="  "))

    s4 = pd.read_csv(root / "step04_cell_data" / "predictions.csv.gz",
                     dtype={"assay_id": str})
    dd = pd.read_csv(root / "step04b_morphology_fusion" / "predictions_D.csv.gz",
                     dtype={"assay_id": str})
    key = ["assay_id", "split", "fold", "inchikey_block_14char"]
    pred = s4.merge(dd.drop(columns=["label_active"]), on=key, how="inner",
                    validate="one_to_one")
    if len(pred) != len(s4):
        log(f"  STOP: join lost rows, {len(pred):,} of {len(s4):,}")
        log.close()
        return 1
    pred["prob_E"] = ((1 - FUSION_WEIGHT) * pred["prob_A"]
                      + FUSION_WEIGHT * pred["prob_D"])
    pred["pred_E"] = (pred["prob_E"] >= THRESHOLD).astype(int)

    labels = [f"{BAND_EDGES[i]:.2f}-{BAND_EDGES[i+1]:.2f}"
              for i in range(len(BAND_EDGES) - 1)]
    labels[-1] = f"{BAND_EDGES[-2]:.2f}+"
    pred["band"] = pd.cut(pred["d_mean3_tanimoto"], bins=BAND_EDGES,
                          labels=labels, right=False,
                          include_lowest=True).astype(str)
    prim = pred[pred["split"] == PRIMARY_SPLIT].reset_index(drop=True)
    n_assays = int(prim.assay_id.nunique())
    log(f"\n  test predictions ({PRIMARY_SPLIT}) : {len(prim):,} "
        f"over {n_assays} assays")

    bp = BandProfile(prim, FE_BANDS)
    corr = {m: (prim[f"pred_{m}"] == prim["label_active"]).to_numpy(float)
            for m in LINES}
    curves = {m: bp.fit(corr[m]) for m in LINES}

    # --- Check against Step 04b's recorded numbers ------------------------
    log()
    log("-" * 78)
    log("INTEGRITY  recomputed curves against step04b_summary.json")
    log("-" * 78)
    rec = json.loads((root / "step04b_morphology_fusion"
                      / "step04b_summary.json").read_text())["within_assay_curves"]
    worst = 0.0
    for m in LINES:
        g = max(abs(curves[m][b] - rec[m][b]) for b in FE_BANDS)
        log(f"  model {m}  max |difference| = {g:.3e}")
        worst = max(worst, g)
    ok = worst < 1e-9
    log(f"  agree: {'YES' if ok else 'NO'}")
    if not ok:
        log("  STOP: this figure would not match the step it is drawn from.")
        log.close()
        return 1

    # --- Bootstrap --------------------------------------------------------
    log()
    log(f"  Resampling whole assays, {args.n_boot:,} times.")
    rng = np.random.default_rng(BOOT_SEED)
    bc = {m: [] for m in LINES}
    for i in range(args.n_boot):
        s = rng.integers(0, len(bp.assays), len(bp.assays))
        for m in LINES:
            bc[m].append(bp.fit(corr[m], s).reindex(FE_BANDS).to_numpy())
        if (i + 1) % 100 == 0:
            log(f"    {i + 1:,}/{args.n_boot:,}")
    ci = {m: (np.nanpercentile(np.vstack(bc[m]), 2.5, axis=0),
              np.nanpercentile(np.vstack(bc[m]), 97.5, axis=0))
          for m in LINES}

    log()
    log("-" * 78)
    log("THE FIGURE'S NUMBERS  within-assay balanced accuracy")
    log("-" * 78)
    log(f"  {'band':<12}" + "".join(f"{m:>22}" for m in LINES))
    for i, b in enumerate(FE_BANDS):
        log(f"  {b:<12}" + "".join(
            f"{curves[m][b]:>9.3f} [{ci[m][0][i]:.3f},{ci[m][1][i]:.3f}]"
            for m in LINES))
    log(f"  {'change':<12}"
        + "".join(f"{curves[m][FE_BANDS[-1]] - curves[m][FE_BANDS[0]]:>+22.3f}"
                  for m in LINES))

    # --- The sweep --------------------------------------------------------
    log()
    log("-" * 78)
    log("THE FUSION-WEIGHT SWEEP  the crossover is a dial")
    log("-" * 78)
    log(textwrap.fill(
        "Every point is the same two forests. Only the weight on the "
        "morphology forest changes, and it is changed by hand, not fitted. "
        "If morphology knew something about distant chemistry that structure "
        "does not, the change across bands would not be a smooth monotone "
        "function of how much of it you stir in.", 76,
        initial_indent="  ", subsequent_indent="  "))
    sweep, sweep_ci = [], []
    rng2 = np.random.default_rng(BOOT_SEED)
    boot_samples = [rng2.integers(0, len(bp.assays), len(bp.assays))
                    for _ in range(args.n_boot)]
    for w in SWEEP:
        pw = (1 - w) * prim["prob_A"] + w * prim["prob_D"]
        cw = ((pw >= THRESHOLD).astype(int)
              == prim["label_active"]).to_numpy(float)
        c = bp.fit(cw).reindex(FE_BANDS)
        chg = float(c.iloc[-1] - c.iloc[0])
        bs = []
        for s in boot_samples:
            cb = bp.fit(cw, s).reindex(FE_BANDS)
            bs.append(float(cb.iloc[-1] - cb.iloc[0]))
        lo, hi = np.nanpercentile(bs, [2.5, 97.5])
        sweep.append({"weight_on_morphology": float(w),
                      **{b: float(c[b]) for b in FE_BANDS},
                      "change_near_to_far": chg,
                      "ci_lo": float(lo), "ci_hi": float(hi)})
        sweep_ci.append((lo, hi))
    sw = pd.DataFrame(sweep)
    sw.to_csv(out / "fusion_weight_sweep.csv", index=False)
    log(f"\n  {'weight on D':<13}{'change near to far':>20}{'95% CI':>22}")
    for r in sweep:
        band = "[{:+.3f}, {:+.3f}]".format(r["ci_lo"], r["ci_hi"])
        log(f"  {r['weight_on_morphology']:<13.2f}"
            f"{r['change_near_to_far']:>+20.3f}{band:>22}")
    cross = None
    for i in range(1, len(sweep)):
        a, b = sweep[i - 1], sweep[i]
        if a["change_near_to_far"] < 0 <= b["change_near_to_far"]:
            t = (-a["change_near_to_far"]
                 / (b["change_near_to_far"] - a["change_near_to_far"]))
            cross = a["weight_on_morphology"] + t * (
                b["weight_on_morphology"] - a["weight_on_morphology"])
            break
    if cross is not None:
        log(f"\n  The curve crosses zero at a morphology weight of "
            f"about {cross:.2f}: below that the blend still decays with "
            f"distance, above it the blend rises.")

    # --- Counts -----------------------------------------------------------
    log()
    log("-" * 78)
    log("COMPOUNDS AND ASSAYS PER BAND")
    log("-" * 78)
    log(f"  {'band':<12}{'n':>9}{'actives':>9}{'inactives':>11}{'assays':>8}"
        f"{'reportable':>12}")
    band_rows = []
    for b in labels:
        g = prim[prim.band == b]
        na = int((g.label_active == 1).sum())
        ni = int((g.label_active == 0).sum())
        rep = na >= MIN_PER_CLASS and ni >= MIN_PER_CLASS
        if len(g):
            log(f"  {b:<12}{len(g):>9,}{na:>9,}{ni:>11,}"
                f"{g.assay_id.nunique():>8}"
                f"{('yes' if rep else 'too few'):>12}")
        band_rows.append({"band": b, "n_compounds": len(g), "n_active": na,
                          "n_inactive": ni,
                          "n_assays": int(g.assay_id.nunique()),
                          "in_figure": b in FE_BANDS, "reportable": bool(rep)})
    pd.DataFrame(band_rows).to_csv(out / "per_band_counts.csv", index=False)

    rows = []
    for i, b in enumerate(FE_BANDS):
        r = {"band": b}
        for m in LINES:
            r[f"balanced_accuracy_{m}"] = float(curves[m][b])
            r[f"ci_lo_{m}"] = float(ci[m][0][i])
            r[f"ci_hi_{m}"] = float(ci[m][1][i])
        rows.append(r)
    pd.DataFrame(rows).to_csv(out / "paper_figure_curves.csv", index=False)

    (out / "step04d_summary.json").write_text(json.dumps({
        "step": "step04d_paper_figure",
        "generated_utc": utc_now(),
        "supersedes": "step04_cell_data/fig_step04_three_models.png",
        "model_B_dropped_from_figure_because":
            "Step 04b found it tracks morphology alone to within 0.008 "
            "balanced accuracy and agrees with it on 95.3% of class calls; "
            "its label did not describe it. Kept in DECISIONS.md.",
        "lines": {m: LINES[m][0] for m in LINES},
        "n_assays": n_assays,
        "n_test_predictions": int(len(prim)),
        "matches_step04b_summary": bool(ok),
        "max_difference_vs_step04b": float(worst),
        "curves": {m: {b: float(curves[m][b]) for b in FE_BANDS}
                   for m in LINES},
        "change_near_to_far": {
            m: float(curves[m][FE_BANDS[-1]] - curves[m][FE_BANDS[0]])
            for m in LINES},
        "fusion_weight_sweep": sweep,
        "sweep_zero_crossing_weight": cross,
        "per_band_counts": band_rows,
    }, indent=2), encoding="utf-8")

    make_figure(out / "fig_paper_main.png", curves, ci, sw, sweep_ci,
                band_rows, cross, args.n_boot, n_assays, len(prim))

    log()
    log("  Written:")
    for f in ["fig_paper_main.png", "paper_figure_curves.csv",
              "fusion_weight_sweep.csv", "per_band_counts.csv",
              "step04d_summary.json", "step04d_paper_figure.log"]:
        log(f"    {out / f}")
    log(f"\n  finished : {utc_now()}")
    log.close()
    return 0


def make_figure(path, curves, ci, sw, sweep_ci, band_rows, cross,
                n_boot, n_assays, n_pred):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    x = np.arange(len(FE_BANDS))
    byband = {r["band"]: r for r in band_rows}
    fig, axes = plt.subplots(1, 3, figsize=(17.5, 7.0),
                             gridspec_kw={"width_ratios": [1.45, 1.0, 1.0]})
    fig.subplots_adjust(top=0.865, bottom=0.285, wspace=0.30,
                        left=0.052, right=0.955)

    # A - the four curves
    ax = axes[0]
    for m, (name, c) in LINES.items():
        y = curves[m].reindex(FE_BANDS).to_numpy()
        ax.fill_between(x, ci[m][0], ci[m][1], color=c, alpha=0.12, lw=0)
        ax.plot(x, y, "-o", color=c, lw=2.3, ms=5.8, label=f"{m}   {name}")
    ax.axhline(0.5, color=COL_WARN, lw=1.1, ls=":")
    ax.annotate("chance", (len(x) - 1, 0.5), textcoords="offset points",
                xytext=(-6, 4), ha="right", fontsize=8, color=COL_WARN)
    ax.set_xticks(x)
    ax.set_xticklabels(FE_BANDS, rotation=45, ha="right", fontsize=9)
    ax.set_xlabel("distance to the training set\n(mean Tanimoto distance to "
                  "the 3 nearest training compounds)", labelpad=6)
    ax.set_ylabel("balanced accuracy, estimated within assay")
    ax.legend(fontsize=9, loc="upper right", frameon=False)
    ax.set_title("A  Balanced accuracy against distance, within assay",
                 fontsize=11, loc="left")

    # B - the sweep
    ax = axes[1]
    w = sw.weight_on_morphology.to_numpy()
    v = sw.change_near_to_far.to_numpy()
    ax.fill_between(w, [c[0] for c in sweep_ci], [c[1] for c in sweep_ci],
                    color="#555555", alpha=0.12, lw=0)
    ax.plot(w, v, "-", color="#222222", lw=2.3)
    ax.axhline(0, color=COL_WARN, lw=1.2, ls="--")
    if cross is not None:
        ax.axvline(cross, color=COL_GREY, lw=1.0, ls=":")
        ax.annotate(f"crosses zero\nat {cross:.2f}", (cross, 0),
                    textcoords="offset points", xytext=(6, -30),
                    ha="left", fontsize=8, color="#444444")
    for wt, m in [(0.0, "A"), (FUSION_WEIGHT, "E"), (1.0, "D")]:
        k = int(np.argmin(np.abs(w - wt)))
        ax.plot([w[k]], [v[k]], "o", color=LINES[m][1], ms=10, zorder=5)
        ax.annotate(m, (w[k], v[k]), textcoords="offset points",
                    xytext=(0, 0), ha="center", va="center", fontsize=8,
                    color="white", fontweight="bold", zorder=6)
    ax.set_xlabel("weight on the morphology forest\n"
                  "(0 = structure alone, 1 = morphology alone)", labelpad=6)
    ax.set_ylabel("change in balanced accuracy\nfrom the nearest band to the "
                  "furthest")
    ax.set_title("B  The crossover is a dial, not a discovery",
                 fontsize=11, loc="left")

    # C - what is behind each band
    ax = axes[2]
    na = [byband[b]["n_active"] for b in FE_BANDS]
    ni = [byband[b]["n_inactive"] for b in FE_BANDS]
    ax.bar(x - 0.2, ni, width=0.38, color=COL_GREY, label="inactives")
    ax.bar(x + 0.2, na, width=0.38, color=LINES["A"][1], label="actives")
    ax.axhline(MIN_PER_CLASS, color=COL_WARN, lw=1.1, ls="--")
    ax.annotate(f"floor, {MIN_PER_CLASS} per class", (0, MIN_PER_CLASS),
                textcoords="offset points", xytext=(-14, 5), ha="left",
                fontsize=7.5, color=COL_WARN, zorder=6,
                bbox=dict(facecolor="white", edgecolor="none", pad=1.0))
    ax.set_yscale("log")
    ax.set_ylim(1.2, max(max(na), max(ni)) * 25)
    ax2 = ax.twinx()
    ax2.plot(x, [byband[b]["n_assays"] for b in FE_BANDS], "-s",
             color="#b06500", lw=1.6, ms=5, label="assays behind the band")
    ax2.set_ylabel("assays behind the band", color="#b06500", labelpad=4)
    ax2.tick_params(axis="y", colors="#b06500")
    ax2.set_ylim(0, 78)
    ax.set_xticks(x)
    ax.set_xticklabels(FE_BANDS, rotation=45, ha="right", fontsize=9)
    ax.set_xlabel("distance to the training set", labelpad=6)
    ax.set_ylabel("test compounds per band (log scale)")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, fontsize=8.5, loc="upper left",
              frameon=False, ncol=1, handlelength=1.4,
              labelspacing=0.45, borderaxespad=0.5)
    ax.set_title("C  What each point is made of", fontsize=11, loc="left")

    fig.suptitle("Does the cell assay help when chemistry gets strange?",
                 fontsize=14, y=0.955, x=0.012, ha="left")

    ch = {m: curves[m][FE_BANDS[-1]] - curves[m][FE_BANDS[0]] for m in LINES}
    legend = (
        f"A  Balanced accuracy against distance to the training set, for "
        f"four models scored on exactly the same test compounds: A blue, "
        f"structure alone; C green, structure plus the one cell-count "
        f"column; E crimson, late fusion of the structure and morphology "
        f"forests; D purple, morphology alone. Dotted line is chance. "
        f"B  The same two forests throughout, with only the weight on "
        f"morphology changed by hand; it crosses zero at {cross:.2f}. "
        f"C  Actives and inactives per band on a log scale, with the number "
        f"of assays behind each band on the right-hand axis. "
        f"Shading and error bars are 95% intervals from {n_boot:,} bootstrap "
        f"resamples of WHOLE ASSAYS; every point is estimated WITHIN ASSAY, "
        f"with assay fixed effects and each assay weighted equally. "
        f"{n_assays} assays, {n_pred:,} held-out test predictions, "
        f"cluster-held-out 5-fold cross-validation. Methods, settings and "
        f"every caveat are in the text."
    )
    fig.text(0.012, 0.015, textwrap.fill(legend, 296), fontsize=8.1,
             va="bottom", ha="left", color="#222222", linespacing=1.6)
    fig.savefig(path, dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    raise SystemExit(main())
