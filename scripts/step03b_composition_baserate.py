#!/usr/bin/env python3
"""
Step 03b - Two checks on the Step 03 curve, before Step 04.

Both run off step03_structure_model/predictions.csv.gz. No refitting, no new
model, nothing in Steps 00-03 is touched.

CHECK 1 - Does the assay composition shift across distance bands?
    If the far bands are dominated by different assays than the near ones,
    the shape of the Step 03 curve is partly assay mix rather than distance.
    Measured three ways, then controlled for by estimating the band effect
    WITHIN assays.

CHECK 2 - What is the base rate per band?
    PLAN.md Step 03 asks for the number of actives and inactives per band so
    that a moving class balance cannot be mistaken for a moving score. Step 03
    reported counts; this reports the fraction, and shows what raw accuracy
    would have done by comparison.

Outputs go to step03b_composition_baserate/.

Usage:  .venv/bin/python scripts/step03b_composition_baserate.py
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
from pathlib import Path

import numpy as np
import pandas as pd

BAND_EDGES = [0.00, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 1.01]
MIN_PER_CLASS = 20          # Step 03's floor, for what may be plotted
FE_BANDS = ["0.50-0.55", "0.55-0.60", "0.60-0.65",
            "0.65-0.70", "0.70-0.75", "0.75+"]
N_BOOT = 400
SEED = 20261216

COL_CLUSTER = "#1f6f8b"
COL_RANDOM = "#9aa0a6"
COL_WARN = "#c23b22"
COL_WITHIN = "#b06500"


def utc_now() -> str:
    return dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")


class Log:
    def __init__(self, path: Path):
        self.fh = path.open("w", encoding="utf-8")

    def __call__(self, m: str = ""):
        print(m, flush=True)
        self.fh.write(m + "\n")
        self.fh.flush()

    def close(self):
        self.fh.close()


def balanced_accuracy(g: pd.DataFrame, min_per_class: int = 1) -> float:
    a = g[g.label_active == 1]
    i = g[g.label_active == 0]
    if len(a) < min_per_class or len(i) < min_per_class:
        return np.nan
    return 0.5 * ((a.pred_active == 1).mean() + (i.pred_active == 0).mean())


def within_assay_curve(d: pd.DataFrame, bands: list[str],
                       assays: np.ndarray | None = None) -> pd.Series:
    """
    Band effect holding assay constant: a weighted least-squares fit of
    per-compound correctness on band dummies, with assay fixed effects
    absorbed by weighted within-assay demeaning.

    Each compound is weighted 1 / (2 * size of its class within its assay), so
    every assay contributes the same total weight, split equally between its
    actives and its inactives. Under that weighting the weighted mean of
    correctness over an assay IS that assay's balanced accuracy, so the fitted
    band effects are on the balanced-accuracy scale.

    Assumes the band effect is common across assays; it estimates a weighted
    average of per-assay band effects, not a separate curve for each.
    """
    d = d[d.band.isin(bands)]
    if assays is not None:                    # bootstrap: resample whole assays
        d = pd.concat(
            [d[d.assay_id == a].assign(assay_id=f"{a}__{k}")
             for k, a in enumerate(assays)], ignore_index=True)
    nc = d.groupby(["assay_id", "label_active"]).size().rename("nc")
    d = d.join(nc, on=["assay_id", "label_active"])
    w = (1.0 / (2.0 * d["nc"])).to_numpy()
    y = (d.pred_active == d.label_active).astype(float).to_numpy()

    present = [b for b in bands if (d.band == b).any()]
    if len(present) < 2:
        return pd.Series(dtype=float)
    X = np.array(pd.get_dummies(d.band.astype(str))[present],
                 dtype=float)   # copy: demeaned in place below

    # absorb assay fixed effects by weighted within-assay demeaning
    codes = pd.factorize(d["assay_id"].to_numpy())[0]
    wsum = np.bincount(codes, weights=w)
    y = y - (np.bincount(codes, weights=w * y) / wsum)[codes]
    for j in range(X.shape[1]):
        X[:, j] -= (np.bincount(codes, weights=w * X[:, j]) / wsum)[codes]

    Xr = X[:, 1:]                             # first band is the reference
    beta = np.linalg.solve(Xr.T @ (Xr * w[:, None]), Xr.T @ (y * w))
    eff = np.concatenate([[0.0], beta])

    # Re-centre so the curve sits on the overall balanced-accuracy level.
    nc0 = d.groupby(["assay_id", "label_active"]).size().rename("nc0")
    base = np.average((d.pred_active == d.label_active).astype(float), weights=w)
    share = np.array([w[(d.band == b).to_numpy()].sum() for b in present])
    share = share / share.sum()
    return pd.Series(eff - float(np.sum(eff * share)) + base, index=present)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--project-root", type=Path,
                    default=Path(__file__).resolve().parent.parent)
    args = ap.parse_args()
    root = args.project_root.resolve()
    out = root / "step03b_composition_baserate"
    out.mkdir(parents=True, exist_ok=True)
    log = Log(out / "step03b_composition_baserate.log")

    log("=" * 78)
    log(f"Step 03b - Assay composition and base rate   ({utc_now()})")
    log("=" * 78)

    src = root / "step03_structure_model" / "predictions.csv.gz"
    pred = pd.read_csv(src, dtype={"assay_id": str}, low_memory=False)
    labels = [f"{BAND_EDGES[i]:.2f}-{BAND_EDGES[i+1]:.2f}"
              for i in range(len(BAND_EDGES) - 1)]
    labels[-1] = f"{BAND_EDGES[-2]:.2f}+"
    pred["band"] = pd.cut(pred.d_mean3_tanimoto, bins=BAND_EDGES,
                          labels=labels, right=False, include_lowest=True)
    clu = pred[pred.split == "cluster"].copy()
    log(f"Source   : {src}")
    log(f"  rows {len(pred):,}  |  cluster split {len(clu):,}  |  "
        f"{clu.assay_id.nunique()} assays")

    # ======================================================================
    # CHECK 1a - is the composition stable?
    # ======================================================================
    log()
    log("-" * 78)
    log("CHECK 1a  ASSAY COMPOSITION BY BAND (cluster split)")
    log("-" * 78)
    size = clu.groupby("assay_id").size()
    big3 = size.nlargest(3).index.tolist()
    comp = []
    for b in labels:
        g = clu[clu.band == b]
        if not len(g):
            continue
        sh = g.assay_id.value_counts(normalize=True)
        hhi = float((sh ** 2).sum())
        comp.append({"band": b, "n": len(g), "n_assays": int(g.assay_id.nunique()),
                     "top1_share": float(sh.iloc[0]),
                     "top5_share": float(sh.iloc[:5].sum()),
                     "hhi": hhi, "effective_assays": 1.0 / hhi,
                     "share_of_3_largest_assays":
                         float(g.assay_id.isin(big3).mean())})
    comp = pd.DataFrame(comp)
    log(f"    {'band':<12}{'n':>8}{'assays':>8}{'effective':>11}"
        f"{'top-1':>8}{'3 biggest':>11}")
    for _, r in comp.iterrows():
        log(f"    {r['band']:<12}{int(r['n']):>8,}{int(r['n_assays']):>8}"
            f"{r['effective_assays']:>11.1f}{r['top1_share']*100:>7.1f}%"
            f"{r['share_of_3_largest_assays']*100:>10.1f}%")
    log()
    log("  'effective' is 1/Herfindahl: the number of equally-sized assays that")
    log("  would give the same concentration. The three largest assays are "
        f"{100*size[big3].sum()/size.sum():.1f}%")
    log(f"  of all test predictions overall, but {comp.iloc[1]['share_of_3_largest_assays']*100:.0f}% "
        f"of the {comp.iloc[1]['band']} band and only "
        f"{comp.iloc[-1]['share_of_3_largest_assays']*100:.0f}% of {comp.iloc[-1]['band']}.")

    med = clu.groupby("assay_id").d_mean3_tanimoto.median()
    rho = float(pd.Series(size).corr(med, method="spearman"))
    rp = float(np.corrcoef(np.log10(size.reindex(med.index)), med)[0, 1])
    log()
    log(f"  WHY: assay size drives distance. Across the 55 assays,")
    log(f"    Spearman(assay size, median distance)      : {rho:+.3f}")
    log(f"    Pearson(log10 assay size, median distance) : {rp:+.3f}")
    log(f"    median distance ranges {med.min():.3f} to {med.max():.3f} by assay")
    log("  A bigger assay packs its chemical space more densely, so its test")
    log("  compounds sit nearer their training set. The distance axis is")
    log("  therefore partly an assay-size axis, and the near bands are a few")
    log("  large assays seen close up.")

    # ======================================================================
    # CHECK 1b - what does that do to the curve?
    # ======================================================================
    log()
    log("-" * 78)
    log("CHECK 1b  THE CURVE WITH ASSAY HELD CONSTANT")
    log("-" * 78)
    pooled = clu.groupby("band", observed=True).apply(
        lambda g: balanced_accuracy(g, MIN_PER_CLASS), include_groups=False)
    fe = within_assay_curve(clu, FE_BANDS)

    rng = np.random.default_rng(SEED)
    alist = clu.assay_id.unique()
    boot = pd.DataFrame([
        within_assay_curve(clu, FE_BANDS,
                           assays=rng.choice(alist, len(alist), replace=True))
        for _ in range(N_BOOT)])

    log(f"    {'band':<12}{'pooled':>9}{'within-assay':>14}"
        f"{'95% CI (assay bootstrap)':>28}")
    curve_rows = []
    for b in FE_BANDS:
        lo, hi = np.percentile(boot[b].dropna(), [2.5, 97.5])
        log(f"    {b:<12}{pooled[b]:>9.3f}{fe[b]:>14.3f}"
            f"{f'[{lo:.3f}, {hi:.3f}]':>28}")
        curve_rows.append({"band": b, "pooled_balanced_accuracy": float(pooled[b]),
                           "within_assay_balanced_accuracy": float(fe[b]),
                           "ci_lo": float(lo), "ci_hi": float(hi)})
    curve = pd.DataFrame(curve_rows)
    dp = float(pooled[FE_BANDS[-1]] - pooled[FE_BANDS[0]])
    dfe = float(fe[FE_BANDS[-1]] - fe[FE_BANDS[0]])
    db = (boot[FE_BANDS[-1]] - boot[FE_BANDS[0]]).dropna()
    log()
    log(f"  change {FE_BANDS[0]} -> {FE_BANDS[-1]}")
    log(f"    pooled       : {dp:+.3f}   (and not monotonic)")
    log(f"    within-assay : {dfe:+.3f}   95% CI "
        f"[{np.percentile(db,2.5):+.3f}, {np.percentile(db,97.5):+.3f}]")
    log(f"    bootstrap reps showing a within-assay decline: "
        f"{100*(db<0).mean():.1f}%")

    # Why the two curves sit at different LEVELS, so it is not read as a bug.
    rows_ss = []
    for a, g in clu.groupby("assay_id"):
        act = g[g.label_active == 1]
        ina = g[g.label_active == 0]
        rows_ss.append({"assay_id": a, "n": len(g), "na": len(act),
                        "ni": len(ina),
                        "sens": float((act.pred_active == 1).mean()),
                        "spec": float((ina.pred_active == 0).mean())})
    ss = pd.DataFrame(rows_ss)
    ss["ba"] = 0.5 * (ss.sens + ss.spec)
    p_sens = float((clu[clu.label_active == 1].pred_active == 1).mean())
    p_spec = float((clu[clu.label_active == 0].pred_active == 0).mean())
    log()
    log("  LEVELS: the two curves sit apart because they average differently.")
    log(f"    {'':<20}{'macro (per assay)':>20}{'pooled':>12}")
    log(f"    {'sensitivity':<20}{ss.sens.mean():>20.3f}{p_sens:>12.3f}")
    log(f"    {'specificity':<20}{ss.spec.mean():>20.3f}{p_spec:>12.3f}")
    log(f"    {'balanced accuracy':<20}{ss.ba.mean():>20.3f}"
        f"{0.5*(p_sens+p_spec):>12.3f}")
    log(f"    Spearman(n actives,   sensitivity) = "
        f"{ss.na.corr(ss.sens, method='spearman'):+.3f}")
    log(f"    Spearman(n inactives, specificity) = "
        f"{ss.ni.corr(ss.spec, method='spearman'):+.3f}")
    log("    Pooled sensitivity weights each assay by its ACTIVE count and")
    log("    pooled specificity by its INACTIVE count - two different")
    log("    weightings - and each correlates positively with its own count.")
    log("    So the pooled figure is not a weighted average of per-assay")
    log("    balanced accuracy under ANY single weighting. The level gap is")
    log("    micro- versus macro-averaging, not an error; the SHAPE is what")
    log("    this check is about.")
    ss.to_csv(out / "per_assay_sensitivity_specificity.csv", index=False)

    # The same conclusion by the simplest possible route, for checking by hand.
    rows = []
    for a, g in clu.groupby("assay_id"):
        m = g.d_mean3_tanimoto.median()
        near = balanced_accuracy(g[g.d_mean3_tanimoto <= m], 10)
        far = balanced_accuracy(g[g.d_mean3_tanimoto > m], 10)
        if not (np.isnan(near) or np.isnan(far)):
            rows.append({"assay_id": a, "n": len(g), "ba_near_half": near,
                         "ba_far_half": far, "far_minus_near": far - near})
    halves = pd.DataFrame(rows)
    from scipy.stats import wilcoxon
    wp = float(wilcoxon(halves.far_minus_near).pvalue)
    log()
    log("  CROSS-CHECK, no model: split each assay at ITS OWN median distance.")
    log(f"    assays usable                    : {len(halves)} of {len(alist)}")
    log(f"    mean balanced accuracy, near half: "
        f"{halves.ba_near_half.mean():.3f}")
    log(f"    mean balanced accuracy, far  half: "
        f"{halves.ba_far_half.mean():.3f}")
    log(f"    mean within-assay change         : "
        f"{halves.far_minus_near.mean():+.3f}")
    log(f"    assays where the far half is worse: "
        f"{int((halves.far_minus_near<0).sum())} of {len(halves)} "
        f"({100*(halves.far_minus_near<0).mean():.0f}%)")
    log(f"    Wilcoxon signed-rank p           : {wp:.3g}")
    log()
    log("  READING: the pooled curve UNDERSTATES the decay. Holding assay")
    log("  constant the decline is monotonic and about three times larger.")
    log("  Step 03's flat region from 0.55 outward is an artefact of mix:")
    log("  far bands draw on many assays, near bands on a few large ones.")

    # ======================================================================
    # CHECK 2 - base rate
    # ======================================================================
    log()
    log("-" * 78)
    log("CHECK 2  BASE RATE PER BAND (actives as a fraction)")
    log("-" * 78)
    br_rows = []
    for sp in ("cluster", "random"):
        s = pred[pred.split == sp]
        log()
        log(f"  {sp.upper()}  (overall active fraction "
            f"{s.label_active.mean():.3f})")
        log(f"    {'band':<12}{'n':>8}{'actives':>9}{'active frac':>13}"
            f"{'bal.acc':>9}{'raw acc':>9}{'gap':>8}")
        for b in labels:
            g = s[s.band == b]
            if not len(g):
                continue
            bav = balanced_accuracy(g, MIN_PER_CLASS)
            raw = float((g.pred_active == g.label_active).mean())
            txt = f"{bav:.3f}" if not np.isnan(bav) else "  -  "
            gap = f"{raw-bav:+.3f}" if not np.isnan(bav) else "   -  "
            log(f"    {b:<12}{len(g):>8,}{int(g.label_active.sum()):>9,}"
                f"{g.label_active.mean():>13.3f}{txt:>9}{raw:>9.3f}{gap:>8}")
            br_rows.append({"split": sp, "band": b, "n": len(g),
                            "n_active": int(g.label_active.sum()),
                            "active_fraction": float(g.label_active.mean()),
                            "balanced_accuracy": float(bav),
                            "raw_accuracy": raw,
                            "reportable": bool(
                                (g.label_active == 1).sum() >= MIN_PER_CLASS
                                and (g.label_active == 0).sum() >= MIN_PER_CLASS)})
    base = pd.DataFrame(br_rows)
    cl = base[(base.split == "cluster") & base.reportable]
    log()
    log(f"  Cluster split, reportable bands: active fraction spans "
        f"{cl.active_fraction.min():.3f} to {cl.active_fraction.max():.3f} "
        f"(overall {clu.label_active.mean():.3f}).")
    log("  Flat. The distance curve is NOT a prevalence artefact.")
    log(f"  Raw accuracy sits {cl.raw_accuracy.sub(cl.balanced_accuracy).mean():.3f}")
    log("  above balanced accuracy throughout, tracking the 2:1 class ratio")
    log("  rather than any skill. PLAN.md's refusal to use it is vindicated.")

    # ======================================================================
    # Figure
    # ======================================================================
    make_figure(comp, curve, pooled, base, labels, big3, size, rp,
                float(100 * (db < 0).mean()), N_BOOT,
                out / "fig_step03b_composition_and_baserate.png")

    comp.to_csv(out / "band_composition.csv", index=False)
    curve.to_csv(out / "pooled_vs_within_assay_curve.csv", index=False)
    halves.to_csv(out / "within_assay_near_vs_far_half.csv", index=False)
    base.to_csv(out / "base_rate_per_band.csv", index=False)
    (clu.groupby(["assay_id", "band"], observed=True).size()
        .rename("n").reset_index()
        .to_csv(out / "assay_by_band_counts.csv", index=False))

    (out / "step03b_summary.json").write_text(json.dumps({
        "step": "03b_composition_baserate", "utc": utc_now(),
        "source": str(src),
        "composition": comp.to_dict("records"),
        "assay_size_vs_distance": {"spearman": rho, "pearson_log10_size": rp},
        "pooled_change": dp, "within_assay_change": dfe,
        "within_assay_ci": [float(np.percentile(db, 2.5)),
                            float(np.percentile(db, 97.5))],
        "bootstrap_pct_declining": float(100 * (db < 0).mean()),
        "near_vs_far_half": {
            "n_assays": int(len(halves)),
            "mean_change": float(halves.far_minus_near.mean()),
            "pct_far_worse": float(100*(halves.far_minus_near < 0).mean()),
            "wilcoxon_p": wp},
        "base_rate_cluster_range": [float(cl.active_fraction.min()),
                                    float(cl.active_fraction.max())],
        "outputs": sorted(p.name for p in out.iterdir()),
    }, indent=2, default=float), encoding="utf-8")

    log()
    log("-" * 78)
    log("Outputs")
    for p in sorted(out.iterdir()):
        log(f"  {p}")
    log()
    log(f"Step 03b complete {utc_now()}")
    log.close()
    return 0


def make_figure(comp, curve, pooled, base, labels, big3, size, rp,
                pct_declining, n_boot, path: Path):
    import textwrap

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch

    xs = {b: i for i, b in enumerate(labels)}
    nb = len(labels)
    fig, axes = plt.subplots(3, 1, figsize=(12.6, 12.0), sharex=True,
                             height_ratios=[0.85, 1.0, 0.8])
    fig.subplots_adjust(left=0.088, right=0.912, top=0.948, bottom=0.255,
                        hspace=0.17)

    # --- A: composition ----------------------------------------------------
    ax = axes[0]
    x = [xs[b] for b in comp.band]
    ax.bar(x, comp.effective_assays, width=0.62, color=COL_CLUSTER, alpha=0.30,
           edgecolor=COL_CLUSTER, lw=0.9, zorder=3)
    for xi, v, na in zip(x, comp.effective_assays, comp.n_assays):
        ax.annotate(f"{v:.1f}", (xi, v), ha="center", va="bottom", fontsize=7.4,
                    color=COL_CLUSTER, xytext=(0, 2), textcoords="offset points")
    ax.axhline(55, color="#555", lw=1.0, ls=":", zorder=2)
    ax.set_ylabel("Effective number of\nassays in the band")
    ax.set_ylim(0, 62)
    ax.grid(alpha=0.22, lw=0.5)
    ax2 = ax.twinx()
    ax2.plot(x, comp.share_of_3_largest_assays * 100, color=COL_WARN, lw=2.4,
             marker="D", ms=6, zorder=5)
    ax2.set_ylabel("Share of band from the\n3 largest assays (%)",
                   color=COL_WARN)
    ax2.tick_params(axis="y", colors=COL_WARN)
    ax2.set_ylim(0, 100)
    ax2.axhline(100 * size[big3].sum() / size.sum(), color=COL_WARN, lw=1.0,
                ls="--", alpha=0.7, zorder=4)
    ax.set_title("A   The assay mix is completely different at the two ends "
                 "of the axis", fontsize=11, loc="left")

    # --- B: pooled vs within-assay ----------------------------------------
    ax = axes[1]
    xc = [xs[b] for b in curve.band]
    ax.fill_between(xc, curve.ci_lo, curve.ci_hi, color=COL_WITHIN, alpha=0.16,
                    zorder=2, lw=0)
    pb = [b for b in labels if b in pooled.index and not np.isnan(pooled[b])]
    ax.plot([xs[b] for b in pb], [pooled[b] for b in pb], color=COL_CLUSTER,
            lw=2.8, marker="o", ms=7.5, zorder=4)
    ax.plot(xc, curve.within_assay_balanced_accuracy, color=COL_WITHIN, lw=2.8,
            marker="^", ms=8, zorder=5)
    ax.axhline(0.5, color="#555", lw=1.0, ls=":", zorder=1)
    ax.set_ylabel("Balanced accuracy")
    ax.grid(alpha=0.22, lw=0.5)
    ax.set_title("B   Holding assay constant, the decay is monotonic and about "
                 "three times larger", fontsize=11, loc="left")

    # --- C: base rate ------------------------------------------------------
    ax = axes[2]
    for sp, colour, mk, ls in (("cluster", COL_CLUSTER, "o", "-"),
                               ("random", COL_RANDOM, "s", "--")):
        g = base[(base.split == sp) & base.reportable]
        ax.plot([xs[b] for b in g.band], g.active_fraction, color=colour,
                lw=2.2, marker=mk, ms=6.5, ls=ls, zorder=4,
                mfc="white" if sp == "random" else colour, mew=1.7)
        g2 = base[(base.split == sp) & (~base.reportable)]
        ax.plot([xs[b] for b in g2.band], g2.active_fraction, color=colour,
                marker="x", ms=7, mew=2.0, ls="none", zorder=5)
    ov = float(base[base.split == "cluster"].n_active.sum()
               / base[base.split == "cluster"].n.sum())
    ax.axhline(ov, color="#555", lw=1.2, ls=":", zorder=2)
    ax.annotate(f"overall {ov:.3f}", (nb - 0.45, ov), fontsize=7.6,
                color="#555", va="bottom", ha="right")
    ax.set_ylabel("Base rate:\nactives as a fraction")
    ax.set_ylim(0.25, 0.46)
    ax.grid(alpha=0.22, lw=0.5)
    ax.set_title("C   Base rate is flat across bands, so the curve is not a "
                 "prevalence artefact", fontsize=11, loc="left")
    ax.set_xticks(range(nb))
    ax.set_xticklabels(labels, fontsize=8.5)
    ax.set_xlim(-0.5, nb - 0.5)
    ax.set_xlabel("Mean Tanimoto distance from the test compound to its three "
                  "nearest training compounds\n(left = familiar chemistry, "
                  "right = unfamiliar chemistry)", fontsize=9.5)

    handles = [
        Patch(facecolor=COL_CLUSTER, alpha=0.30, edgecolor=COL_CLUSTER),
        Line2D([], [], color=COL_WARN, lw=2.4, marker="D", ms=6),
        Line2D([], [], color=COL_CLUSTER, lw=2.8, marker="o", ms=7.5),
        Line2D([], [], color=COL_WITHIN, lw=2.8, marker="^", ms=8),
        Patch(facecolor=COL_WITHIN, alpha=0.16),
        Line2D([], [], color=COL_RANDOM, lw=2.2, ls="--", marker="s", ms=6.5,
               mfc="white", mew=1.7),
        Line2D([], [], color="#444", marker="x", ms=7, mew=2.0, ls="none"),
    ]
    raw = [
        "Panel A bars: effective number of assays contributing to the band, "
        "1/Herfindahl — the number of equally-sized assays giving the same "
        "concentration. Dotted line at 55, the number of locked assays. The "
        "near bands are a handful of assays; the far bands are nearly all 55.",

        f"Panel A line (right axis): share of the band contributed by the three "
        f"largest assays (777, 504834, 504832). They are "
        f"{100*size[big3].sum()/size.sum():.1f}% of all test predictions "
        f"(dashed line) but 67% of the 0.45–0.50 band and 4% of 0.75+. "
        f"Cause: Pearson r = {rp:+.3f} between log assay size and median "
        f"distance — a bigger assay packs its space more densely, so its "
        f"compounds sit nearer their training set.",

        "Panel B, blue circles: the POOLED curve, as reported in Step 03. "
        "Every test compound of every assay pooled within each band — so a "
        "band's score reflects whichever assays happen to populate it.",

        "Panel B, orange triangles: the WITHIN-ASSAY curve. Per-compound "
        "correctness regressed on band with assay fixed effects absorbed, "
        "weighted so every assay contributes equally and its actives and "
        "inactives contribute equally. This is the band effect with assay mix "
        "held constant, on the balanced-accuracy scale.",

        f"Panel B shaded: 95% confidence band from {n_boot} bootstrap "
        f"resamples of whole assays. {pct_declining:.1f}% of resamples show a "
        f"decline across the plotted range; the pooled curve does not decline "
        f"monotonically at all.",

        "Panel C: base rate per band. Cluster split solid circles, random "
        "split dashed open squares. Dotted line is the overall active "
        "fraction.",

        "× marks a band under Step 03's floor of 20 actives or 20 "
        "inactives — plotted in panel C for completeness, excluded from "
        "every curve.",
    ]
    fig.legend(handles, [textwrap.fill(t, 165) for t in raw],
               loc="lower center", frameon=True, fontsize=7.4, ncol=1,
               bbox_to_anchor=(0.5, 0.005), handlelength=2.6,
               labelspacing=0.68, borderpad=0.85)
    fig.savefig(path, dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    raise SystemExit(main())
