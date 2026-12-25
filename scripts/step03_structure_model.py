#!/usr/bin/env python3
"""
Step 03 - Structure-only model and distance.

Random forest on Morgan fingerprints alone, trained and evaluated inside the
5-fold splits Step 02 built. For every test compound the distance to its own
training set is recorded, the compounds are banded by that distance, and
balanced accuracy and MCC are reported per band.

Run on BOTH splits, on the same bands, in one figure:

  * CLUSTER split  - primary. Whole structural clusters held out, minimum
    Tanimoto separation 0.60, so no test compound has a near analogue in its
    own training set.
  * RANDOM split   - comparison only, and CONTAMINATED by near-duplicates at
    the near end: 5.85% of its test compounds have a training neighbour at
    Tanimoto similarity >= 0.60 (Step 02). Those compounds can be scored by
    recognition rather than generalisation, so the near bands of the random
    curve measure leakage, not performance. The line is drawn because it is
    the only thing that supplies the near end of the axis at all, which the
    cluster split removes by construction.

Per PLAN.md Step 03 this script:
  * trains a random forest on fingerprints alone;
  * records, per test compound, the mean Tanimoto distance to its three
    nearest training compounds, and that distance standardised against the
    training set's own distribution;
  * keeps distance as a sliding scale and bands it only for plotting;
  * judges on balanced accuracy, with MCC alongside, never raw accuracy;
  * reports actives and inactives per band, and reports a band with too few
    of either as "too few to say" rather than as a point with wide bars.

This is the go/no-go. If balanced accuracy does not fall as distance rises,
there is nothing for the cell data to rescue.

Outputs go to step03_structure_model/.

Usage:  .venv/bin/python scripts/step03_structure_model.py
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
from pathlib import Path

import numpy as np
import pandas as pd

# ---------------------------------------------------------------------------
# Pre-specified configuration. Nothing here is tuned on any test fold.
# ---------------------------------------------------------------------------

N_TREES = 500
MIN_SAMPLES_LEAF = 1
MAX_FEATURES = "sqrt"
CLASS_WEIGHT = "balanced"      # 3:1 cap in the released data; metric is BA
THRESHOLD = 0.5                # fixed, never chosen on test
SEED = 20261215

N_NEIGHBOURS = 3               # matches Step 02's d_mean3

# Shared by BOTH splits. Chosen from the Step 02 distance distribution before
# any model was fitted, not from any accuracy result.
BAND_EDGES = [0.00, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 1.01]

# z-standardised bands, for the PLAN.md-literal supplementary figure.
Z_EDGES = [-np.inf, -2.0, -1.0, -0.5, 0.0, 0.5, 1.0, 2.0, np.inf]

# A band is plotted only with at least this many of EACH class. Mirrors
# Step 01's per-fold floor, which is Jaro's criterion.
MIN_PER_CLASS = 20

SPLITS = ("cluster", "random")


def utc_now() -> str:
    return dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")


class Log:
    def __init__(self, path: Path):
        self.path = path
        self.fh = path.open("w", encoding="utf-8")

    def __call__(self, msg: str = ""):
        print(msg, flush=True)
        self.fh.write(msg + "\n")
        self.fh.flush()

    def close(self):
        self.fh.close()


# ---------------------------------------------------------------------------
# Tanimoto
# ---------------------------------------------------------------------------

def tanimoto_matrix(X: np.ndarray) -> np.ndarray:
    """Full n x n Tanimoto similarity for a binary fingerprint matrix."""
    Xi = X.astype(np.int32)
    inter = Xi @ Xi.T
    popc = Xi.sum(axis=1)
    union = popc[:, None] + popc[None, :] - inter
    with np.errstate(divide="ignore", invalid="ignore"):
        sim = np.where(union > 0, inter / np.maximum(union, 1), 0.0)
    return sim.astype(np.float32)


def mean_k_distance(sim_block: np.ndarray, k: int = N_NEIGHBOURS) -> np.ndarray:
    """Mean Tanimoto DISTANCE to the k most similar columns of sim_block."""
    kk = min(k, sim_block.shape[1])
    part = np.partition(sim_block, -kk, axis=1)[:, -kk:]
    return (1.0 - part.mean(axis=1)).astype(np.float64)


def self_mean_k_distance(sim_sq: np.ndarray, k: int = N_NEIGHBOURS) -> np.ndarray:
    """Same, within one set: each row's k nearest OTHER members."""
    s = sim_sq.copy()
    np.fill_diagonal(s, -np.inf)
    return mean_k_distance(s, k)


# ---------------------------------------------------------------------------
# Metrics
# ---------------------------------------------------------------------------

def metrics(y_true: np.ndarray, y_pred: np.ndarray) -> dict:
    """Balanced accuracy and MCC from the 2x2 table, with the table kept."""
    y_true = np.asarray(y_true).astype(int)
    y_pred = np.asarray(y_pred).astype(int)
    tp = int(((y_true == 1) & (y_pred == 1)).sum())
    tn = int(((y_true == 0) & (y_pred == 0)).sum())
    fp = int(((y_true == 0) & (y_pred == 1)).sum())
    fn = int(((y_true == 1) & (y_pred == 0)).sum())
    sens = tp / (tp + fn) if (tp + fn) else np.nan
    spec = tn / (tn + fp) if (tn + fp) else np.nan
    ba = (sens + spec) / 2 if not (np.isnan(sens) or np.isnan(spec)) else np.nan
    den = np.sqrt(float(tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    mcc = ((tp * tn - fp * fn) / den) if den > 0 else np.nan
    return {"tp": tp, "tn": tn, "fp": fp, "fn": fn,
            "sensitivity": sens, "specificity": spec,
            "balanced_accuracy": ba, "mcc": mcc,
            "n": len(y_true), "n_active": tp + fn, "n_inactive": tn + fp}


def overlap_table(per_band: pd.DataFrame, labels: list[str]) -> pd.DataFrame:
    """
    Bands that are reportable on BOTH splits, with the cluster-minus-random
    difference in each metric.

    A band that one split does not populate at all is absent from per_band, so
    the pivot fills it with NaN. bool(NaN) is True, so every NaN must be
    excluded explicitly or an empty band is mistaken for a reportable one.
    """
    wide = per_band.pivot_table(
        index="band", columns="split",
        values=["balanced_accuracy", "mcc", "n", "reportable"],
        observed=True, aggfunc="first")
    # A split missing from per_band entirely leaves no column at all.
    for field in ("reportable", "n", "balanced_accuracy", "mcc"):
        for split in ("cluster", "random"):
            if (field, split) not in wide.columns:
                return pd.DataFrame()
    rows = []
    for b in labels:
        if b not in wide.index:
            continue
        vals = {}
        ok = True
        for field in ("reportable", "n", "balanced_accuracy", "mcc"):
            for split in ("cluster", "random"):
                v = wide.loc[b, (field, split)]
                if pd.isna(v):
                    ok = False
                    break
                vals[(field, split)] = v
            if not ok:
                break
        if not ok:
            continue
        if not (bool(vals[("reportable", "cluster")])
                and bool(vals[("reportable", "random")])):
            continue
        rows.append({
            "band": b,
            "n_cluster": int(vals[("n", "cluster")]),
            "n_random": int(vals[("n", "random")]),
            "balanced_accuracy_cluster":
                float(vals[("balanced_accuracy", "cluster")]),
            "balanced_accuracy_random":
                float(vals[("balanced_accuracy", "random")]),
            "mcc_cluster": float(vals[("mcc", "cluster")]),
            "mcc_random": float(vals[("mcc", "random")]),
        })
    ov = pd.DataFrame(rows)
    if not ov.empty:
        ov["ba_diff_cluster_minus_random"] = (
            ov["balanced_accuracy_cluster"] - ov["balanced_accuracy_random"])
        ov["mcc_diff_cluster_minus_random"] = (
            ov["mcc_cluster"] - ov["mcc_random"])
    return ov


def band_table(df: pd.DataFrame, band_col: str, labels: list[str],
               group_extra: list[str] | None = None) -> pd.DataFrame:
    """Pooled metrics per (split, band), with the too-few-to-say flag."""
    keys = (group_extra or []) + ["split", band_col]
    rows = []
    for key, g in df.groupby(keys, observed=True):
        if not isinstance(key, tuple):
            key = (key,)
        m = metrics(g["label_active"].to_numpy(), g["pred_active"].to_numpy())
        rec = dict(zip(keys, key))
        rec.update(m)
        rec["reportable"] = bool(m["n_active"] >= MIN_PER_CLASS
                                 and m["n_inactive"] >= MIN_PER_CLASS)
        rows.append(rec)
    out = pd.DataFrame(rows)
    if out.empty:
        return out
    out[band_col] = pd.Categorical(out[band_col], categories=labels,
                                   ordered=True)
    return out.sort_values((group_extra or []) + ["split", band_col])


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--project-root", type=Path,
                    default=Path(__file__).resolve().parent.parent)
    ap.add_argument("--jobs", type=int, default=-1)
    ap.add_argument("--max-assays", type=int, default=0,
                    help="smoke test only: limit the number of assays")
    ap.add_argument("--from-predictions", action="store_true",
                    help="reuse predictions.csv.gz and redo the analysis only")
    args = ap.parse_args()

    from sklearn.ensemble import RandomForestClassifier
    import sklearn

    root = args.project_root.resolve()
    s01 = root / "step01_standardise_audit"
    s02 = root / "step02_splits"
    out = root / "step03_structure_model"
    out.mkdir(parents=True, exist_ok=True)

    log = Log(out / "step03_structure_model.log")
    log("=" * 78)
    log(f"Step 03 - Structure-only model and distance   ({utc_now()})")
    log("=" * 78)
    log(f"  scikit-learn {sklearn.__version__}")
    log(f"  random forest : {N_TREES} trees, max_features={MAX_FEATURES}, "
        f"min_samples_leaf={MIN_SAMPLES_LEAF}")
    log(f"  class_weight  : {CLASS_WEIGHT}   threshold {THRESHOLD} (fixed)")
    log(f"  seed          : {SEED}")
    log(f"  band edges    : {BAND_EDGES}")
    log(f"  floor to plot : >= {MIN_PER_CLASS} actives AND "
        f"{MIN_PER_CLASS} inactives per band")
    log("  Both splits share one set of bands. Nothing below was tuned on a "
        "test fold.")

    # --- Inputs -------------------------------------------------------------
    z = np.load(s01 / "fingerprints_morgan_r2_1024.npz", allow_pickle=True)
    fps = z["fingerprints"].astype(np.uint8)
    blocks = np.asarray(z["blocks"], dtype=object)
    bidx = {b: i for i, b in enumerate(blocks)}
    log()
    log(f"Fingerprints : {fps.shape[0]:,} x {fps.shape[1]:,}  "
        f"(stereochemistry NOT encoded - see audit_stereo_scaffold.txt)")

    splits = pd.read_csv(s02 / "splits.csv.gz")
    dists = pd.read_csv(s02 / "test_distances.csv.gz")
    splits = splits[splits["in_primary"]].copy()
    dists = dists[dists["in_primary"]].copy()
    assays = sorted(splits["assay_id"].unique())
    if args.max_assays:
        assays = assays[:args.max_assays]
        splits = splits[splits["assay_id"].isin(assays)]
        dists = dists[dists["assay_id"].isin(assays)]
    log(f"Splits       : {len(splits):,} assignments, {len(assays)} locked "
        f"primary assays, splits {sorted(splits['split'].unique())}")

    dist_key = dists.set_index(["assay_id", "split", "fold", "block"])[
        ["d_nearest", "d_mean3"]]

    # Reuse an earlier run's predictions if asked: the fitting is the whole
    # cost of this step and the analysis below is cheap to redo.
    pred_path = out / "predictions.csv.gz"
    pred = None
    if args.from_predictions:
        if not pred_path.exists():
            log(f"  --from-predictions given but {pred_path} is absent; "
                f"refitting.")
        else:
            log()
            log("-" * 78)
            log(f"REUSING predictions from {pred_path} - no refitting")
            log("-" * 78)
            pred = pd.read_csv(pred_path)
            n_fits = len(assays) * len(SPLITS) * 5
            max_dist_mismatch = 0.0
            log(f"  test predictions loaded : {len(pred):,}")

    # --- Fit ----------------------------------------------------------------
    if pred is None:
        log()
        log("-" * 78)
        log(f"FITTING  {len(assays)} assays x {len(SPLITS)} splits x 5 folds "
            f"= {len(assays)*len(SPLITS)*5} random forests")
        log("-" * 78)

    if pred is None:
        preds: list[pd.DataFrame] = []
        max_dist_mismatch = 0.0
        n_fits = 0

        for ai, assay in enumerate(assays, 1):
            sub_all = splits[splits["assay_id"] == assay]
            members = sub_all["inchikey_block_14char"].unique()
            rows = np.array([bidx[b] for b in members])
            pos = {b: i for i, b in enumerate(members)}
            sim = tanimoto_matrix(fps[rows])
            Xa = fps[rows]

            for split in SPLITS:
                sub = sub_all[sub_all["split"] == split]
                loc = sub["inchikey_block_14char"].map(pos).to_numpy()
                y = sub["label_active"].to_numpy().astype(int)
                fold = sub["fold"].to_numpy()

                for f in sorted(np.unique(fold)):
                    te = np.where(fold == f)[0]
                    tr = np.where(fold != f)[0]
                    tr_loc, te_loc = loc[tr], loc[te]

                    rf = RandomForestClassifier(
                        n_estimators=N_TREES, max_features=MAX_FEATURES,
                        min_samples_leaf=MIN_SAMPLES_LEAF,
                        class_weight=CLASS_WEIGHT, n_jobs=args.jobs,
                        random_state=SEED,
                    )
                    rf.fit(Xa[tr_loc], y[tr])
                    prob = rf.predict_proba(Xa[te_loc])[:, list(rf.classes_).index(1)]
                    n_fits += 1

                    # Distance to the training set, recomputed here and checked
                    # against Step 02's stored value.
                    d_mean3 = mean_k_distance(sim[np.ix_(te_loc, tr_loc)])
                    d_near = 1.0 - sim[np.ix_(te_loc, tr_loc)].max(axis=1)

                    # Standardised against the TRAINING set's own distribution,
                    # per PLAN.md. Fitted on training compounds only.
                    d_tr = self_mean_k_distance(sim[np.ix_(tr_loc, tr_loc)])
                    mu, sd = float(d_tr.mean()), float(d_tr.std(ddof=1))
                    zsc = (d_mean3 - mu) / sd if sd > 0 else np.zeros_like(d_mean3)

                    blk = sub["inchikey_block_14char"].to_numpy()[te]
                    df = pd.DataFrame({
                        "assay_id": assay, "split": split, "fold": int(f),
                        "inchikey_block_14char": blk,
                        "label_active": y[te],
                        "prob_active": prob,
                        "pred_active": (prob >= THRESHOLD).astype(int),
                        "d_nearest_tanimoto": d_near,
                        "d_mean3_tanimoto": d_mean3,
                        "d_mean3_z_vs_train": zsc,
                        "train_d_mean3_mean": mu,
                        "train_d_mean3_sd": sd,
                    })

                    try:
                        ref = dist_key.loc[(assay, split, int(f))]
                        chk = df.set_index("inchikey_block_14char").join(
                            ref, how="inner")
                        if len(chk):
                            max_dist_mismatch = max(
                                max_dist_mismatch,
                                float((chk["d_mean3_tanimoto"]
                                       - chk["d_mean3"]).abs().max()))
                    except KeyError:
                        pass

                    preds.append(df)

            if ai % 5 == 0 or ai == len(assays):
                log(f"  assay {ai:>2}/{len(assays)}  id {assay:<10} "
                    f"n={len(members):>5,}  fits so far {n_fits}")

        pred = pd.concat(preds, ignore_index=True)
        # Written BEFORE any analysis: the fitting is the expensive part and
        # must not be lost to a bug further down.
        pred.to_csv(pred_path, index=False, compression="gzip")
        log()
        log(f"  predictions written early to {pred_path}")
        log(f"  random forests fitted                 : {n_fits}")
        log(f"  test predictions                      : {len(pred):,}")
        log(f"  max |d_mean3 here - d_mean3 Step 02|  : {max_dist_mismatch:.2e}"
            f"   (integrity check vs step02_splits)")
        if max_dist_mismatch > 1e-4:
            log("  ABORT: distances disagree with Step 02.")
            log.close()
            return 1

    # --- Band ---------------------------------------------------------------
    labels = [f"{BAND_EDGES[i]:.2f}-{BAND_EDGES[i+1]:.2f}"
              for i in range(len(BAND_EDGES) - 1)]
    labels[-1] = f"{BAND_EDGES[-2]:.2f}+"
    pred["band"] = pd.cut(pred["d_mean3_tanimoto"], bins=BAND_EDGES,
                          labels=labels, right=False, include_lowest=True)

    zlabels = ["<-2", "-2..-1", "-1..-0.5", "-0.5..0",
               "0..0.5", "0.5..1", "1..2", ">2"]
    pred["band_z"] = pd.cut(pred["d_mean3_z_vs_train"], bins=Z_EDGES,
                            labels=zlabels, right=False)

    per_band = band_table(pred, "band", labels)
    per_band_z = band_table(pred, "band_z", zlabels)
    per_assay_band = band_table(pred, "band", labels, group_extra=["assay_id"])

    # --- Report -------------------------------------------------------------
    log()
    log("-" * 78)
    log(f"BALANCED ACCURACY AGAINST DISTANCE BAND  (pooled over {len(assays)} assays)")
    log("-" * 78)
    for split in SPLITS:
        tag = ("PRIMARY" if split == "cluster"
               else "COMPARISON - contaminated below 0.45, see legend")
        log()
        log(f"  {split.upper()} split   [{tag}]")
        log(f"    {'band':<12}{'n':>8}{'actives':>9}{'inactives':>11}"
            f"{'bal.acc':>10}{'MCC':>9}   note")
        g = per_band[per_band["split"] == split]
        for _, r in g.iterrows():
            note = "" if r["reportable"] else "too few to say"
            ba = f"{r['balanced_accuracy']:.3f}" if r["reportable"] else "  -  "
            mc = f"{r['mcc']:.3f}" if r["reportable"] else "  -  "
            log(f"    {str(r['band']):<12}{r['n']:>8,}{r['n_active']:>9,}"
                f"{r['n_inactive']:>11,}{ba:>10}{mc:>9}   {note}")

    # --- Gradient: does accuracy fall as distance rises? --------------------
    log()
    log("-" * 78)
    log("THE GO/NO-GO: DOES ACCURACY FALL AS DISTANCE RISES?")
    log("-" * 78)
    gradient = {}
    for split in SPLITS:
        g = per_band[(per_band["split"] == split) & per_band["reportable"]]
        if len(g) < 2:
            continue
        x = np.array([(BAND_EDGES[labels.index(str(b))]
                       + BAND_EDGES[labels.index(str(b)) + 1]) / 2
                      for b in g["band"]])
        x = np.clip(x, 0, 1.0)
        for metric in ("balanced_accuracy", "mcc"):
            yv = g[metric].to_numpy()
            w = g["n"].to_numpy().astype(float)
            slope = float(np.polyfit(x, yv, 1, w=np.sqrt(w))[0])
            gradient[f"{split}_{metric}_slope_per_unit_distance"] = slope
            first, last = float(yv[0]), float(yv[-1])
            gradient[f"{split}_{metric}_first_band"] = first
            gradient[f"{split}_{metric}_last_band"] = last
            gradient[f"{split}_{metric}_drop"] = first - last
            log(f"  {split:<8} {metric:<18} "
                f"nearest reportable band {first:.3f} -> furthest {last:.3f}"
                f"   drop {first-last:+.3f}   slope {slope:+.3f}/unit")

    # --- Agreement in the overlapping range ---------------------------------
    log()
    log("-" * 78)
    log("DO THE TWO CURVES AGREE WHERE THEY OVERLAP?")
    log("-" * 78)

    ov = overlap_table(per_band, labels)
    if not ov.empty:
        log()
        log(f"  Bands reportable on BOTH splits: {len(ov)} "
            f"({ov['band'].iloc[0]} to {ov['band'].iloc[-1]})")
        log(f"    {'band':<12}{'n clu':>8}{'n rnd':>8}{'BA clu':>9}"
            f"{'BA rnd':>9}{'diff':>8}{'MCC clu':>10}{'MCC rnd':>10}"
            f"{'diff':>8}")
        for _, r in ov.iterrows():
            log(f"    {r['band']:<12}{r['n_cluster']:>8,}{r['n_random']:>8,}"
                f"{r['balanced_accuracy_cluster']:>9.3f}"
                f"{r['balanced_accuracy_random']:>9.3f}"
                f"{r['ba_diff_cluster_minus_random']:>+8.3f}"
                f"{r['mcc_cluster']:>10.3f}{r['mcc_random']:>10.3f}"
                f"{r['mcc_diff_cluster_minus_random']:>+8.3f}")
        log()
        log(f"  Pooled bands, mean |BA difference|  : "
            f"{ov['ba_diff_cluster_minus_random'].abs().mean():.4f}")
        log(f"  Pooled bands, max  |BA difference|  : "
            f"{ov['ba_diff_cluster_minus_random'].abs().max():.4f}")

    # Paired per-assay test: the pooled bands mix assays differently between
    # splits, so the honest comparison pairs on (assay, band).
    pa = per_assay_band[per_assay_band["reportable"]]
    piv = pa.pivot_table(index=["assay_id", "band"], columns="split",
                         values="balanced_accuracy", observed=True)
    piv = piv.dropna()
    paired = {}
    if len(piv) >= 5:
        d = (piv["cluster"] - piv["random"]).to_numpy()
        from scipy.stats import wilcoxon
        try:
            stat, p = wilcoxon(d)
        except ValueError:
            stat, p = np.nan, np.nan
        paired = {
            "n_pairs_assay_band": int(len(d)),
            "median_ba_cluster_minus_random": float(np.median(d)),
            "mean_ba_cluster_minus_random": float(d.mean()),
            "iqr_lo": float(np.percentile(d, 25)),
            "iqr_hi": float(np.percentile(d, 75)),
            "pct_pairs_cluster_higher": float(100.0 * (d > 0).mean()),
            "wilcoxon_stat": float(stat), "wilcoxon_p": float(p),
        }
        log()
        log(f"  Paired on (assay, band), both splits reportable: "
            f"{len(d)} pairs")
        log(f"    median BA(cluster) - BA(random)   : "
            f"{np.median(d):+.4f}")
        log(f"    IQR                               : "
            f"[{np.percentile(d,25):+.4f}, {np.percentile(d,75):+.4f}]")
        log(f"    pairs where cluster is higher     : "
            f"{100.0*(d>0).mean():.1f}%")
        log(f"    Wilcoxon signed-rank p            : {p:.3g}")

    # --- Figure -------------------------------------------------------------
    fig_path = out / "fig_step03_accuracy_vs_distance.png"
    make_figure(per_band, labels, ov, fig_path, len(assays))
    figz_path = out / "fig_step03_accuracy_vs_distance_zscore.png"
    make_figure(per_band_z, zlabels, pd.DataFrame(), figz_path, len(assays),
                xlabel="Distance to training set, standardised against the "
                       "training distribution (z)",
                title_suffix=" (standardised distance, supplementary)")

    # --- Write --------------------------------------------------------------
    if not pred_path.exists():
        pred.to_csv(pred_path, index=False, compression="gzip")
    per_band.to_csv(out / "per_band_metrics.csv", index=False)
    per_band_z.to_csv(out / "per_band_metrics_zscore.csv", index=False)
    per_assay_band.to_csv(out / "per_assay_band_metrics.csv", index=False)
    if not ov.empty:
        ov.to_csv(out / "agreement_overlapping_bands.csv", index=False)

    summary = {
        "step": "03_structure_model",
        "utc": utc_now(),
        "sklearn": sklearn.__version__,
        "model": {"n_estimators": N_TREES, "max_features": MAX_FEATURES,
                  "min_samples_leaf": MIN_SAMPLES_LEAF,
                  "class_weight": CLASS_WEIGHT, "threshold": THRESHOLD,
                  "seed": SEED, "features": "Morgan r2 1024-bit, no stereo"},
        "n_assays": len(assays), "n_fits": n_fits,
        "n_test_predictions": int(len(pred)),
        "band_edges": BAND_EDGES,
        "min_per_class_to_report": MIN_PER_CLASS,
        "distance_integrity_max_abs_diff_vs_step02": max_dist_mismatch,
        "gradient": gradient,
        "overlap_bands": ov.to_dict("records") if not ov.empty else [],
        "paired_assay_band": paired,
        "outputs": sorted(p.name for p in out.iterdir()),
    }
    (out / "step03_summary.json").write_text(
        json.dumps(summary, indent=2, default=float), encoding="utf-8")

    log()
    log("-" * 78)
    log("Outputs")
    for p in sorted(out.iterdir()):
        log(f"  {p}")
    log()
    log(f"Step 03 complete {utc_now()}")
    log.close()
    return 0


# ---------------------------------------------------------------------------
# Figure
# ---------------------------------------------------------------------------

COL_CLUSTER = "#1f6f8b"
COL_RANDOM = "#9aa0a6"
COL_WARN = "#c23b22"


def make_figure(per_band: pd.DataFrame, labels: list[str], ov: pd.DataFrame,
                path: Path, n_assays: int,
                xlabel: str | None = None, title_suffix: str = ""):
    import textwrap

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch

    band_col = "band" if "band" in per_band.columns else "band_z"
    xs = {b: i for i, b in enumerate(labels)}
    nb = len(labels)

    fig, axes = plt.subplots(3, 1, figsize=(12.6, 11.2), sharex=True,
                             height_ratios=[1.0, 0.72, 0.60])
    fig.subplots_adjust(left=0.085, right=0.985, top=0.945, bottom=0.255,
                        hspace=0.14)

    # Bands the CLUSTER split cannot populate: leading unreportable bands.
    unreachable = []
    for b in labels:
        row = per_band[(per_band["split"] == "cluster")
                       & (per_band[band_col] == b)]
        if row.empty or not bool(row["reportable"].iloc[0]):
            unreachable.append(xs[b])
        else:
            break

    for ax, metric, name in ((axes[0], "balanced_accuracy",
                              "Balanced accuracy"),
                             (axes[1], "mcc", "MCC")):
        if unreachable:
            ax.axvspan(-0.5, max(unreachable) + 0.5, color=COL_WARN,
                       alpha=0.055, zorder=0, lw=0)
        ax.axhline(0.5 if metric == "balanced_accuracy" else 0.0,
                   color="#555", lw=1.0, ls=":", zorder=2)

        for split, colour, lw, mk, ms, ls in (
                ("random", COL_RANDOM, 2.0, "s", 6.0, "--"),
                ("cluster", COL_CLUSTER, 2.8, "o", 7.5, "-")):
            g = per_band[(per_band["split"] == split) & per_band["reportable"]]
            if g.empty:
                continue
            ax.plot([xs[str(b)] for b in g[band_col]], g[metric].to_numpy(),
                    color=colour, lw=lw, zorder=4 if split == "cluster" else 3,
                    marker=mk, ms=ms, ls=ls, mew=1.8,
                    mfc="white" if split == "random" else colour)

        # "too few to say" markers, nudged apart so both splits are visible
        lo, hi = ax.get_ylim()
        for split, colour, dx in (("cluster", COL_CLUSTER, -0.10),
                                  ("random", COL_RANDOM, 0.10)):
            g = per_band[(per_band["split"] == split) & (~per_band["reportable"])]
            for _, r in g.iterrows():
                b = str(r[band_col])
                if b in xs:
                    ax.plot([xs[b] + dx], [lo + 0.045 * (hi - lo)], marker="x",
                            color=colour, ms=7, mew=2.0, ls="none", zorder=5)
        ax.set_ylim(lo, hi)
        ax.set_ylabel(name)
        ax.grid(alpha=0.25, lw=0.5)
        ax.set_xlim(-0.5, nb - 0.5)

    # --- Panel C: how many of each class sit in each band -------------------
    # Separate bars, not stacked: a stacked bar on a log axis misrepresents
    # the lower segment. These are the two counts the floor rule tests.
    ax = axes[2]
    if unreachable:
        ax.axvspan(-0.5, max(unreachable) + 0.5, color=COL_WARN,
                   alpha=0.055, zorder=0, lw=0)
    w = 0.19
    series = (("cluster", "n_inactive", COL_CLUSTER, 0.30, -0.30),
              ("cluster", "n_active", COL_CLUSTER, 0.92, -0.10),
              ("random", "n_inactive", COL_RANDOM, 0.30, 0.10),
              ("random", "n_active", COL_RANDOM, 0.92, 0.30))
    for split, col, colour, alpha, off in series:
        g = per_band[per_band["split"] == split].set_index(band_col)
        xv = [xs[b] + off for b in labels if b in g.index]
        yv = [max(int(g.loc[b, col]), 0) for b in labels if b in g.index]
        ax.bar(xv, yv, width=w, color=colour, alpha=alpha, zorder=3,
               edgecolor=colour, lw=0.7)
    # total per band, printed once per split
    for split, colour, off in (("cluster", COL_CLUSTER, -0.20),
                               ("random", COL_RANDOM, 0.20)):
        g = per_band[per_band["split"] == split].set_index(band_col)
        for b in labels:
            if b in g.index and int(g.loc[b, "n"]) > 0:
                ax.annotate(f"{int(g.loc[b,'n']):,}",
                            (xs[b] + off, max(int(g.loc[b, "n_active"]),
                                              int(g.loc[b, "n_inactive"]))),
                            ha="center", va="bottom", fontsize=6.4,
                            color=colour, rotation=90, xytext=(0, 3),
                            textcoords="offset points")
    ax.axhline(MIN_PER_CLASS, color=COL_WARN, lw=1.1, ls="--", zorder=4)
    ax.set_yscale("log")
    ax.set_ylim(0.7, None)
    ax.set_ylabel("Test compounds per\nband, by class (log)")
    ax.grid(alpha=0.22, lw=0.5, which="major")
    ax.set_xlim(-0.5, nb - 0.5)

    axes[0].set_title(
        "Structure-only random forest: does prediction decay as chemistry "
        "gets unfamiliar?" + title_suffix, fontsize=12, loc="left")
    axes[2].set_xticks(range(nb))
    axes[2].set_xticklabels(labels, fontsize=8.5)
    axes[2].set_xlabel(
        xlabel or ("Mean Tanimoto distance from the test compound to its three "
                   "nearest training compounds\n(left = familiar chemistry, "
                   "right = unfamiliar chemistry; both splits use these same "
                   "bands)"), fontsize=9.5)

    nc = int(per_band.loc[per_band["split"] == "cluster", "n"].sum())
    nr = int(per_band.loc[per_band["split"] == "random", "n"].sum())

    handles = [
        Line2D([], [], color=COL_CLUSTER, lw=2.8, marker="o", ms=7.5, mew=1.8),
        Line2D([], [], color=COL_RANDOM, lw=2.0, ls="--", marker="s", ms=6,
               mfc="white", mew=1.8),
        Patch(facecolor=COL_WARN, alpha=0.12),
        (Patch(facecolor=COL_CLUSTER, alpha=0.30),
         Patch(facecolor=COL_CLUSTER, alpha=0.92)),
        Line2D([], [], color="#555", lw=1.0, ls=":"),
        Line2D([], [], color="#444", marker="x", ms=7, mew=2.0, ls="none"),
    ]
    raw = [
        f"PRIMARY \u2014 cluster-held-out split (solid line, filled circles). "
        f"Whole structural clusters are held out with a minimum Tanimoto "
        f"separation of 0.60, so no test compound has a near analogue "
        f"anywhere in its own training set. {n_assays} locked assays, 5 folds, "
        f"n={nc:,} test predictions.",

        f"COMPARISON ONLY \u2014 stratified random split, ignoring structure "
        f"(dashed line, open squares). CONTAMINATED BY NEAR-DUPLICATES AT THE "
        f"NEAR END: 5.85% of its test compounds have a training neighbour at "
        f"Tanimoto similarity \u22650.60 (distance <0.40) and 13.4% at "
        f"\u22650.50. Those compounds can be scored by recognising a near-copy "
        f"instead of by generalising, so the left-hand bands of this line "
        f"measure leakage, not predictive performance. It is plotted only "
        f"because it is the sole source of the near end of this axis, which "
        f"the cluster split removes by construction. n={nr:,}.",

        "Shaded: distance bands the cluster split cannot populate. Any curve "
        "drawn there comes from leakage alone and is not a performance "
        "estimate.",

        "Bottom panel: compounds per band. Four bars per band, left to "
        "right \u2014 cluster inactives (pale), cluster actives (solid), "
        "random inactives (pale), random actives (solid). The band total "
        "for each split is printed above its pair. Red dashed line is the "
        f"{MIN_PER_CLASS}-per-class floor that decides whether a band is "
        "plotted above.",

        "Chance performance: balanced accuracy 0.5 (top panel), MCC 0 "
        "(middle panel).",

        f"\u00d7 marks a band held back as \u201ctoo few to say\u201d: fewer "
        f"than {MIN_PER_CLASS} actives or fewer than {MIN_PER_CLASS} "
        f"inactives. No point is plotted for it.",
    ]
    lab = [textwrap.fill(t, 168) for t in raw]
    fig.legend(handles, lab, loc="lower center", frameon=True, fontsize=7.4,
               ncol=1, bbox_to_anchor=(0.5, 0.006), handlelength=2.6,
               labelspacing=0.72, borderpad=0.9,
               handler_map={tuple: __import__(
                   "matplotlib.legend_handler", fromlist=["HandlerTuple"]
               ).HandlerTuple(ndivide=None)})

    fig.savefig(path, dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    raise SystemExit(main())
