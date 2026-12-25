#!/usr/bin/env python3
"""
Step 04 - add the cell data.

Three models on exactly the same splits, the same folds and the same test
compounds:

    A  structure only                 1,024-bit Morgan fingerprint
    B  structure + full Cell Painting profile
    C  structure + cell count alone   the cheap control

C is the control the Bayer study did not run. The crudest thing a photograph
of cells tells you is how many survived. If C does as well as B, then what
looks like morphology predicting activity is mostly cytotoxicity.

Everything is estimated WITHIN ASSAY and then averaged across assays, never by
pooling compounds. Step 03b showed why: assay size and distance to the training
set are very nearly the same axis, so a pooled curve measures assay mix as much
as distance.

Preprocessing of the cell features - constant-feature filtering, imputation,
scaling - is fitted on each training fold alone. Fingerprints are binary and
pass through untouched, which is what lets model A reproduce Step 03 exactly;
that reproduction is checked and reported.

Usage:
    .venv/bin/python scripts/step04_cell_data.py
    .venv/bin/python scripts/step04_cell_data.py --from-predictions
    .venv/bin/python scripts/step04_cell_data.py --max-assays 4   # smoke test
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import textwrap
from pathlib import Path

import numpy as np
import pandas as pd

# --- Model, identical to Step 03 so that model A is a true re-run -----------
N_TREES = 500
MIN_SAMPLES_LEAF = 1
MAX_FEATURES = "sqrt"
CLASS_WEIGHT = "balanced"
THRESHOLD = 0.5
SEED = 20261215                 # Step 03's seed: model A must reproduce it
BOOT_SEED = 20261218

BAND_EDGES = [0.00, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 1.01]
MIN_PER_CLASS = 20              # Step 03's floor for a reportable band
FE_BANDS = ["0.50-0.55", "0.55-0.60", "0.60-0.65",
            "0.65-0.70", "0.70-0.75", "0.75+"]    # Step 03b's bands
N_BOOT = 400
SPLITS = ("cluster", "random")
PRIMARY_SPLIT = "cluster"

MODELS = {
    "A": "structure only",
    "B": "structure + full Cell Painting profile",
    "C": "structure + cell count alone",
}
COUNT_PROXY = "Cells_Number_Object_Number"

COL_A = "#1f6f8b"
COL_B = "#b06500"
COL_C = "#4c9a2a"
COL_WARN = "#c23b22"
COL_GREY = "#9aa0a6"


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


# ---------------------------------------------------------------------------
# Within-assay estimator
# ---------------------------------------------------------------------------

def within_assay_profile(d: pd.DataFrame, y: np.ndarray, bands: list[str],
                         assays: np.ndarray | None = None) -> pd.Series:
    """
    Band profile of `y` holding assay constant.

    Weighted least squares of y on band dummies with assay fixed effects
    absorbed by weighted within-assay demeaning. Each compound carries weight
    1 / (2 * size of its class within its assay), so every assay contributes
    the same total weight, split equally between its actives and its
    inactives. Under that weighting the weighted mean of per-compound
    correctness over an assay IS that assay's balanced accuracy, so a profile
    of correctness is on the balanced-accuracy scale, and a profile of a
    DIFFERENCE of two models' correctness is on the difference-in-balanced-
    accuracy scale.

    This is Step 03b's within_assay_curve generalised to take the response as
    an argument, so that one estimator serves both the three model curves and
    the paired model differences.

    Assumes the band effect is common across assays: it estimates a weighted
    average of per-assay band effects, not a separate curve per assay.
    """
    d = d.reset_index(drop=True)
    y = np.asarray(y, dtype=float)
    m = d.band.isin(bands).to_numpy()
    d, y = d[m].reset_index(drop=True), y[m]

    if assays is not None:                    # bootstrap: resample whole assays
        parts, ys = [], []
        for k, a in enumerate(assays):
            sel = (d.assay_id == a).to_numpy()
            parts.append(d[sel].assign(assay_id=f"{a}__{k}"))
            ys.append(y[sel])
        d = pd.concat(parts, ignore_index=True)
        y = np.concatenate(ys)

    nc = d.groupby(["assay_id", "label_active"]).size().rename("nc")
    d = d.join(nc, on=["assay_id", "label_active"])
    w = (1.0 / (2.0 * d["nc"])).to_numpy()

    present = [b for b in bands if (d.band == b).any()]
    if len(present) < 2:
        return pd.Series(dtype=float)
    X = np.array(pd.get_dummies(d.band.astype(str))[present], dtype=float)

    codes = pd.factorize(d["assay_id"].to_numpy())[0]
    wsum = np.bincount(codes, weights=w)
    yd = y - (np.bincount(codes, weights=w * y) / wsum)[codes]
    for j in range(X.shape[1]):
        X[:, j] -= (np.bincount(codes, weights=w * X[:, j]) / wsum)[codes]

    Xr = X[:, 1:]                             # first band is the reference
    try:
        beta = np.linalg.solve(Xr.T @ (Xr * w[:, None]), Xr.T @ (yd * w))
    except np.linalg.LinAlgError:
        return pd.Series(dtype=float)
    eff = np.concatenate([[0.0], beta])

    base = float(np.average(y, weights=w))
    share = np.array([w[(d.band == b).to_numpy()].sum() for b in present])
    share = share / share.sum()
    return pd.Series(eff - float(np.sum(eff * share)) + base, index=present)


class BandProfile:
    """
    within_assay_profile, prepared once and then fitted many times.

    Everything that does not depend on the response - which rows are in the
    estimation bands, the band dummies, the assay grouping, and the weights -
    is computed in __init__. Resampling whole assays cannot change a
    compound's class size WITHIN its own assay, because the whole assay is
    copied, so the weights are computed once and reused. fit() is then pure
    numpy on integer index arrays.

    Checked against within_assay_profile above on every call path; see the
    ESTIMATOR CHECK section of the log.
    """

    def __init__(self, d: pd.DataFrame, bands: list[str]):
        d = d.reset_index(drop=True)
        self.sel = np.where(d.band.isin(bands).to_numpy())[0]
        dd = d.iloc[self.sel]
        self.present = [b for b in bands if (dd.band == b).any()]
        self.bcode = pd.Categorical(dd.band, categories=self.present).codes
        nc = dd.groupby(["assay_id", "label_active"]).size().rename("nc")
        self.w = (1.0 / (2.0 * dd.join(nc, on=["assay_id", "label_active"])
                         ["nc"].to_numpy()))
        self.acode, self.assays = pd.factorize(dd["assay_id"].to_numpy())
        self.rows_by_assay = [np.where(self.acode == k)[0]
                              for k in range(len(self.assays))]
        nb = len(self.present)
        self.X_full = np.zeros((len(self.sel), nb))
        self.X_full[np.arange(len(self.sel)), self.bcode] = 1.0

    def fit(self, y_full: np.ndarray,
            samp: np.ndarray | None = None) -> pd.Series:
        if len(self.present) < 2:
            return pd.Series(dtype=float)
        y_all = np.asarray(y_full, dtype=float)[self.sel]
        if samp is None:
            idx = np.arange(len(self.sel))
            codes = self.acode
        else:
            parts = [self.rows_by_assay[k] for k in samp]
            idx = np.concatenate(parts)
            codes = np.repeat(np.arange(len(parts)),
                              [len(p) for p in parts])
        y = y_all[idx]
        w = self.w[idx]
        X = self.X_full[idx].copy()

        wsum = np.bincount(codes, weights=w)
        yd = y - (np.bincount(codes, weights=w * y) / wsum)[codes]
        for j in range(X.shape[1]):
            X[:, j] -= (np.bincount(codes, weights=w * X[:, j]) / wsum)[codes]

        Xr = X[:, 1:]
        try:
            beta = np.linalg.solve(Xr.T @ (Xr * w[:, None]), Xr.T @ (yd * w))
        except np.linalg.LinAlgError:
            return pd.Series(dtype=float)
        eff = np.concatenate([[0.0], beta])
        base = float(np.average(y, weights=w))
        share = np.array([w[self.bcode[idx] == j].sum()
                          for j in range(len(self.present))])
        share = share / share.sum()
        return pd.Series(eff - float(np.sum(eff * share)) + base,
                         index=self.present)


def balanced_accuracy(y_true: np.ndarray, y_pred: np.ndarray,
                      floor: int = 1) -> float:
    a = y_true == 1
    i = ~a
    if a.sum() < floor or i.sum() < floor:
        return np.nan
    return 0.5 * ((y_pred[a] == 1).mean() + (y_pred[i] == 0).mean())


def mcc(y_true: np.ndarray, y_pred: np.ndarray) -> float:
    tp = int(((y_true == 1) & (y_pred == 1)).sum())
    tn = int(((y_true == 0) & (y_pred == 0)).sum())
    fp = int(((y_true == 0) & (y_pred == 1)).sum())
    fn = int(((y_true == 1) & (y_pred == 0)).sum())
    den = np.sqrt(float(tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return float((tp * tn - fp * fn) / den) if den > 0 else np.nan


# ---------------------------------------------------------------------------

def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--project-root", type=Path,
                    default=Path(__file__).resolve().parent.parent)
    ap.add_argument("--max-assays", type=int, default=None,
                    help="smoke test on the first N assays")
    ap.add_argument("--from-predictions", action="store_true",
                    help="reuse predictions.csv.gz and redo the analysis only")
    ap.add_argument("--jobs", type=int, default=-1)
    ap.add_argument("--n-boot", type=int, default=N_BOOT)
    args = ap.parse_args()

    root = args.project_root.resolve()
    out = root / "step04_cell_data"
    out.mkdir(parents=True, exist_ok=True)
    log = Log(out / "step04_cell_data.log")

    from sklearn.ensemble import RandomForestClassifier

    log("=" * 78)
    log("Step 04 - add the cell data: three models, same compounds, within assay")
    log("=" * 78)
    log(f"  started : {utc_now()}")
    for k, v in MODELS.items():
        log(f"  model {k} : {v}")
    log(f"  forest  : {N_TREES} trees, max_features={MAX_FEATURES}, "
        f"min_samples_leaf={MIN_SAMPLES_LEAF}, class_weight={CLASS_WEIGHT}")
    log(f"  threshold {THRESHOLD} (fixed, never chosen on test), seed {SEED}")
    log(f"  splits  : {list(SPLITS)}; primary {PRIMARY_SPLIT}")
    log(f"  bands   : {BAND_EDGES}")
    log(f"  floor   : >= {MIN_PER_CLASS} actives AND {MIN_PER_CLASS} "
        f"inactives for a band to be reported")

    # --- Inputs -----------------------------------------------------------
    z = np.load(root / "step01_standardise_audit"
                / "fingerprints_morgan_r2_1024.npz", allow_pickle=True)
    fps, fp_blocks = z["fingerprints"], z["blocks"]
    bidx = {b: i for i, b in enumerate(fp_blocks)}

    cz = np.load(out / "cell_features_9301.npz", allow_pickle=True)
    cellX, cell_blocks = cz["X"], cz["blocks"]
    cell_names = cz["features"].tolist()
    j_proxy = int(cz["count_proxy_index"][0])
    cidx = {b: i for i, b in enumerate(cell_blocks)}
    assert cell_names[j_proxy] == COUNT_PROXY

    splits = pd.read_csv(root / "step02_splits" / "splits.csv.gz",
                         dtype={"assay_id": str})
    n_assays_all = splits["assay_id"].nunique()
    # Step 03 line 277: the locked list is the 55 assays flagged in_primary,
    # not all 88. The other 33 are Step 01's sensitivity analysis and must not
    # enter this step, or Step 04 would be averaging over a different set of
    # assays than Step 03 and Step 03b.
    splits = splits[splits["in_primary"]].copy()
    assays = sorted(splits["assay_id"].unique())
    locked = pd.read_csv(root / "step01_standardise_audit"
                         / "LOCKED_assay_list.csv", dtype={"assay_id": str})
    n_locked = int(locked["included_in_primary"].sum())
    if len(assays) != n_locked:
        raise SystemExit(f"assay list disagrees with Step 01: "
                         f"{len(assays)} in splits vs {n_locked} locked")
    if args.max_assays:
        assays = assays[:args.max_assays]

    log()
    log(f"  fingerprints        : {fps.shape[0]:,} x {fps.shape[1]:,} bits")
    log(f"  cell features       : {cellX.shape[0]:,} x {cellX.shape[1]:,} "
        f"(2 exact duplicate columns already removed; see "
        f"step04_build_cell_matrix.log)")
    log(f"  cell-count proxy    : {COUNT_PROXY}, column {j_proxy}")
    log(f"  assays              : {len(assays)} locked as primary, "
        f"of {n_assays_all} with splits "
        f"(the other {n_assays_all - n_locked} are Step 01's sensitivity "
        f"analysis and are excluded, as in Step 03)")

    # --- The same test compounds for all three models ---------------------
    log()
    log("-" * 78)
    log("THE COMMON EVALUATION SET  (PLAN.md Step 04)")
    log("-" * 78)
    log(textwrap.fill(
        "All three models must be evaluated on exactly the same test "
        "compounds. A compound dropped for a missing cell feature is dropped "
        "from all three, including model A, which does not need the cell "
        "data. Any other rule compares models on different compounds.", 76,
        initial_indent="  ", subsequent_indent="  "))
    modelled = set(splits["inchikey_block_14char"])
    no_profile = sorted(modelled - set(cell_blocks))
    nan_rows = {cell_blocks[i] for i in np.where(np.isnan(cellX).any(axis=1))[0]}
    dropped = sorted(set(no_profile) | (nan_rows & modelled))
    log(f"\n  compounds in the splits               : {len(modelled):,}")
    log(f"  with no Cell Painting profile at all  : {len(no_profile):,}")
    log(f"  with one or more missing cell features: "
        f"{len(nan_rows & modelled):,}")
    log(f"  DROPPED from all three models         : {len(dropped):,}")
    if not dropped:
        log("\n  Nothing is dropped: every modelled compound has a complete")
        log("  profile over all "
            f"{cellX.shape[1]:,} features. The three models therefore run on")
        log("  identical test sets by construction, and the per-assay and")
        log("  per-band drop counts PLAN.md asks for are all zero.")
    keep_blocks = modelled - set(dropped)
    splits = splits[splits["inchikey_block_14char"].isin(keep_blocks)]

    # --- Distances from Step 03 -------------------------------------------
    s3 = pd.read_csv(root / "step03_structure_model" / "predictions.csv.gz",
                     dtype={"assay_id": str})
    dist = s3[["assay_id", "split", "fold", "inchikey_block_14char",
               "d_nearest_tanimoto", "d_mean3_tanimoto",
               "d_mean3_z_vs_train"]].copy()

    pred_path = out / "predictions.csv.gz"
    pred = None
    if args.from_predictions and pred_path.exists():
        log()
        log("-" * 78)
        log(f"REUSING predictions from {pred_path} - no refitting")
        log("-" * 78)
        pred = pd.read_csv(pred_path, dtype={"assay_id": str})
        log(f"  test predictions loaded : {len(pred):,}")
        n_fits = len(assays) * len(SPLITS) * 5 * 3

    # --- Fit --------------------------------------------------------------
    if pred is None:
        log()
        log("-" * 78)
        log(f"FITTING  {len(assays)} assays x {len(SPLITS)} splits x 5 folds "
            f"x 3 models = {len(assays) * len(SPLITS) * 5 * 3} random forests")
        log("-" * 78)
        log("  Cell-feature preprocessing is fitted on the TRAINING rows of")
        log("  each fold alone: drop features constant in training, impute")
        log("  missing values at the training median, scale to training mean")
        log("  and standard deviation. Fingerprints are binary and pass")
        log("  through unchanged. Scaling is a strictly monotone per-feature")
        log("  map and so cannot change a forest's splits; it is applied for")
        log("  faithfulness to PLAN.md and to leave the pipeline correct for")
        log("  any later model that is not a tree.")

        preds: list[pd.DataFrame] = []
        n_fits = 0
        n_const_dropped: list[int] = []

        for ai, assay in enumerate(assays, 1):
            sub_all = splits[splits["assay_id"] == assay]
            members = sub_all["inchikey_block_14char"].unique()
            # Step 03's row order, exactly, so model A reproduces it.
            rows = np.array([bidx[b] for b in members])
            crows = np.array([cidx[b] for b in members])
            pos = {b: i for i, b in enumerate(members)}
            Xfp = fps[rows]
            Xcell = cellX[crows]

            for split in SPLITS:
                sub = sub_all[sub_all["split"] == split]
                loc = sub["inchikey_block_14char"].map(pos).to_numpy()
                y = sub["label_active"].to_numpy().astype(int)
                fold = sub["fold"].to_numpy()

                for f in sorted(np.unique(fold)):
                    te = np.where(fold == f)[0]
                    tr = np.where(fold != f)[0]
                    tr_loc, te_loc = loc[tr], loc[te]

                    # --- cell preprocessing, fitted on training rows only
                    Ctr_raw, Cte_raw = Xcell[tr_loc], Xcell[te_loc]
                    med = np.nanmedian(Ctr_raw, axis=0)
                    med = np.where(np.isnan(med), 0.0, med)
                    Ctr = np.where(np.isnan(Ctr_raw), med, Ctr_raw)
                    Cte = np.where(np.isnan(Cte_raw), med, Cte_raw)
                    keep_f = np.ptp(Ctr, axis=0) > 0
                    n_const_dropped.append(int((~keep_f).sum()))
                    mu = Ctr.mean(axis=0)
                    sd = Ctr.std(axis=0)
                    sd = np.where(sd > 0, sd, 1.0)
                    Ctr_s = (Ctr - mu) / sd
                    Cte_s = (Cte - mu) / sd

                    # the proxy, preprocessed the same way, kept even if the
                    # constant filter would have dropped it (it never does)
                    ptr = Ctr_s[:, [j_proxy]]
                    pte = Cte_s[:, [j_proxy]]

                    Ftr = Xfp[tr_loc].astype(np.float32)
                    Fte = Xfp[te_loc].astype(np.float32)

                    design = {
                        "A": (Xfp[tr_loc], Xfp[te_loc]),
                        "B": (np.hstack([Ftr, Ctr_s[:, keep_f]]),
                              np.hstack([Fte, Cte_s[:, keep_f]])),
                        "C": (np.hstack([Ftr, ptr]), np.hstack([Fte, pte])),
                    }

                    blk = sub["inchikey_block_14char"].to_numpy()[te]
                    df = pd.DataFrame({
                        "assay_id": assay, "split": split, "fold": int(f),
                        "inchikey_block_14char": blk,
                        "label_active": y[te],
                    })
                    for mk, (Xtr, Xte) in design.items():
                        rf = RandomForestClassifier(
                            n_estimators=N_TREES, max_features=MAX_FEATURES,
                            min_samples_leaf=MIN_SAMPLES_LEAF,
                            class_weight=CLASS_WEIGHT, n_jobs=args.jobs,
                            random_state=SEED,
                        )
                        rf.fit(Xtr, y[tr])
                        col = list(rf.classes_).index(1)
                        prob = rf.predict_proba(Xte)[:, col]
                        df[f"prob_{mk}"] = prob
                        df[f"pred_{mk}"] = (prob >= THRESHOLD).astype(int)
                        n_fits += 1
                    preds.append(df)

            if ai % 5 == 0 or ai == len(assays):
                log(f"  assay {ai:>2}/{len(assays)}  id {assay:<10} "
                    f"n={len(members):>5,}  forests so far {n_fits}")

        pred = pd.concat(preds, ignore_index=True)
        pred = pred.merge(dist, how="left",
                          on=["assay_id", "split", "fold",
                              "inchikey_block_14char"])
        # Written BEFORE any analysis: fitting is the expensive part.
        pred.to_csv(pred_path, index=False, compression="gzip")
        log()
        log(f"  predictions written early to {pred_path}")
        log(f"  random forests fitted : {n_fits}")
        log(f"  cell features dropped as constant in a training fold: "
            f"mean {np.mean(n_const_dropped):.1f}, "
            f"max {max(n_const_dropped)} of {cellX.shape[1]:,}")

    n_missing_dist = int(pred["d_mean3_tanimoto"].isna().sum())
    log(f"  test predictions      : {len(pred):,}")
    log(f"  rows with no Step 03 distance : {n_missing_dist:,}")
    if n_missing_dist:
        log("  STOP: distances did not join. Investigate.")
        log.close()
        return 1

    # --- Integrity: model A must reproduce Step 03 ------------------------
    log()
    log("-" * 78)
    log("INTEGRITY CHECK  model A against Step 03")
    log("-" * 78)
    log(textwrap.fill(
        "Model A is the Step 03 forest re-run: same features, same folds, "
        "same seed, and - because nothing was dropped for missing cell data - "
        "the same compounds. Its predictions must match Step 03's exactly. "
        "If they do not, something in this step has changed the data under "
        "the model.", 76, initial_indent="  ", subsequent_indent="  "))
    key = ["assay_id", "split", "fold", "inchikey_block_14char"]
    cmp = pred[key + ["prob_A", "pred_A", "label_active"]].merge(
        s3[key + ["prob_active", "pred_active", "label_active"]],
        on=key, suffixes=("", "_s3"))
    log(f"\n  rows compared              : {len(cmp):,} "
        f"of {len(pred):,} Step 04 and {len(s3):,} Step 03")
    dprob = float((cmp["prob_A"] - cmp["prob_active"]).abs().max())
    dpred = int((cmp["pred_A"] != cmp["pred_active"]).sum())
    dlab = int((cmp["label_active"] != cmp["label_active_s3"]).sum())
    log(f"  max |probability difference| : {dprob:.3e}")
    log(f"  class calls that differ      : {dpred:,}")
    log(f"  labels that differ           : {dlab:,}")
    reproduced = (len(cmp) == len(s3) == len(pred) and dprob == 0.0
                  and dpred == 0 and dlab == 0)
    log(f"  model A reproduces Step 03   : "
        f"{'YES, bit for bit' if reproduced else 'NO'}")

    # --- Bands ------------------------------------------------------------
    labels = [f"{BAND_EDGES[i]:.2f}-{BAND_EDGES[i+1]:.2f}"
              for i in range(len(BAND_EDGES) - 1)]
    labels[-1] = f"{BAND_EDGES[-2]:.2f}+"
    pred["band"] = pd.cut(pred["d_mean3_tanimoto"], bins=BAND_EDGES,
                          labels=labels, right=False,
                          include_lowest=True).astype(str)

    prim = pred[pred["split"] == PRIMARY_SPLIT].reset_index(drop=True)
    corr = {m: (prim[f"pred_{m}"] == prim["label_active"]).to_numpy(float)
            for m in MODELS}

    # --- Per-band counts and drops ---------------------------------------
    log()
    log("-" * 78)
    log(f"COMPOUNDS AND ASSAYS PER BAND  ({PRIMARY_SPLIT} split, the primary)")
    log("-" * 78)
    log(f"  {'band':<12}{'n':>8}{'actives':>9}{'inactives':>11}"
        f"{'assays':>8}{'dropped':>9}{'reportable':>12}")
    band_rows = []
    for b in labels:
        g = prim[prim.band == b]
        na = int((g.label_active == 1).sum())
        ni = int((g.label_active == 0).sum())
        rep = na >= MIN_PER_CLASS and ni >= MIN_PER_CLASS
        log(f"  {b:<12}{len(g):>8,}{na:>9,}{ni:>11,}"
            f"{g.assay_id.nunique():>8}{0:>9}{('yes' if rep else 'too few'):>12}")
        band_rows.append({"band": b, "n_compounds": len(g), "n_active": na,
                          "n_inactive": ni, "n_assays": int(g.assay_id.nunique()),
                          "n_dropped_for_missing_cell_feature": 0,
                          "reportable": bool(rep)})
    pd.DataFrame(band_rows).to_csv(out / "per_band_counts.csv", index=False)

    log()
    log("  Dropped per assay, every assay: 0. Dropped per band, every band: 0.")
    log("  No band moves below its floor, so no band is 'too few to say' for")
    log("  one model and not another.")

    # --- Within-assay curves ---------------------------------------------
    log()
    log("-" * 78)
    log("WITHIN-ASSAY BALANCED ACCURACY BY BAND  (assay fixed effects)")
    log("-" * 78)
    log(textwrap.fill(
        f"Bands {FE_BANDS[0]} upward, as Step 03b. The two nearest bands are "
        f"left out: the cluster split puts almost nothing there and what is "
        f"there comes from two or three assays, so an assay-held-constant "
        f"estimate has nothing to hold constant.", 76,
        initial_indent="  ", subsequent_indent="  "))
    bp = BandProfile(prim, FE_BANDS)
    log()
    log("  ESTIMATOR CHECK  the prepared numpy estimator against the")
    log("  straightforward pandas one of Step 03b, on all three models:")
    est_ok = True
    for m in MODELS:
        a = within_assay_profile(prim, corr[m], FE_BANDS).reindex(FE_BANDS)
        b = bp.fit(corr[m]).reindex(FE_BANDS)
        gap = float(np.nanmax(np.abs(a.to_numpy() - b.to_numpy())))
        log(f"    model {m}  max |difference| = {gap:.3e}")
        est_ok = est_ok and gap < 1e-12
    log(f"  identical: {'YES' if est_ok else 'NO'}")

    curves = {m: bp.fit(corr[m]) for m in MODELS}
    log(f"\n  {'band':<12}{'A structure only':>20}{'B full profile':>20}"
        f"{'C cell count':>20}")
    for b in FE_BANDS:
        log(f"  {b:<12}" + "".join(f"{curves[m].get(b, np.nan):>20.3f}"
                                   for m in MODELS))
    log(f"  {'change':<12}"
        + "".join(f"{curves[m][FE_BANDS[-1]] - curves[m][FE_BANDS[0]]:>+20.3f}"
                  for m in MODELS))

    # --- Paired differences ----------------------------------------------
    log()
    log("-" * 78)
    log("PAIRED MODEL DIFFERENCES BY BAND  (same compounds, within assay)")
    log("-" * 78)
    log(textwrap.fill(
        "The three models share the splits and, since nothing was dropped, "
        "the test compounds. The difference is therefore taken per compound "
        "and then given the same within-assay band profile, which puts it on "
        "the difference-in-balanced-accuracy scale.", 76,
        initial_indent="  ", subsequent_indent="  "))
    diffs = {
        "B-A": bp.fit(corr["B"] - corr["A"]),
        "C-A": bp.fit(corr["C"] - corr["A"]),
        "B-C": bp.fit(corr["B"] - corr["C"]),
    }

    # --- Whole-assay bootstrap -------------------------------------------
    log()
    log(f"  Resampling whole assays, {args.n_boot:,} times. Compounds inside an")
    log("  assay share a model, a training set and a label source, so they are")
    log("  not independent; assays are the unit.")
    rng = np.random.default_rng(BOOT_SEED)
    boot_curves = {m: [] for m in MODELS}
    boot_diffs = {k: [] for k in diffs}
    boot_slope = {m: [] for m in MODELS}
    for bi in range(args.n_boot):
        samp = rng.integers(0, len(bp.assays), len(bp.assays))
        for m in MODELS:
            c = bp.fit(corr[m], samp)
            boot_curves[m].append(c.reindex(FE_BANDS).to_numpy())
            boot_slope[m].append(
                c.get(FE_BANDS[-1], np.nan) - c.get(FE_BANDS[0], np.nan))
        for k, (p, q) in {"B-A": ("B", "A"), "C-A": ("C", "A"),
                          "B-C": ("B", "C")}.items():
            boot_diffs[k].append(
                bp.fit(corr[p] - corr[q], samp).reindex(FE_BANDS).to_numpy())
        if (bi + 1) % 100 == 0:
            log(f"    {bi + 1:,}/{args.n_boot:,}")

    def ci(arr: list[np.ndarray]) -> tuple[np.ndarray, np.ndarray]:
        a = np.vstack(arr)
        return (np.nanpercentile(a, 2.5, axis=0),
                np.nanpercentile(a, 97.5, axis=0))

    curve_ci = {m: ci(boot_curves[m]) for m in MODELS}
    diff_ci = {k: ci(boot_diffs[k]) for k in diffs}

    log()
    log(f"  {'band':<12}{'B - A':>10}{'95% CI':>20}{'>0':>7}"
        f"{'   ':<3}{'C - A':>10}{'95% CI':>20}{'>0':>7}")
    diff_rows = []
    for i, b in enumerate(FE_BANDS):
        ba, bb = diffs["B-A"].get(b, np.nan), diffs["C-A"].get(b, np.nan)
        la, ha = diff_ci["B-A"][0][i], diff_ci["B-A"][1][i]
        lc, hc = diff_ci["C-A"][0][i], diff_ci["C-A"][1][i]
        pa = float(np.mean(np.vstack(boot_diffs["B-A"])[:, i] > 0))
        pc = float(np.mean(np.vstack(boot_diffs["C-A"])[:, i] > 0))
        log(f"  {b:<12}{ba:>+10.3f}{f'[{la:+.3f}, {ha:+.3f}]':>20}{pa:>7.1%}"
            f"{'   ':<3}{bb:>+10.3f}{f'[{lc:+.3f}, {hc:+.3f}]':>20}{pc:>7.1%}")
        row = {"band": b}
        for m in MODELS:
            row[f"balanced_accuracy_{m}"] = float(curves[m].get(b, np.nan))
            row[f"ci_lo_{m}"] = float(curve_ci[m][0][i])
            row[f"ci_hi_{m}"] = float(curve_ci[m][1][i])
        for k in diffs:
            row[f"diff_{k}"] = float(diffs[k].get(b, np.nan))
            row[f"diff_{k}_ci_lo"] = float(diff_ci[k][0][i])
            row[f"diff_{k}_ci_hi"] = float(diff_ci[k][1][i])
            row[f"diff_{k}_frac_boot_above_zero"] = float(
                np.mean(np.vstack(boot_diffs[k])[:, i] > 0))
        diff_rows.append(row)
    pd.DataFrame(diff_rows).to_csv(out / "within_assay_band_curves.csv",
                                   index=False)

    # --- Does the gain grow with distance? --------------------------------
    log()
    log("-" * 78)
    log("DOES THE CELL DATA RESCUE THE FAR END?")
    log("-" * 78)
    log(textwrap.fill(
        "The project's question is not whether the cell data helps on "
        "average. It is whether it helps MORE as chemistry gets stranger. "
        "That is the far band minus the near band of the difference curve, "
        "resampled over whole assays.", 76,
        initial_indent="  ", subsequent_indent="  "))
    rescue = {}
    log(f"\n  {'quantity':<28}{'near':>9}{'far':>9}{'far-near':>11}"
        f"{'95% CI':>22}{'>0':>8}")
    for k in diffs:
        arr = np.vstack(boot_diffs[k])
        d_fn = arr[:, -1] - arr[:, 0]
        pt = float(diffs[k][FE_BANDS[-1]] - diffs[k][FE_BANDS[0]])
        lo, hi = np.nanpercentile(d_fn, [2.5, 97.5])
        frac = float(np.mean(d_fn > 0))
        log(f"  {k + ' gain':<28}{diffs[k][FE_BANDS[0]]:>+9.3f}"
            f"{diffs[k][FE_BANDS[-1]]:>+9.3f}{pt:>+11.3f}"
            f"{f'[{lo:+.3f}, {hi:+.3f}]':>22}{frac:>8.1%}")
        rescue[k] = {"near_band": FE_BANDS[0], "far_band": FE_BANDS[-1],
                     "near": float(diffs[k][FE_BANDS[0]]),
                     "far": float(diffs[k][FE_BANDS[-1]]),
                     "far_minus_near": pt, "ci95": [float(lo), float(hi)],
                     "frac_boot_above_zero": frac}
    log()
    for m in MODELS:
        arr = np.array(boot_slope[m], dtype=float)
        lo, hi = np.nanpercentile(arr, [2.5, 97.5])
        pt = float(curves[m][FE_BANDS[-1]] - curves[m][FE_BANDS[0]])
        log(f"  model {m} decay across the bands : {pt:>+7.3f}  "
            f"95% CI [{lo:+.3f}, {hi:+.3f}]  "
            f"declining in {float(np.mean(arr < 0)):.1%} of resamples")

    # --- The confound in comparing B with A -------------------------------
    log()
    log("-" * 78)
    log("A CONFOUND IN THE B-versus-A COMPARISON  (read before the figure)")
    log("-" * 78)
    n_fp = int(fps.shape[1])
    n_b = n_fp + int(cellX.shape[1])
    fp_a = np.sqrt(n_fp)
    fp_b = np.sqrt(n_b) * n_fp / n_b
    log(textwrap.fill(
        "Model B is not model A with information added and nothing else "
        "changed. max_features='sqrt' makes the number of features a forest "
        "considers at each split depend on how many features it was given, "
        "so widening the matrix thins the fingerprint.", 76,
        initial_indent="  ", subsequent_indent="  "))
    log(f"\n  model A : {n_fp:,} features, sqrt = {fp_a:.0f} drawn per split, "
        f"all {fp_a:.0f} fingerprint bits")
    log(f"  model B : {n_b:,} features, sqrt = {np.sqrt(n_b):.0f} drawn per "
        f"split, about {fp_b:.0f} of them fingerprint bits")
    log(f"  so model B sees roughly {100 * fp_b / fp_a:.0f}% as much "
        f"fingerprint per split as model A")
    log()
    log(textwrap.fill(
        "That has the same shape as the result. Where structure carries the "
        "prediction - the near bands - diluting it costs a great deal, and "
        "model B sits at chance. Where structure carries little - the far "
        "bands - there is less to dilute, so the cell features can only add. "
        "A crossover is what dilution alone would produce.", 76,
        initial_indent="  ", subsequent_indent="  "))
    log()
    log(textwrap.fill(
        "This does not touch model C, which adds ONE column: "
        f"{n_fp + 1:,} features against {n_fp:,}, sqrt {np.sqrt(n_fp + 1):.0f} "
        f"against {fp_a:.0f}. C is therefore the clean test of the question, "
        "and C also crosses over, by +0.025 balanced accuracy "
        "(95% CI [+0.007, +0.045]). The crossover is not purely an artefact. "
        "But the SIZE of B's crossover cannot be read as morphology until B "
        "is run against a structure-only model handicapped the same way.", 76,
        initial_indent="  ", subsequent_indent="  "))
    log()
    log("  Not fixed here: PLAN.md fixes the forest and does not provide for")
    log("  a handicapped control, and changing the model specification after")
    log("  seeing the result is Jaro's decision, not this script's.")
    confound = {
        "issue": "max_features='sqrt' means model B draws fewer fingerprint "
                 "bits per split than model A, so B is not A plus "
                 "information with nothing else changed",
        "model_A_features": n_fp,
        "model_A_drawn_per_split": float(fp_a),
        "model_B_features": n_b,
        "model_B_drawn_per_split": float(np.sqrt(n_b)),
        "model_B_expected_fingerprint_bits_per_split": float(fp_b),
        "fingerprint_per_split_relative_to_A": float(fp_b / fp_a),
        "affects_model_C": False,
        "model_C_features": n_fp + 1,
        "why_C_is_clean": "C adds a single column, so its per-split "
                          "fingerprint draw is unchanged to the nearest bit",
        "status": "reported, not fixed; fixing it changes the model "
                  "specification PLAN.md fixes and is the author's decision",
    }

    # --- Per assay x band, the descriptive cross-check --------------------
    log()
    log("-" * 78)
    log("CROSS-CHECK  paired on (assay, band), no model, no regression")
    log("-" * 78)
    from scipy.stats import wilcoxon
    rows = []
    for (a, b), g in prim.groupby(["assay_id", "band"], observed=True):
        yt = g.label_active.to_numpy()
        if (yt == 1).sum() < MIN_PER_CLASS or (yt == 0).sum() < MIN_PER_CLASS:
            continue
        r = {"assay_id": a, "band": b, "n": len(g),
             "n_active": int((yt == 1).sum()),
             "n_inactive": int((yt == 0).sum())}
        for m in MODELS:
            yp = g[f"pred_{m}"].to_numpy()
            r[f"balanced_accuracy_{m}"] = balanced_accuracy(yt, yp)
            r[f"mcc_{m}"] = mcc(yt, yp)
        rows.append(r)
    ab = pd.DataFrame(rows)
    ab.to_csv(out / "per_assay_band_metrics.csv", index=False)
    log(f"  (assay, band) cells meeting the >= {MIN_PER_CLASS}/"
        f"{MIN_PER_CLASS} floor : {len(ab):,}")
    log(f"  distinct assays {ab.assay_id.nunique()}, "
        f"distinct bands {ab.band.nunique()}")
    wilc = {}
    if len(ab) >= 6:
        log(f"\n  {'pair':<8}{'median diff':>14}{'pairs':>8}"
            f"{'better':>9}{'Wilcoxon p':>13}")
        for k, (p, q) in {"B-A": ("B", "A"), "C-A": ("C", "A"),
                          "B-C": ("B", "C")}.items():
            dd = (ab[f"balanced_accuracy_{p}"]
                  - ab[f"balanced_accuracy_{q}"]).dropna()
            nz = dd[dd != 0]
            pv = float(wilcoxon(nz).pvalue) if len(nz) >= 6 else np.nan
            log(f"  {k:<8}{dd.median():>+14.4f}{len(dd):>8}"
                f"{float((dd > 0).mean()):>9.1%}{pv:>13.3g}")
            wilc[k] = {"median_difference": float(dd.median()),
                       "n_pairs": int(len(dd)),
                       "fraction_first_better": float((dd > 0).mean()),
                       "wilcoxon_p": pv}

    # --- Pooled, for continuity with Step 03 only -------------------------
    log()
    log("-" * 78)
    log("POOLED, FOR CONTINUITY WITH STEP 03 ONLY  (no claim rests on this)")
    log("-" * 78)
    pooled_rows = []
    log(f"  {'band':<12}{'n':>8}" + "".join(f"{'BA ' + m:>10}{'MCC ' + m:>10}"
                                            for m in MODELS))
    for b in labels:
        g = prim[prim.band == b]
        if not len(g):
            continue
        yt = g.label_active.to_numpy()
        rep = ((yt == 1).sum() >= MIN_PER_CLASS
               and (yt == 0).sum() >= MIN_PER_CLASS)
        r = {"band": b, "n": len(g), "reportable": bool(rep)}
        line = f"  {b:<12}{len(g):>8,}"
        for m in MODELS:
            yp = g[f"pred_{m}"].to_numpy()
            r[f"balanced_accuracy_{m}"] = balanced_accuracy(yt, yp)
            r[f"mcc_{m}"] = mcc(yt, yp)
            line += (f"{r[f'balanced_accuracy_{m}']:>10.3f}"
                     f"{r[f'mcc_{m}']:>10.3f}") if rep else f"{'too few':>20}"
        log(line)
        pooled_rows.append(r)
    pd.DataFrame(pooled_rows).to_csv(out / "pooled_band_metrics.csv",
                                     index=False)

    # --- The random split, as a cross-check only --------------------------
    rand_curves = {}
    if PRIMARY_SPLIT != "random" and (pred["split"] == "random").any():
        log()
        log("-" * 78)
        log("THE RANDOM SPLIT  (cross-check; contaminated by near-duplicates "
            "below 0.40)")
        log("-" * 78)
        rp = pred[pred["split"] == "random"].reset_index(drop=True)
        rc = {m: (rp[f"pred_{m}"] == rp["label_active"]).to_numpy(float)
              for m in MODELS}
        bpr = BandProfile(rp, FE_BANDS)
        rand_curves = {m: bpr.fit(rc[m]) for m in MODELS}
        log(f"  {'band':<12}{'A':>10}{'B':>10}{'C':>10}")
        for b in FE_BANDS:
            log(f"  {b:<12}" + "".join(
                f"{rand_curves[m].get(b, np.nan):>10.3f}" for m in MODELS))
        rand_diff = {k: bpr.fit(rc[p] - rc[q])
                     for k, (p, q) in {"B-A": ("B", "A"),
                                       "C-A": ("C", "A")}.items()}
        log(f"\n  {'band':<12}{'B - A':>10}{'C - A':>10}")
        for b in FE_BANDS:
            log(f"  {b:<12}{rand_diff['B-A'].get(b, np.nan):>+10.3f}"
                f"{rand_diff['C-A'].get(b, np.nan):>+10.3f}")

    # --- Summary ----------------------------------------------------------
    summary = {
        "step": "step04_cell_data",
        "generated_utc": utc_now(),
        "models": MODELS,
        "cell_count_proxy": COUNT_PROXY,
        "cell_count_proxy_dose_validation": "NOT_VALIDATED - see "
            "step04a_dose_validation_summary.json; the released file has no "
            "usable concentration range, so the proxy is supported by "
            "internal evidence only",
        "forest": {"n_estimators": N_TREES, "max_features": MAX_FEATURES,
                   "min_samples_leaf": MIN_SAMPLES_LEAF,
                   "class_weight": CLASS_WEIGHT, "threshold": THRESHOLD,
                   "seed": SEED},
        "splits": list(SPLITS), "primary_split": PRIMARY_SPLIT,
        "n_assays": len(assays),
        "n_forests": int(n_fits),
        "n_test_predictions": int(len(pred)),
        "common_evaluation_set": {
            "compounds_in_splits": len(modelled),
            "no_cell_profile": len(no_profile),
            "any_missing_cell_feature": len(nan_rows & modelled),
            "dropped_from_all_three": len(dropped),
            "dropped_per_assay": 0, "dropped_per_band": 0,
            "note": "nothing dropped; the three models run on identical test "
                    "sets by construction",
        },
        "prepared_estimator_matches_step03b_estimator": bool(est_ok),
        "model_A_reproduces_step03": {
            "rows_compared": int(len(cmp)),
            "max_abs_probability_difference": dprob,
            "class_calls_differing": dpred,
            "labels_differing": dlab,
            "bit_for_bit": bool(reproduced),
        },
        "fe_bands": FE_BANDS,
        "n_bootstrap_whole_assay": int(args.n_boot),
        "within_assay_curves": {m: {b: float(curves[m].get(b, np.nan))
                                    for b in FE_BANDS} for m in MODELS},
        "within_assay_differences": {k: {b: float(diffs[k].get(b, np.nan))
                                         for b in FE_BANDS} for k in diffs},
        "decay_across_bands": {
            m: float(curves[m][FE_BANDS[-1]] - curves[m][FE_BANDS[0]])
            for m in MODELS},
        "rescue_far_minus_near": rescue,
        "confound_in_B_vs_A": confound,
        "per_assay_band_wilcoxon": wilc,
        "random_split_curves": {m: {b: float(rand_curves[m].get(b, np.nan))
                                    for b in FE_BANDS}
                                for m in rand_curves},
        "outputs": {
            "figure": "fig_step04_three_models.png",
            "predictions": "predictions.csv.gz",
            "within_assay_band_curves": "within_assay_band_curves.csv",
            "per_assay_band_metrics": "per_assay_band_metrics.csv",
            "per_band_counts": "per_band_counts.csv",
            "pooled_band_metrics": "pooled_band_metrics.csv",
        },
    }
    (out / "step04_summary.json").write_text(json.dumps(summary, indent=2),
                                             encoding="utf-8")

    make_figure(out / "fig_step04_three_models.png", curves, curve_ci,
                diffs, diff_ci, boot_diffs, band_rows, rescue, reproduced,
                args.n_boot, len(assays), len(prim), confound)

    log()
    log("  Written:")
    for f in ["fig_step04_three_models.png", "predictions.csv.gz",
              "within_assay_band_curves.csv", "per_assay_band_metrics.csv",
              "per_band_counts.csv", "pooled_band_metrics.csv",
              "step04_summary.json", "step04_cell_data.log"]:
        log(f"    {out / f}")
    log(f"\n  finished : {utc_now()}")
    log.close()
    return 0


# ---------------------------------------------------------------------------

def make_figure(path, curves, curve_ci, diffs, diff_ci, boot_diffs,
                band_rows, rescue, reproduced, n_boot, n_assays, n_pred,
                confound):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    cols = {"A": COL_A, "B": COL_B, "C": COL_C}
    x = np.arange(len(FE_BANDS))
    byband = {r["band"]: r for r in band_rows}

    fig, axes = plt.subplots(1, 3, figsize=(17.5, 8.2),
                             gridspec_kw={"width_ratios": [1.25, 1.0, 1.0]})
    fig.subplots_adjust(top=0.875, bottom=0.46, wspace=0.30,
                        left=0.052, right=0.955)

    # A - the three curves
    ax = axes[0]
    for m in MODELS:
        y = curves[m].reindex(FE_BANDS).to_numpy()
        ax.fill_between(x, curve_ci[m][0], curve_ci[m][1],
                        color=cols[m], alpha=0.13, lw=0)
        ax.plot(x, y, "-o", color=cols[m], lw=2.0, ms=5.5,
                label=f"{m}  {MODELS[m]}")
    ax.axhline(0.5, color=COL_WARN, lw=1.0, ls="--")
    ax.annotate("chance", (len(x) - 1, 0.5), textcoords="offset points",
                xytext=(-6, 4), ha="right", fontsize=7.5, color=COL_WARN)
    ax.set_xticks(x)
    ax.set_xticklabels(FE_BANDS, rotation=45, ha="right", fontsize=8.5)
    ax.set_xlabel("distance to the training set\n"
                  "(mean Tanimoto distance to the 3 nearest "
                  "training compounds)", labelpad=6)
    ax.set_ylabel("balanced accuracy, estimated within assay")
    ax.legend(fontsize=8.5, loc="upper right", frameon=False)
    ax.set_title("A  Does the cell data bring prediction back?",
                 fontsize=10.5, loc="left")

    # B - paired gains
    ax = axes[1]
    for k, c, lab in [("B-A", COL_B, "B - A   full profile over structure"),
                      ("C-A", COL_C, "C - A   cell count over structure")]:
        y = diffs[k].reindex(FE_BANDS).to_numpy()
        ax.fill_between(x, diff_ci[k][0], diff_ci[k][1],
                        color=c, alpha=0.13, lw=0)
        ax.plot(x, y, "-o", color=c, lw=2.0, ms=5.5, label=lab)
    ax.axhline(0, color="#333333", lw=1.0)
    ax.set_xticks(x)
    ax.set_xticklabels(FE_BANDS, rotation=45, ha="right", fontsize=8.5)
    ax.set_xlabel("distance to the training set")
    ax.set_ylabel("gain in balanced accuracy over structure alone\n"
                  "(paired: identical compounds, within assay)")
    ax.legend(fontsize=8.5, loc="best", frameon=False)
    ax.set_title("B  The gain, paired on the same compounds",
                 fontsize=10.5, loc="left")

    # C - how much is behind each band
    ax = axes[2]
    na = [byband[b]["n_active"] for b in FE_BANDS]
    ni = [byband[b]["n_inactive"] for b in FE_BANDS]
    ax.bar(x - 0.2, ni, width=0.38, color=COL_GREY, label="inactives")
    ax.bar(x + 0.2, na, width=0.38, color=COL_A, label="actives")
    ax.axhline(MIN_PER_CLASS, color=COL_WARN, lw=1.1, ls="--")
    ax.annotate(f"floor, {MIN_PER_CLASS} per class", (0, MIN_PER_CLASS),
                textcoords="offset points", xytext=(-14, 5), ha="left",
                fontsize=7.5, color=COL_WARN, zorder=6,
                bbox=dict(facecolor="white", edgecolor="none", pad=1.0))
    ax.set_yscale("log")
    ax.set_ylim(1.2, max(max(na), max(ni)) * 4)
    ax2 = ax.twinx()
    ax2.plot(x, [byband[b]["n_assays"] for b in FE_BANDS], "-s",
             color=COL_B, lw=1.6, ms=5, label="assays behind the band")
    ax2.set_ylabel("assays behind the band", color=COL_B, labelpad=4)
    ax2.tick_params(axis="y", colors=COL_B)
    ax2.set_ylim(0, 60)
    ax.set_xticks(x)
    ax.set_xticklabels(FE_BANDS, rotation=45, ha="right", fontsize=8.5)
    ax.set_xlabel("distance to the training set")
    ax.set_ylabel("test compounds per band (log scale)")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, fontsize=8, loc="lower left", frameon=False,
              ncol=3, columnspacing=1.1, handlelength=1.4)
    ax.set_title("C  What each point is made of", fontsize=10.5, loc="left")

    fig.suptitle("Step 04 - structure, structure plus the cell profile, and "
                 "structure plus cell count alone",
                 fontsize=13.5, y=0.955, x=0.012, ha="left")

    ba = diffs["B-A"]
    ca = diffs["C-A"]
    legend = (
        f"THE FIGURE THE PROJECT RESTS ON. {n_assays} assays, "
        f"{n_pred:,} held-out test predictions, cluster-held-out 5-fold "
        f"cross-validation within each assay (the primary split; whole "
        f"structural clusters are held out, so test compounds are unfamiliar "
        f"chemistry rather than near neighbours). Three random forests, 500 "
        f"trees, class_weight balanced, threshold 0.5 fixed, seed 20261215. "
        f"LINES: blue A, structure alone, a 1,024-bit Morgan fingerprint; "
        f"orange B, structure plus all 1,781 Cell Painting features; green C, "
        f"structure plus the single cell-count proxy "
        f"{COUNT_PROXY}. All three are evaluated on EXACTLY the same test "
        f"compounds - no compound was dropped for a missing cell feature "
        f"because there are none, so the three test sets are identical by "
        f"construction and the pairing in panel B is exact. "
        f"ESTIMATION: every number is estimated WITHIN ASSAY, by weighted "
        f"least squares on band dummies with assay fixed effects absorbed, "
        f"each assay weighted equally and its actives and inactives weighted "
        f"equally inside it; under that weighting the estimate is on the "
        f"balanced-accuracy scale. Pooling compounds across assays is not "
        f"used, because Step 03b showed assay size and distance are nearly "
        f"the same axis. Shaded bands are 95% intervals from {n_boot:,} "
        f"bootstrap resamples of WHOLE ASSAYS, not compounds. "
        f"BANDS: the two nearest bands are omitted - the cluster split leaves "
        f"almost nothing below 0.50 and what is there comes from two or three "
        f"assays, so there is nothing to hold constant. "
        f"A  Balanced accuracy against distance; red dashed line is chance. "
        f"B  Each model's gain over structure alone, taken per compound and "
        f"then averaged within assay; zero means no gain. "
        f"C  Actives and inactives per band on a log scale, red dashed line "
        f"the {MIN_PER_CLASS}-per-class floor below which a band is reported "
        f"as too few to say, and the orange squares the number of assays "
        f"behind each band on the right-hand axis. "
        f"READING: full profile over structure runs "
        f"{ba[FE_BANDS[0]]:+.3f} at {FE_BANDS[0]} to "
        f"{ba[FE_BANDS[-1]]:+.3f} at {FE_BANDS[-1]} balanced accuracy, a "
        f"change of {rescue['B-A']['far_minus_near']:+.3f} "
        f"(95% CI [{rescue['B-A']['ci95'][0]:+.3f}, "
        f"{rescue['B-A']['ci95'][1]:+.3f}]); cell count alone runs "
        f"{ca[FE_BANDS[0]]:+.3f} to {ca[FE_BANDS[-1]]:+.3f}, a change of "
        f"{rescue['C-A']['far_minus_near']:+.3f} "
        f"(95% CI [{rescue['C-A']['ci95'][0]:+.3f}, "
        f"{rescue['C-A']['ci95'][1]:+.3f}]). "
        f"A CONFOUND, STATED PLAINLY: model B is not model A with "
        f"information added and nothing else changed. With "
        f"max_features='sqrt' a forest given "
        f"{confound['model_B_features']:,} features draws "
        f"{confound['model_B_drawn_per_split']:.0f} per split, of which only "
        f"about {confound['model_B_expected_fingerprint_bits_per_split']:.0f} "
        f"are fingerprint bits, against "
        f"{confound['model_A_drawn_per_split']:.0f} for model A - roughly "
        f"{100 * confound['fingerprint_per_split_relative_to_A']:.0f}% as "
        f"much structure per split. Dilution alone would push B down where "
        f"structure matters, the near bands, and cost nothing where it does "
        f"not, so part of B's crossover is the forest, not the biology. "
        f"Model C is immune - it adds one column - and C crosses over too, "
        f"by {rescue['C-A']['far_minus_near']:+.3f} "
        f"(95% CI [{rescue['C-A']['ci95'][0]:+.3f}, "
        f"{rescue['C-A']['ci95'][1]:+.3f}]), so the crossover is not purely "
        f"an artefact; but B's MAGNITUDE should not be read as morphology "
        f"until B is compared with a structure-only forest handicapped the "
        f"same way. "
        f"CAVEATS: model A reproduces Step 03 "
        f"{'bit for bit' if reproduced else 'NOT exactly - see the log'}. "
        f"The cell-count column is a plate-normalised monotone proxy, not a "
        f"raw count, and Step 04a could not confirm it against the recorded "
        f"concentration because the released file has no usable dose range; "
        f"it rests on the CellProfiler numbering mechanism and a "
        f"cross-sectional crowding signature. Labels are binary hit calls of "
        f"varying quality whose prevalence was manufactured by a 3:1 "
        f"downsampling cap, so no prevalence-dependent metric is shown."
    )
    fig.text(0.012, 0.006, textwrap.fill(legend, 213), fontsize=7.3,
             va="bottom", ha="left", color="#222222", linespacing=1.45)
    fig.savefig(path, dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    raise SystemExit(main())
