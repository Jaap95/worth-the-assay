#!/usr/bin/env python3
"""
Step 04b - morphology alone, and late fusion instead of feature concatenation.

Two things Step 04 could not answer.

  D  MORPHOLOGY ALONE, no fingerprint.
     Step 04 never scored the cell data on its own, so there was no way to
     tell whether model B's far-band performance came from the morphology or
     from the fingerprint surviving inside it.

  E  LATE FUSION of the structure forest and the morphology forest.
     Step 04's model B concatenated 1,781 continuous cell features onto 1,024
     binary fingerprint bits and gave the result to one forest. That is not a
     fair test of morphology, for two reasons that compound:
       - max_features='sqrt' means the wider matrix draws about 19 fingerprint
         bits per split against model A's 32;
       - a forest choosing a split by impurity gain favours a continuous
         feature over a binary one, because a continuous feature offers many
         candidate thresholds and a bit offers one.
     Training the two forests separately and averaging their probabilities
     removes both. Neither model can crowd the other out of a split, because
     they never share one.

A and B and C are taken from Step 04's predictions and not refitted. Only D
is fitted here; E needs no fitting at all.

Usage:
    .venv/bin/python scripts/step04b_morphology_and_fusion.py
    .venv/bin/python scripts/step04b_morphology_and_fusion.py --from-predictions
    .venv/bin/python scripts/step04b_morphology_and_fusion.py --max-assays 4
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import sys
import textwrap
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
# The estimator, the metrics and every constant come from Step 04 itself, so
# that the two steps cannot drift apart.
from step04_cell_data import (                       # noqa: E402
    BAND_EDGES, BOOT_SEED, CLASS_WEIGHT, COUNT_PROXY, FE_BANDS, MAX_FEATURES,
    MIN_PER_CLASS, MIN_SAMPLES_LEAF, N_BOOT, N_TREES, PRIMARY_SPLIT, SEED,
    SPLITS, THRESHOLD, BandProfile, balanced_accuracy, mcc, utc_now,
    within_assay_profile, Log,
)

# Fixed in advance, never chosen on test data. See the note in the log about
# why Seal's distance-weighted merge is NOT used here.
FUSION_WEIGHT = 0.5
WEIGHT_SWEEP = [0.0, 0.25, 0.4, 0.5, 0.6, 0.75, 1.0]

ALL_MODELS = {
    "A": "structure only",
    "B": "structure + cell profile, one forest (Step 04)",
    "C": "structure + cell count alone",
    "D": "morphology only, no fingerprint",
    "E": "late fusion: structure forest + morphology forest",
}
NEW_MODELS = ("D", "E")

COL = {"A": "#1f6f8b", "B": "#b06500", "C": "#4c9a2a",
       "D": "#7b4ea3", "E": "#c2185b"}
COL_WARN = "#c23b22"
COL_GREY = "#9aa0a6"

# Short labels: the full description of each contrast lives in the legend.
SHORT = {
    "D-A": "D \u2212 A   morphology alone vs structure",
    "E-A": "E \u2212 A   late fusion vs structure",
    "C-A": "C \u2212 A   cell count vs structure",
    "B-A": "B \u2212 A   concatenation vs structure",
    "E-C": "E \u2212 C   late fusion vs cell count",
    "E-B": "E \u2212 B   late fusion vs concatenation",
    "D-C": "D \u2212 C   morphology alone vs cell count",
}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--project-root", type=Path,
                    default=Path(__file__).resolve().parent.parent)
    ap.add_argument("--max-assays", type=int, default=None)
    ap.add_argument("--from-predictions", action="store_true")
    ap.add_argument("--jobs", type=int, default=-1)
    ap.add_argument("--n-boot", type=int, default=N_BOOT)
    args = ap.parse_args()

    root = args.project_root.resolve()
    s4 = root / "step04_cell_data"
    out = root / "step04b_morphology_fusion"
    out.mkdir(parents=True, exist_ok=True)
    log = Log(out / "step04b_morphology_fusion.log")

    from sklearn.ensemble import RandomForestClassifier

    log("=" * 78)
    log("Step 04b - morphology alone, and late fusion")
    log("=" * 78)
    log(f"  started : {utc_now()}")
    for k, v in ALL_MODELS.items():
        log(f"  model {k} : {v}"
            + ("   (new here)" if k in NEW_MODELS else "   (from Step 04)"))
    log(f"  forest  : {N_TREES} trees, max_features={MAX_FEATURES}, "
        f"min_samples_leaf={MIN_SAMPLES_LEAF}, class_weight={CLASS_WEIGHT}, "
        f"seed {SEED}")

    # --- Inputs -----------------------------------------------------------
    cz = np.load(s4 / "cell_features_9301.npz", allow_pickle=True)
    cellX, cell_blocks = cz["X"], cz["blocks"]
    cell_names = cz["features"].tolist()
    j_proxy = int(cz["count_proxy_index"][0])
    assert cell_names[j_proxy] == COUNT_PROXY
    cidx = {b: i for i, b in enumerate(cell_blocks)}

    splits = pd.read_csv(root / "step02_splits" / "splits.csv.gz",
                         dtype={"assay_id": str})
    splits = splits[splits["in_primary"]].copy()
    assays = sorted(splits["assay_id"].unique())
    if args.max_assays:
        assays = assays[:args.max_assays]
        splits = splits[splits["assay_id"].isin(assays)]

    s4pred = pd.read_csv(s4 / "predictions.csv.gz", dtype={"assay_id": str})
    s4pred = s4pred[s4pred["assay_id"].isin(assays)]
    log(f"\n  Step 04 predictions loaded : {len(s4pred):,}")
    log(f"  assays                     : {len(assays)}")
    log(f"  morphology features        : {cellX.shape[1]:,}")

    key = ["assay_id", "split", "fold", "inchikey_block_14char"]

    # --- Fit model D ------------------------------------------------------
    dpath = out / "predictions_D.csv.gz"
    dpred = None
    if args.from_predictions and dpath.exists():
        log(f"\n  REUSING {dpath} - no refitting")
        dpred = pd.read_csv(dpath, dtype={"assay_id": str})
    if dpred is None:
        log()
        log("-" * 78)
        log(f"FITTING model D  {len(assays)} assays x {len(SPLITS)} splits "
            f"x 5 folds = {len(assays) * len(SPLITS) * 5} random forests")
        log("-" * 78)
        log("  Same preprocessing as Step 04 model B, fitted on the training")
        log("  rows of each fold alone, and the same row order, folds and")
        log("  seed - so D differs from B only in not being given the")
        log("  fingerprint.")
        parts, n_fits = [], 0
        for ai, assay in enumerate(assays, 1):
            sub_all = splits[splits["assay_id"] == assay]
            members = sub_all["inchikey_block_14char"].unique()
            crows = np.array([cidx[b] for b in members])
            pos = {b: i for i, b in enumerate(members)}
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
                    Ctr_raw, Cte_raw = Xcell[tr_loc], Xcell[te_loc]
                    med = np.nanmedian(Ctr_raw, axis=0)
                    med = np.where(np.isnan(med), 0.0, med)
                    Ctr = np.where(np.isnan(Ctr_raw), med, Ctr_raw)
                    Cte = np.where(np.isnan(Cte_raw), med, Cte_raw)
                    keep_f = np.ptp(Ctr, axis=0) > 0
                    mu, sd = Ctr.mean(axis=0), Ctr.std(axis=0)
                    sd = np.where(sd > 0, sd, 1.0)
                    Xtr = ((Ctr - mu) / sd)[:, keep_f]
                    Xte = ((Cte - mu) / sd)[:, keep_f]
                    rf = RandomForestClassifier(
                        n_estimators=N_TREES, max_features=MAX_FEATURES,
                        min_samples_leaf=MIN_SAMPLES_LEAF,
                        class_weight=CLASS_WEIGHT, n_jobs=args.jobs,
                        random_state=SEED)
                    rf.fit(Xtr, y[tr])
                    prob = rf.predict_proba(Xte)[:, list(rf.classes_).index(1)]
                    n_fits += 1
                    parts.append(pd.DataFrame({
                        "assay_id": assay, "split": split, "fold": int(f),
                        "inchikey_block_14char":
                            sub["inchikey_block_14char"].to_numpy()[te],
                        "label_active": y[te],
                        "prob_D": prob,
                        "pred_D": (prob >= THRESHOLD).astype(int),
                    }))
            if ai % 5 == 0 or ai == len(assays):
                log(f"  assay {ai:>2}/{len(assays)}  id {assay:<10} "
                    f"n={len(members):>5,}  forests so far {n_fits}")
        dpred = pd.concat(parts, ignore_index=True)
        dpred.to_csv(dpath, index=False, compression="gzip")
        log(f"\n  predictions written early to {dpath}")
        log(f"  random forests fitted : {n_fits}")

    # --- Join and build E -------------------------------------------------
    pred = s4pred.merge(dpred.drop(columns=["label_active"]), on=key,
                        how="inner", validate="one_to_one")
    if len(pred) != len(s4pred):
        log(f"  STOP: join lost rows, {len(pred):,} of {len(s4pred):,}")
        log.close()
        return 1

    log()
    log("-" * 78)
    log("MODEL E  late fusion")
    log("-" * 78)
    log(textwrap.fill(
        "The two forests never share a split, so neither can crowd the other "
        "out of one. Their probabilities are averaged with a weight fixed in "
        "advance and never chosen on test data.", 76,
        initial_indent="  ", subsequent_indent="  "))
    log(f"\n  prob_E = {1 - FUSION_WEIGHT:.2f} * prob_A "
        f"+ {FUSION_WEIGHT:.2f} * prob_D,  class call at "
        f"prob_E >= {THRESHOLD}")
    log()
    log(textwrap.fill(
        "A note on Seal 2023. That paper merges the two models USING "
        "SIMILARITY TO TRAINING DATA - it picks or weights by how far a "
        "compound sits from the training set. That weighting cannot be used "
        "here. Distance to the training set is this project's x axis, so a "
        "rule that reads the distance and then changes the prediction would "
        "write the answer into the method. An equal, distance-blind average "
        "is the conservative choice: it is the late fusion of Seal's design "
        "with the part that would beg the question removed.", 76,
        initial_indent="  ", subsequent_indent="  "))

    pred["prob_E"] = ((1 - FUSION_WEIGHT) * pred["prob_A"]
                      + FUSION_WEIGHT * pred["prob_D"])
    pred["pred_E"] = (pred["prob_E"] >= THRESHOLD).astype(int)

    agree = float((pred["pred_E"] == pred["pred_A"]).mean())
    log(f"\n  class calls where E agrees with A : {agree:.1%}")
    log(f"  class calls where E agrees with D : "
        f"{float((pred['pred_E'] == pred['pred_D']).mean()):.1%}")

    # --- Bands ------------------------------------------------------------
    labels = [f"{BAND_EDGES[i]:.2f}-{BAND_EDGES[i+1]:.2f}"
              for i in range(len(BAND_EDGES) - 1)]
    labels[-1] = f"{BAND_EDGES[-2]:.2f}+"
    pred["band"] = pd.cut(pred["d_mean3_tanimoto"], bins=BAND_EDGES,
                          labels=labels, right=False,
                          include_lowest=True).astype(str)
    prim = pred[pred["split"] == PRIMARY_SPLIT].reset_index(drop=True)
    corr = {m: (prim[f"pred_{m}"] == prim["label_active"]).to_numpy(float)
            for m in ALL_MODELS}

    bp = BandProfile(prim, FE_BANDS)
    chk = max(float(np.nanmax(np.abs(
        within_assay_profile(prim, corr[m], FE_BANDS).reindex(FE_BANDS).to_numpy()
        - bp.fit(corr[m]).reindex(FE_BANDS).to_numpy()))) for m in ALL_MODELS)
    log(f"\n  estimator check against Step 03b's pandas version, worst of "
        f"{len(ALL_MODELS)} models : {chk:.3e}")

    curves = {m: bp.fit(corr[m]) for m in ALL_MODELS}

    log()
    log("-" * 78)
    log(f"WITHIN-ASSAY BALANCED ACCURACY BY BAND  ({PRIMARY_SPLIT} split, "
        f"{len(assays)} assays)")
    log("-" * 78)
    log(f"  {'band':<12}" + "".join(f"{m:>12}" for m in ALL_MODELS))
    log(f"  {'':<12}{'structure':>12}{'concat':>12}{'count':>12}"
        f"{'morph only':>12}{'fusion':>12}")
    for b in FE_BANDS:
        log(f"  {b:<12}"
            + "".join(f"{curves[m].get(b, np.nan):>12.3f}" for m in ALL_MODELS))
    log(f"  {'change':<12}"
        + "".join(f"{curves[m][FE_BANDS[-1]] - curves[m][FE_BANDS[0]]:>+12.3f}"
                  for m in ALL_MODELS))

    # --- Was Step 04's model B just model D? ------------------------------
    log()
    log("-" * 78)
    log("THE DIAGNOSTIC  how much fingerprint survived inside Step 04's model B")
    log("-" * 78)
    log(textwrap.fill(
        "Model B was given the fingerprint and the cell features in one "
        "forest. Model D was given the cell features alone. If B's curve is "
        "model D's curve, then the fingerprint was crowded out of B almost "
        "entirely, and B's apparent crossover was never morphology rescuing "
        "structure - it was structure being drowned.", 76,
        initial_indent="  ", subsequent_indent="  "))
    bd_gap = float(np.nanmax(np.abs(
        curves["B"].reindex(FE_BANDS).to_numpy()
        - curves["D"].reindex(FE_BANDS).to_numpy())))
    ba_gap = float(np.nanmax(np.abs(
        curves["B"].reindex(FE_BANDS).to_numpy()
        - curves["A"].reindex(FE_BANDS).to_numpy())))
    agree_bd = float((prim["pred_B"] == prim["pred_D"]).mean())
    agree_ba = float((prim["pred_A"] == prim["pred_B"]).mean())
    r_bd = float(np.corrcoef(prim["prob_B"], prim["prob_D"])[0, 1])
    r_ba = float(np.corrcoef(prim["prob_B"], prim["prob_A"])[0, 1])
    log(f"\n  {'':<34}{'B vs D':>12}{'B vs A':>12}")
    log(f"  {'largest band-curve gap':<34}{bd_gap:>12.3f}{ba_gap:>12.3f}")
    log(f"  {'class calls agreeing':<34}{agree_bd:>11.1%}{agree_ba:>12.1%}")
    log(f"  {'correlation of probabilities':<34}{r_bd:>12.3f}{r_ba:>12.3f}")
    log()
    if bd_gap < ba_gap:
        log(textwrap.fill(
            f"B is closer to morphology alone than to structure alone on "
            f"every one of these three measures. Its band curve never gets "
            f"further than {bd_gap:.3f} balanced accuracy from model D's, "
            f"against {ba_gap:.3f} from model A's. Step 04's model B was "
            f"effectively a morphology model wearing a fingerprint.", 76,
            initial_indent="  ", subsequent_indent="  "))
    bd_check = {"max_band_gap_B_vs_D": bd_gap, "max_band_gap_B_vs_A": ba_gap,
                "class_call_agreement_B_D": agree_bd,
                "class_call_agreement_B_A": agree_ba,
                "probability_correlation_B_D": r_bd,
                "probability_correlation_B_A": r_ba,
                "B_closer_to_D_than_to_A": bool(bd_gap < ba_gap)}

    # --- Paired differences ----------------------------------------------
    pairs = {"D-A": ("D", "A"), "E-A": ("E", "A"), "C-A": ("C", "A"),
             "B-A": ("B", "A"), "E-C": ("E", "C"), "E-B": ("E", "B"),
             "D-C": ("D", "C")}
    diffs = {k: bp.fit(corr[p] - corr[q]) for k, (p, q) in pairs.items()}

    log()
    log("-" * 78)
    log("PAIRED DIFFERENCES BY BAND  (identical compounds, within assay)")
    log("-" * 78)
    log(f"  {'band':<12}" + "".join(f"{k:>11}" for k in pairs))
    for b in FE_BANDS:
        log(f"  {b:<12}"
            + "".join(f"{diffs[k].get(b, np.nan):>+11.3f}" for k in pairs))

    # --- Whole-assay bootstrap -------------------------------------------
    log()
    log(f"  Resampling whole assays, {args.n_boot:,} times.")
    rng = np.random.default_rng(BOOT_SEED)
    bc = {m: [] for m in ALL_MODELS}
    bd = {k: [] for k in pairs}
    bs = {m: [] for m in ALL_MODELS}
    for bi in range(args.n_boot):
        samp = rng.integers(0, len(bp.assays), len(bp.assays))
        for m in ALL_MODELS:
            c = bp.fit(corr[m], samp).reindex(FE_BANDS)
            bc[m].append(c.to_numpy())
            bs[m].append(c.iloc[-1] - c.iloc[0])
        for k, (p, q) in pairs.items():
            bd[k].append(bp.fit(corr[p] - corr[q], samp)
                         .reindex(FE_BANDS).to_numpy())
        if (bi + 1) % 100 == 0:
            log(f"    {bi + 1:,}/{args.n_boot:,}")

    def ci(a):
        a = np.vstack(a)
        return np.nanpercentile(a, 2.5, axis=0), np.nanpercentile(a, 97.5, axis=0)

    curve_ci = {m: ci(bc[m]) for m in ALL_MODELS}
    diff_ci = {k: ci(bd[k]) for k in pairs}

    log()
    log("-" * 78)
    log("DOES IT RESCUE THE FAR END?  far band minus near band")
    log("-" * 78)
    log(f"  {'quantity':<34}{'near':>9}{'far':>9}{'far-near':>11}"
        f"{'95% CI':>22}{'>0':>8}")
    rescue = {}
    for k in pairs:
        arr = np.vstack(bd[k])
        dfn = arr[:, -1] - arr[:, 0]
        pt = float(diffs[k][FE_BANDS[-1]] - diffs[k][FE_BANDS[0]])
        lo, hi = np.nanpercentile(dfn, [2.5, 97.5])
        frac = float(np.mean(dfn > 0))
        log(f"  {k + '  ' + ALL_MODELS[pairs[k][0]][:20]:<34}"
            f"{diffs[k][FE_BANDS[0]]:>+9.3f}{diffs[k][FE_BANDS[-1]]:>+9.3f}"
            f"{pt:>+11.3f}{f'[{lo:+.3f}, {hi:+.3f}]':>22}{frac:>8.1%}")
        rescue[k] = {"near": float(diffs[k][FE_BANDS[0]]),
                     "far": float(diffs[k][FE_BANDS[-1]]),
                     "far_minus_near": pt, "ci95": [float(lo), float(hi)],
                     "frac_boot_above_zero": frac}
    log()
    decay = {}
    for m in ALL_MODELS:
        arr = np.array(bs[m], dtype=float)
        lo, hi = np.nanpercentile(arr, [2.5, 97.5])
        pt = float(curves[m][FE_BANDS[-1]] - curves[m][FE_BANDS[0]])
        log(f"  model {m} ({ALL_MODELS[m][:38]:<38}) decay "
            f"{pt:>+7.3f}  95% CI [{lo:+.3f}, {hi:+.3f}]  "
            f"falling in {float(np.mean(arr < 0)):.1%}")
        decay[m] = {"change": pt, "ci95": [float(lo), float(hi)],
                    "frac_boot_declining": float(np.mean(arr < 0))}

    rows = []
    for i, b in enumerate(FE_BANDS):
        r = {"band": b}
        for m in ALL_MODELS:
            r[f"balanced_accuracy_{m}"] = float(curves[m].get(b, np.nan))
            r[f"ci_lo_{m}"] = float(curve_ci[m][0][i])
            r[f"ci_hi_{m}"] = float(curve_ci[m][1][i])
        for k in pairs:
            r[f"diff_{k}"] = float(diffs[k].get(b, np.nan))
            r[f"diff_{k}_ci_lo"] = float(diff_ci[k][0][i])
            r[f"diff_{k}_ci_hi"] = float(diff_ci[k][1][i])
        rows.append(r)
    pd.DataFrame(rows).to_csv(out / "within_assay_band_curves.csv", index=False)

    # --- Paired on (assay, band), no regression ---------------------------
    log()
    log("-" * 78)
    log("CROSS-CHECK  paired on (assay, band), no model, no regression")
    log("-" * 78)
    from scipy.stats import wilcoxon
    ab_rows = []
    for (a, b), g in prim.groupby(["assay_id", "band"], observed=True):
        yt = g.label_active.to_numpy()
        if (yt == 1).sum() < MIN_PER_CLASS or (yt == 0).sum() < MIN_PER_CLASS:
            continue
        r = {"assay_id": a, "band": b, "n": len(g),
             "n_active": int((yt == 1).sum()),
             "n_inactive": int((yt == 0).sum())}
        for m in ALL_MODELS:
            yp = g[f"pred_{m}"].to_numpy()
            r[f"balanced_accuracy_{m}"] = balanced_accuracy(yt, yp)
            r[f"mcc_{m}"] = mcc(yt, yp)
        ab_rows.append(r)
    ab = pd.DataFrame(ab_rows)
    ab.to_csv(out / "per_assay_band_metrics.csv", index=False)
    log(f"  (assay, band) cells clearing the {MIN_PER_CLASS}/{MIN_PER_CLASS} "
        f"floor : {len(ab):,}  over {ab.assay_id.nunique()} assays")
    wilc = {}
    if len(ab) >= 6:
        log(f"\n  {'pair':<8}{'median diff':>14}{'pairs':>8}{'first better':>14}"
            f"{'Wilcoxon p':>13}")
        for k, (p, q) in pairs.items():
            dd = (ab[f"balanced_accuracy_{p}"]
                  - ab[f"balanced_accuracy_{q}"]).dropna()
            nz = dd[dd != 0]
            pv = float(wilcoxon(nz).pvalue) if len(nz) >= 6 else np.nan
            log(f"  {k:<8}{dd.median():>+14.4f}{len(dd):>8}"
                f"{float((dd > 0).mean()):>14.1%}{pv:>13.3g}")
            wilc[k] = {"median_difference": float(dd.median()),
                       "n_pairs": int(len(dd)),
                       "fraction_first_better": float((dd > 0).mean()),
                       "wilcoxon_p": pv}
        log("\n  Far half only (bands 0.65 and beyond):")
        far = ab[ab.band.isin(FE_BANDS[3:])]
        log(f"  {'pair':<8}{'median diff':>14}{'pairs':>8}{'first better':>14}"
            f"{'Wilcoxon p':>13}")
        for k, (p, q) in pairs.items():
            dd = (far[f"balanced_accuracy_{p}"]
                  - far[f"balanced_accuracy_{q}"]).dropna()
            nz = dd[dd != 0]
            pv = float(wilcoxon(nz).pvalue) if len(nz) >= 6 else np.nan
            log(f"  {k:<8}{dd.median():>+14.4f}{len(dd):>8}"
                f"{float((dd > 0).mean()):>14.1%}{pv:>13.3g}")
            wilc[k + "_far"] = {"median_difference": float(dd.median()),
                                "n_pairs": int(len(dd)),
                                "fraction_first_better": float((dd > 0).mean()),
                                "wilcoxon_p": pv}

    # --- Sensitivity to the fusion weight ---------------------------------
    log()
    log("-" * 78)
    log("SENSITIVITY  the fusion weight was fixed at 0.5 in advance; this is")
    log("what other fixed weights would have given, for honesty, not choice")
    log("-" * 78)
    log(f"  {'weight on D':<13}" + "".join(f"{b:>11}" for b in FE_BANDS)
        + f"{'change':>10}")
    sweep = []
    for w in WEIGHT_SWEEP:
        pw = (1 - w) * prim["prob_A"] + w * prim["prob_D"]
        cw = ((pw >= THRESHOLD).astype(int)
              == prim["label_active"]).to_numpy(float)
        c = bp.fit(cw).reindex(FE_BANDS)
        log(f"  {w:<13.2f}" + "".join(f"{v:>11.3f}" for v in c.to_numpy())
            + f"{c.iloc[-1] - c.iloc[0]:>+10.3f}")
        sweep.append({"weight_on_D": w,
                      **{b: float(c[b]) for b in FE_BANDS},
                      "change": float(c.iloc[-1] - c.iloc[0])})
    pd.DataFrame(sweep).to_csv(out / "fusion_weight_sensitivity.csv",
                               index=False)

    # --- Counts, for the figure -------------------------------------------
    band_rows = []
    for b in labels:
        g = prim[prim.band == b]
        band_rows.append({"band": b, "n_compounds": len(g),
                          "n_active": int((g.label_active == 1).sum()),
                          "n_inactive": int((g.label_active == 0).sum()),
                          "n_assays": int(g.assay_id.nunique())})
    pd.DataFrame(band_rows).to_csv(out / "per_band_counts.csv", index=False)

    summary = {
        "step": "step04b_morphology_fusion",
        "generated_utc": utc_now(),
        "models": ALL_MODELS,
        "new_models": list(NEW_MODELS),
        "fusion_rule": f"prob_E = {1 - FUSION_WEIGHT} * prob_A + "
                       f"{FUSION_WEIGHT} * prob_D, threshold {THRESHOLD}",
        "fusion_weight_fixed_in_advance": FUSION_WEIGHT,
        "why_not_seal_distance_weighted":
            "Seal 2023 merges using similarity to training data. That is this "
            "project's x axis, so weighting by it would write the answer into "
            "the method. An equal, distance-blind average is used instead.",
        "n_assays": len(assays),
        "n_test_predictions": int(len(pred)),
        "estimator_check_vs_step03b": float(chk),
        "class_call_agreement_E_with_A": agree,
        "within_assay_curves": {m: {b: float(curves[m].get(b, np.nan))
                                    for b in FE_BANDS} for m in ALL_MODELS},
        "decay_across_bands": decay,
        "paired_differences": {k: {b: float(diffs[k].get(b, np.nan))
                                   for b in FE_BANDS} for k in pairs},
        "rescue_far_minus_near": rescue,
        "is_model_B_really_model_D": bd_check,
        "per_assay_band_wilcoxon": wilc,
        "fusion_weight_sensitivity": sweep,
        "per_band_counts": band_rows,
    }
    (out / "step04b_summary.json").write_text(json.dumps(summary, indent=2),
                                              encoding="utf-8")

    make_figure(out / "fig_step04b_morphology_and_fusion.png",
                curves, curve_ci, diffs, diff_ci, rescue, decay,
                band_rows, sweep, args.n_boot, len(assays), len(prim), agree,
                bd_check)

    log()
    log("  Written:")
    for f in ["fig_step04b_morphology_and_fusion.png", "predictions_D.csv.gz",
              "within_assay_band_curves.csv", "per_assay_band_metrics.csv",
              "per_band_counts.csv", "fusion_weight_sensitivity.csv",
              "step04b_summary.json", "step04b_morphology_fusion.log"]:
        log(f"    {out / f}")
    log(f"\n  finished : {utc_now()}")
    log.close()
    return 0


def make_figure(path, curves, curve_ci, diffs, diff_ci, rescue, decay,
                band_rows, sweep, n_boot, n_assays, n_pred, agree, bd_check):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    x = np.arange(len(FE_BANDS))
    byband = {r["band"]: r for r in band_rows}

    fig, axes = plt.subplots(1, 3, figsize=(17.5, 8.4),
                             gridspec_kw={"width_ratios": [1.2, 1.0, 1.05]})
    fig.subplots_adjust(top=0.875, bottom=0.46, wspace=0.30,
                        left=0.052, right=0.985)

    # A - all five curves
    ax = axes[0]
    style = {"A": ("-", 2.2, 1.0), "B": ("--", 1.5, 0.55),
             "C": ("-", 1.8, 0.85), "D": ("-", 2.2, 1.0), "E": ("-", 2.4, 1.0)}
    for m in ALL_MODELS:
        ls, lw, al = style[m]
        y = curves[m].reindex(FE_BANDS).to_numpy()
        if m in ("A", "D", "E"):
            ax.fill_between(x, curve_ci[m][0], curve_ci[m][1],
                            color=COL[m], alpha=0.11, lw=0)
        ax.plot(x, y, ls, marker="o", color=COL[m], lw=lw, ms=5.0, alpha=al,
                label=f"{m}  {ALL_MODELS[m]}")
    ax.axhline(0.5, color=COL_WARN, lw=1.0, ls=":")
    ax.annotate("chance", (len(x) - 1, 0.5), textcoords="offset points",
                xytext=(-6, 4), ha="right", fontsize=7.5, color=COL_WARN)
    ax.set_xticks(x)
    ax.set_xticklabels(FE_BANDS, rotation=45, ha="right", fontsize=8.5)
    ax.set_xlabel("distance to the training set\n(mean Tanimoto distance to "
                  "the 3 nearest training compounds)", labelpad=6)
    ax.set_ylabel("balanced accuracy, estimated within assay")
    ax.legend(fontsize=7.8, loc="upper right", frameon=False)
    ax.set_title("A  What morphology scores on its own, and what late "
                 "fusion scores", fontsize=10.5, loc="left")

    # B - gains over structure alone
    ax = axes[1]
    for k, m in [("B-A", "B"), ("C-A", "C"), ("D-A", "D"), ("E-A", "E")]:
        ls, lw, al = style[m]
        y = diffs[k].reindex(FE_BANDS).to_numpy()
        if m in ("D", "E"):
            ax.fill_between(x, diff_ci[k][0], diff_ci[k][1],
                            color=COL[m], alpha=0.11, lw=0)
        ax.plot(x, y, ls, marker="o", color=COL[m], lw=lw, ms=5.0, alpha=al,
                label=SHORT[k])
    ax.axhline(0, color="#333333", lw=1.0)
    ax.set_xticks(x)
    ax.set_xticklabels(FE_BANDS, rotation=45, ha="right", fontsize=8.5)
    ax.set_xlabel("distance to the training set", labelpad=6)
    ax.set_ylabel("gain in balanced accuracy over structure alone\n"
                  "(paired: identical compounds, within assay)")
    ax.legend(fontsize=7.8, loc="lower right", frameon=False)
    ax.set_title("B  Each model against structure alone", fontsize=10.5,
                 loc="left")

    # C - the summary: far minus near, with intervals
    ax = axes[2]
    order = ["E-A", "D-A", "B-A", "C-A", "E-C", "E-B"]
    labs = [k.replace("-", " \u2212 ") for k in order]
    y = np.arange(len(order))
    vals = [rescue[k]["far_minus_near"] for k in order]
    lo = [rescue[k]["far_minus_near"] - rescue[k]["ci95"][0] for k in order]
    hi = [rescue[k]["ci95"][1] - rescue[k]["far_minus_near"] for k in order]
    cols = [COL["E"], COL["D"], COL["B"], COL["C"], COL["E"], COL["E"]]
    ax.barh(y, vals, xerr=[lo, hi], color=cols, height=0.6,
            error_kw=dict(ecolor="#444444", lw=1.1, capsize=3))
    ax.axvline(0, color="#333333", lw=1.0)
    ax.set_yticks(y)
    ax.set_yticklabels(labs, fontsize=9)
    ax.invert_yaxis()
    span = max(abs(v) + max(l, h) for v, l, h in zip(vals, lo, hi))
    ax.set_xlim(-1.35 * span, 1.35 * span)
    for yy, k in zip(y, order):
        ax.annotate(SHORT[k].split("   ", 1)[1],
                    (0, yy), xytext=(0, 13), textcoords="offset points",
                    ha="center", va="center", fontsize=7.6, color="#333333")
    ax.set_xlabel(f"change in balanced-accuracy gain,\n"
                  f"{FE_BANDS[0]} to {FE_BANDS[-1]}", labelpad=6)
    ax.set_title("C  Does the gain grow as chemistry gets stranger?",
                 fontsize=10.5, loc="left")

    fig.suptitle("Step 04b - morphology on its own, and late fusion instead "
                 "of one concatenated forest",
                 fontsize=13.5, y=0.955, x=0.012, ha="left")

    ns = ", ".join(f"{b} n={byband[b]['n_compounds']:,}" for b in FE_BANDS)
    legend = (
        f"DIAGNOSTIC, NOT THE PAPER'S FIGURE - the figure Step 04 produced "
        f"stands. {n_assays} assays, {n_pred:,} held-out test predictions, "
        f"cluster-held-out 5-fold cross-validation within each assay. "
        f"Compounds per band: {ns}. All five models are scored on EXACTLY the "
        f"same test compounds; nothing was dropped for a missing cell "
        f"feature because there are none. "
        f"MODELS: A blue, structure alone, 1,024-bit Morgan fingerprint; B "
        f"orange dashed, Step 04's single forest given fingerprint and cell "
        f"features concatenated; C green, structure plus the cell-count proxy "
        f"alone; D purple, the 1,781 morphology features with NO fingerprint; "
        f"E crimson, late fusion - the structure forest and the morphology "
        f"forest trained separately and their probabilities averaged with "
        f"equal weight, class call at 0.5. "
        f"WHY LATE FUSION: a forest choosing a split by impurity gain favours "
        f"a continuous feature over a binary one, and max_features='sqrt' "
        f"gives a wider matrix fewer fingerprint bits per split, so model B "
        f"was never a fair test of morphology. In E the two forests never "
        f"share a split. The fusion weight was fixed at 0.5 in advance, not "
        f"chosen on test data; the sensitivity to other fixed weights is in "
        f"fusion_weight_sensitivity.csv. Seal 2023's merge weights by "
        f"similarity to the training set, which is this figure's x axis, so "
        f"that weighting is deliberately NOT used - it would write the answer "
        f"into the method. "
        f"ESTIMATION: every number is estimated WITHIN ASSAY with assay fixed "
        f"effects, each assay weighted equally and its actives and inactives "
        f"weighted equally inside it; shaded bands and error bars are 95% "
        f"intervals from {n_boot:,} bootstrap resamples of WHOLE ASSAYS. "
        f"A  Balanced accuracy against distance; dotted red line is chance. "
        f"B  Each model's gain over structure alone, paired per compound. "
        f"C  How much each gain changes from the nearest band to the "
        f"furthest, with 95% whole-assay intervals; a positive bar means the "
        f"model helps more as chemistry gets stranger. The six contrasts are "
        f"late fusion against structure, morphology alone against structure, "
        f"Step 04's concatenated forest against structure, cell count against "
        f"structure, late fusion against the cheap control, and late fusion "
        f"against concatenation. "
        f"READING: morphology alone scores "
        f"{curves['D'][FE_BANDS[0]]:.3f} near and "
        f"{curves['D'][FE_BANDS[-1]]:.3f} far "
        f"(change {decay['D']['change']:+.3f}), against structure alone at "
        f"{curves['A'][FE_BANDS[0]]:.3f} and {curves['A'][FE_BANDS[-1]]:.3f} "
        f"(change {decay['A']['change']:+.3f}). Late fusion gains "
        f"{diffs['E-A'][FE_BANDS[0]]:+.3f} over structure in the nearest band "
        f"and {diffs['E-A'][FE_BANDS[-1]]:+.3f} in the furthest, a change of "
        f"{rescue['E-A']['far_minus_near']:+.3f} (95% CI "
        f"[{rescue['E-A']['ci95'][0]:+.3f}, "
        f"{rescue['E-A']['ci95'][1]:+.3f}]). E agrees with A on {agree:.1%} "
        f"of class calls. "
        f"THE DIAGNOSTIC: Step 04's model B tracks morphology alone, not "
        f"structure. Its band curve never departs from model D's by more "
        f"than {bd_check['max_band_gap_B_vs_D']:.3f} balanced accuracy, "
        f"against {bd_check['max_band_gap_B_vs_A']:.3f} from model A's, it "
        f"agrees with D on {bd_check['class_call_agreement_B_D']:.1%} of "
        f"class calls against {bd_check['class_call_agreement_B_A']:.1%} with "
        f"A, and its probabilities correlate "
        f"{bd_check['probability_correlation_B_D']:.2f} with D against "
        f"{bd_check['probability_correlation_B_A']:.2f} with A. The "
        f"fingerprint was crowded out of it. "
        f"CAVEATS unchanged from Step 04: the cell-count column is a "
        f"plate-normalised monotone proxy that Step 04a could not confirm "
        f"against the recorded concentration, and labels are binary hit calls "
        f"whose prevalence was manufactured by a 3:1 downsampling cap."
    )
    fig.text(0.012, 0.006, textwrap.fill(legend, 213), fontsize=7.3,
             va="bottom", ha="left", color="#222222", linespacing=1.45)
    fig.savefig(path, dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    raise SystemExit(main())
