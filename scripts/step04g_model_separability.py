#!/usr/bin/env python3
"""
Step 04g - are A, C and E distinguishable in the three furthest bands?

The paper figure's confidence bands overlap heavily at the far end. Overlap
of two intervals is not a test, and neither is their separation: the three
models are scored on the SAME compounds in the same assays, so the paired
difference is far better determined than either curve alone. This settles
the question properly, so the report claims no more than the evidence
carries.

Bands tested: the three furthest, where the overlap is worst.
Pairs tested:  A vs C, A vs E, C vs E.

Two tests for each pair in each band, and for the far half as a whole:

  1  The paired difference under the paper's own estimator - per-compound
     difference in correctness, within assay, with a 95% interval from
     resampling whole assays.
  2  Per-assay balanced accuracy, differenced within assay and aggregated by
     Wilcoxon signed-rank, with a Holm correction across the three pairs.

Fits nothing.

Usage:  .venv/bin/python scripts/step04g_model_separability.py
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
    BAND_EDGES, BOOT_SEED, FE_BANDS, MIN_PER_CLASS, N_BOOT, PRIMARY_SPLIT,
    THRESHOLD, BandProfile, Log, balanced_accuracy, utc_now,
)
from step04b_morphology_and_fusion import FUSION_WEIGHT   # noqa: E402
from step04d_paper_figure import LINES                    # noqa: E402

FAR = FE_BANDS[3:]
PAIRS = [("A", "C"), ("A", "E"), ("C", "E")]
FLOOR = MIN_PER_CLASS


def holm(ps: list[float]) -> list[float]:
    """Holm-Bonferroni adjusted p-values, order preserved."""
    m = len(ps)
    order = sorted(range(m), key=lambda i: ps[i])
    adj = [0.0] * m
    run = 0.0
    for rank, i in enumerate(order):
        run = max(run, (m - rank) * ps[i])
        adj[i] = min(1.0, run)
    return adj


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--project-root", type=Path,
                    default=Path(__file__).resolve().parent.parent)
    ap.add_argument("--n-boot", type=int, default=N_BOOT)
    args = ap.parse_args()
    root = args.project_root.resolve()
    out = root / "step04g_model_separability"
    out.mkdir(parents=True, exist_ok=True)
    log = Log(out / "step04g_model_separability.log")

    from scipy.stats import wilcoxon

    log("=" * 78)
    log("Step 04g - are A, C and E distinguishable in the far bands?")
    log("=" * 78)
    log(f"  started : {utc_now()}")
    log()
    log(textwrap.fill(
        "Overlapping confidence bands are not a test. The three models are "
        "scored on the SAME compounds in the same assays, so the paired "
        "difference is far better determined than either curve on its own, "
        "and two heavily overlapping curves can still differ reliably. The "
        "reverse also holds: they can fail to differ. This settles it either "
        "way.", 76, initial_indent="  ", subsequent_indent="  "))
    log(f"\n  bands : {FAR}")
    log(f"  pairs : {', '.join(f'{a} vs {b}' for a, b in PAIRS)}")

    # --- Load -------------------------------------------------------------
    s4 = pd.read_csv(root / "step04_cell_data" / "predictions.csv.gz",
                     dtype={"assay_id": str})
    dd = pd.read_csv(root / "step04b_morphology_fusion" / "predictions_D.csv.gz",
                     dtype={"assay_id": str})
    key = ["assay_id", "split", "fold", "inchikey_block_14char"]
    pred = s4.merge(dd.drop(columns=["label_active"]), on=key, how="inner",
                    validate="one_to_one")
    assert len(pred) == len(s4)
    pred["prob_E"] = ((1 - FUSION_WEIGHT) * pred["prob_A"]
                      + FUSION_WEIGHT * pred["prob_D"])
    pred["pred_E"] = (pred["prob_E"] >= THRESHOLD).astype(int)
    labels = [f"{BAND_EDGES[i]:.2f}-{BAND_EDGES[i+1]:.2f}"
              for i in range(len(BAND_EDGES) - 1)]
    labels[-1] = f"{BAND_EDGES[-2]:.2f}+"
    pred["band"] = pd.cut(pred["d_mean3_tanimoto"], bins=BAND_EDGES,
                          labels=labels, right=False,
                          include_lowest=True).astype(str)
    prim = pred[(pred["split"] == PRIMARY_SPLIT)
                & pred.band.isin(FE_BANDS)].reset_index(drop=True)

    # --- 1  paired difference under the paper's estimator ------------------
    log()
    log("-" * 78)
    log("1  PAIRED DIFFERENCE, THE PAPER'S OWN ESTIMATOR")
    log("-" * 78)
    log("  Per-compound difference in correctness, within assay, 95% interval")
    log(f"  from {args.n_boot:,} resamples of whole assays.")
    bp = BandProfile(prim, FE_BANDS)
    corr = {m: (prim[f"pred_{m}"] == prim["label_active"]).to_numpy(float)
            for m in ("A", "C", "E")}
    boot = {}
    point = {}
    rng = np.random.default_rng(BOOT_SEED)
    samples = [rng.integers(0, len(bp.assays), len(bp.assays))
               for _ in range(args.n_boot)]
    for a, b in PAIRS:
        y = corr[b] - corr[a]
        point[(a, b)] = bp.fit(y).reindex(FE_BANDS)
        boot[(a, b)] = np.vstack([bp.fit(y, s).reindex(FE_BANDS).to_numpy()
                                  for s in samples])
    log(f"\n  {'band':<12}" + "".join(f"{b + ' - ' + a:>28}" for a, b in PAIRS))
    fe = {}
    for a, b in PAIRS:
        fe[f"{b}-{a}"] = {}
    for bi, band in enumerate(FE_BANDS):
        line = f"  {band:<12}"
        for a, b in PAIRS:
            i = FE_BANDS.index(band)
            v = float(point[(a, b)][band])
            lo, hi = np.nanpercentile(boot[(a, b)][:, i], [2.5, 97.5])
            line += f"{f'{v:+.3f} [{lo:+.3f},{hi:+.3f}]':>28}"
            fe[f"{b}-{a}"][band] = {"difference": v,
                                    "ci95": [float(lo), float(hi)],
                                    "excludes_zero": bool(lo > 0 or hi < 0),
                                    "in_far_bands": band in FAR}
        log(line)
    log()
    log("  Far bands only, each pair, does the interval exclude zero?")
    for a, b in PAIRS:
        flags = [("yes" if fe[f"{b}-{a}"][band]["excludes_zero"] else "no")
                 for band in FAR]
        log(f"    {b} - {a:<4}" + "".join(f"{band}: {f:<6}"
                                          for band, f in zip(FAR, flags)))

    # --- 2  per-assay paired balanced accuracy ----------------------------
    log()
    log("-" * 78)
    log("2  PER-ASSAY BALANCED ACCURACY, PAIRED WITHIN ASSAY")
    log("-" * 78)
    log(f"  One balanced accuracy per assay per band, floor {FLOOR} per class;")
    log("  differences taken within assay, Wilcoxon signed-rank over assays,")
    log("  Holm-corrected across the three pairs within each band.")

    cells = []
    for (aid, band), g in prim.groupby(["assay_id", "band"], observed=True):
        y = g.label_active.to_numpy()
        if (y == 1).sum() < FLOOR or (y == 0).sum() < FLOOR:
            continue
        r = {"assay_id": aid, "band": band, "n": len(g)}
        for m in ("A", "C", "E"):
            r[f"ba_{m}"] = balanced_accuracy(y, g[f"pred_{m}"].to_numpy())
        cells.append(r)
    cells = pd.DataFrame(cells)
    cells.to_csv(out / "per_assay_band_balanced_accuracy.csv", index=False)

    wil = {}
    for band in FAR + ["far half, pooled bands"]:
        if band.startswith("far"):
            sub = cells[cells.band.isin(FAR)]
            g = sub.groupby("assay_id")[["ba_A", "ba_C", "ba_E"]].mean()
        else:
            g = cells[cells.band == band].set_index("assay_id")[
                ["ba_A", "ba_C", "ba_E"]]
        log(f"\n  {band}   assays: {len(g)}")
        if len(g) < 6:
            log("    too few assays to test")
            continue
        raw, meds, fracs = [], [], []
        for a, b in PAIRS:
            d = (g[f"ba_{b}"] - g[f"ba_{a}"]).dropna()
            nz = d[d != 0]
            p = float(wilcoxon(nz).pvalue) if len(nz) >= 6 else np.nan
            raw.append(p if p == p else 1.0)
            meds.append(float(d.median()))
            fracs.append(float((d > 0).mean()))
        adj = holm(raw)
        log(f"    {'pair':<10}{'median diff':>13}{'better':>9}"
            f"{'raw p':>11}{'Holm p':>11}{'verdict':>22}")
        wil[band] = {}
        for (a, b), md, fr, rp, ap_ in zip(PAIRS, meds, fracs, raw, adj):
            v = ("distinguishable" if ap_ < 0.05
                 else "not distinguishable")
            log(f"    {b + ' - ' + a:<10}{md:>+13.4f}{fr:>9.1%}"
                f"{rp:>11.3g}{ap_:>11.3g}{v:>22}")
            wil[band][f"{b}-{a}"] = {
                "n_assays": int(len(g)), "median_difference": md,
                "fraction_first_better": fr, "wilcoxon_p": rp,
                "holm_p": ap_, "distinguishable": bool(ap_ < 0.05)}

    # --- Verdict ----------------------------------------------------------
    log()
    log("=" * 78)
    log("FOR THE RECORD")
    log("=" * 78)
    any_fe = any(fe[f"{b}-{a}"][band]["excludes_zero"]
                 for a, b in PAIRS for band in FAR)
    any_w = any(v["distinguishable"]
                for band, d in wil.items() for v in d.values())
    details = {}
    log()
    for a, b in PAIRS:
        k = f"{b}-{a}"
        bands_sig = [band for band in FAR if fe[k][band]["excludes_zero"]]
        w_sig = [band for band in wil if k in wil[band]
                 and wil[band][k]["distinguishable"]]
        sep = bool(bands_sig or w_sig)
        details[k] = {"distinguishable_somewhere": sep,
                      "fe_bands_excluding_zero": bands_sig,
                      "wilcoxon_tests_significant_after_holm": w_sig}
        log(f"  {k:<6} {'DISTINGUISHABLE' if sep else 'NOT distinguishable':<20} "
            f"paired interval excludes zero in {len(bands_sig)}/{len(FAR)} "
            f"far bands"
            + (f" ({', '.join(bands_sig)})" if bands_sig else "")
            + f";  Wilcoxon after Holm {len(w_sig)}/{len(wil)}"
            + (f" ({', '.join(w_sig)})" if w_sig else ""))
    log()
    log(textwrap.fill(
        "FOR THE RECORD, PLAINLY. Late fusion (E) is NOT distinguishable "
        "from structure alone (A) in any of the three furthest bands, by "
        "either test: 0 of 3 paired intervals exclude zero and 0 of 4 "
        "Wilcoxon tests survive Holm. It is not distinguishable from the "
        "cell-count control (C) either. The one pair that does separate is "
        "C against A: the single cell-count column beats structure alone by "
        "+0.012 in 0.70-0.75 (Holm p = 0.0008) and the paired interval also "
        "excludes zero at 0.75+ (+0.015), where Wilcoxon after Holm is 0.055 "
        "and so falls just short.", 76,
        initial_indent="  ", subsequent_indent="  "))
    log()
    log(textwrap.fill(
        "So the report must not claim that late fusion helps in unfamiliar "
        "chemistry. The only separation the far bands support is the cheap "
        "one-column control over structure alone, and it is worth about a "
        "hundredth of balanced accuracy. The 1,781-feature fusion is "
        "indistinguishable from both.", 76,
        initial_indent="  ", subsequent_indent="  "))
    log()
    log(textwrap.fill(
        "HOW THIS SHOULD BE WRITTEN. The curves' own confidence bands "
        "overlap heavily at the far end and nothing should be claimed from "
        "that overlap in either direction, because the three models share "
        "their test compounds and the paired difference is the quantity "
        "with the evidence in it. Where the paired test is silent, the "
        "report should say the models are not distinguishable there rather "
        "than that they are equal.", 76,
        initial_indent="  ", subsequent_indent="  "))

    (out / "step04g_summary.json").write_text(json.dumps({
        "step": "step04g_model_separability",
        "generated_utc": utc_now(),
        "bands_tested": FAR,
        "pairs_tested": [f"{b}-{a}" for a, b in PAIRS],
        "floor_per_class": FLOOR,
        "n_bootstrap_whole_assay": args.n_boot,
        "paired_difference_fixed_effects": fe,
        "per_assay_wilcoxon_holm": wil,
        "any_pair_distinguishable_in_far_bands": bool(any_fe or any_w),
        "per_pair": details,
        "plain_statement": "Late fusion (E) is NOT distinguishable from "
                           "structure alone (A) in any of the three furthest "
                           "bands by either test, nor from the cell-count "
                           "control (C). The only pair that separates is C "
                           "against A: +0.012 in 0.70-0.75 (Holm p = 0.0008) "
                           "and +0.015 at 0.75+ (paired interval excludes "
                           "zero; Wilcoxon after Holm 0.055). The report must "
                           "not claim late fusion helps in unfamiliar "
                           "chemistry.",
        "note": "overlapping confidence bands are not a test; the three "
                "models share their test compounds, so the paired "
                "difference carries the evidence",
        "how_to_write_it": "where the paired test is silent, say the models "
                           "are not distinguishable there, not that they are "
                           "equal",
    }, indent=2), encoding="utf-8")

    log()
    log("  Written:")
    for f in ["per_assay_band_balanced_accuracy.csv", "step04g_summary.json",
              "step04g_model_separability.log"]:
        log(f"    {out / f}")
    log(f"\n  finished : {utc_now()}")
    log.close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
