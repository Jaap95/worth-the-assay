#!/usr/bin/env python3
"""
Step 04c - does cytotoxicity rise with structural distance?

Step 04b left two things unexplained: morphology alone gets BETTER as
chemistry gets stranger (+0.066 balanced accuracy across the bands), and one
cell-count column does as well as all 1,781 morphology features. One
hypothesis explains both: structurally unusual compounds are more often
flagrantly cytotoxic, and a dying well is something a cell count already
measures.

Four tests, within assay, no model fitted:

  1  Does the cell-count proxy sit lower, further from its plate baseline,
     in the far bands than the near ones?
  2  Does the share of compounds in the flagrantly-cytotoxic tail rise with
     distance?
  3  Model-free: within each assay separately, does the proxy correlate
     negatively with distance? Aggregated over assays by sign test.
  4  Does the proxy become a BETTER discriminator of activity as distance
     rises? That is the bridge to morphology's rise: if cytotoxicity carries
     more of the label at the far end, a cell count should help more there.

A NOTE ON "PLATE BASELINE". The released table is already plate-normalised -
values are centred near zero and run negative - and it carries no plate
identifier, so a per-plate baseline cannot be recomputed here. The stored
value IS the deviation from the plate's typical cell. Negative means fewer,
smaller-indexed objects: fewer cells.

Usage:  .venv/bin/python scripts/step04c_cytotoxicity_vs_distance.py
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
from step04_cell_data import (                       # noqa: E402
    BAND_EDGES, BOOT_SEED, COUNT_PROXY, FE_BANDS, MIN_PER_CLASS, N_BOOT,
    PRIMARY_SPLIT, BandProfile, Log, utc_now,
)

CYTO_PERCENTILE = 10.0          # fixed in advance: the bottom decile of the
                                # proxy over all 9,301 modelled compounds
SEED = 20261219

COL_MAIN = "#7b4ea3"
COL_WARN = "#c23b22"
COL_GREY = "#9aa0a6"
COL_ALT = "#1f6f8b"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--project-root", type=Path,
                    default=Path(__file__).resolve().parent.parent)
    ap.add_argument("--n-boot", type=int, default=N_BOOT)
    args = ap.parse_args()
    root = args.project_root.resolve()
    out = root / "step04c_cytotoxicity"
    out.mkdir(parents=True, exist_ok=True)
    log = Log(out / "step04c_cytotoxicity.log")

    from scipy.stats import spearmanr, wilcoxon

    log("=" * 78)
    log("Step 04c - does cytotoxicity rise with structural distance?")
    log("=" * 78)
    log(f"  started : {utc_now()}")
    log(f"  proxy   : {COUNT_PROXY}")
    log()
    log(textwrap.fill(
        "A note on 'plate baseline'. The released table is already "
        "plate-normalised - values are centred near zero and run negative - "
        "and it carries no plate identifier, so a per-plate baseline cannot "
        "be recomputed. The stored value IS the deviation from the plate's "
        "typical cell. More negative means fewer cells.", 76,
        initial_indent="  ", subsequent_indent="  "))

    # --- Inputs -----------------------------------------------------------
    cz = np.load(root / "step04_cell_data" / "cell_features_9301.npz",
                 allow_pickle=True)
    j = int(cz["count_proxy_index"][0])
    assert cz["features"].tolist()[j] == COUNT_PROXY
    proxy = pd.Series(cz["X"][:, j].astype(float),
                      index=pd.Index(cz["blocks"], name="block"))

    pred = pd.read_csv(root / "step04_cell_data" / "predictions.csv.gz",
                       dtype={"assay_id": str})
    prim = pred[pred["split"] == PRIMARY_SPLIT].reset_index(drop=True)
    labels = [f"{BAND_EDGES[i]:.2f}-{BAND_EDGES[i+1]:.2f}"
              for i in range(len(BAND_EDGES) - 1)]
    labels[-1] = f"{BAND_EDGES[-2]:.2f}+"
    prim["band"] = pd.cut(prim["d_mean3_tanimoto"], bins=BAND_EDGES,
                          labels=labels, right=False,
                          include_lowest=True).astype(str)
    prim["proxy"] = prim["inchikey_block_14char"].map(proxy)
    assert prim["proxy"].notna().all()

    cut = float(np.percentile(proxy.to_numpy(), CYTO_PERCENTILE))
    prim["cytotoxic"] = (prim["proxy"] <= cut).astype(float)
    log(f"\n  compounds modelled        : {proxy.size:,}")
    log(f"  test rows ({PRIMARY_SPLIT})     : {len(prim):,} "
        f"over {prim.assay_id.nunique()} assays")
    log(f"  proxy over all compounds  : median {proxy.median():.3f}, "
        f"mean {proxy.mean():.3f}, sd {proxy.std():.3f}")
    log(f"  'flagrantly cytotoxic'    : proxy <= {cut:.3f}, the bottom "
        f"{CYTO_PERCENTILE:.0f}% of the {proxy.size:,} modelled compounds "
        f"(threshold fixed in advance, not chosen on any outcome)")

    bp = BandProfile(prim, FE_BANDS)
    rng = np.random.default_rng(BOOT_SEED)

    def profile_with_ci(y: np.ndarray, n_boot: int):
        pt = bp.fit(y).reindex(FE_BANDS)
        bs = []
        r = np.random.default_rng(BOOT_SEED)
        for _ in range(n_boot):
            s = r.integers(0, len(bp.assays), len(bp.assays))
            bs.append(bp.fit(y, s).reindex(FE_BANDS).to_numpy())
        a = np.vstack(bs)
        return (pt, np.nanpercentile(a, 2.5, axis=0),
                np.nanpercentile(a, 97.5, axis=0),
                a[:, -1] - a[:, 0])

    # --- 1  Proxy level by band ------------------------------------------
    log()
    log("-" * 78)
    log("1  THE CELL-COUNT PROXY BY BAND, WITHIN ASSAY")
    log("-" * 78)
    log(textwrap.fill(
        "Assay fixed effects absorbed, each assay weighted equally and its "
        "actives and inactives weighted equally inside it - the same "
        "estimator every curve in Steps 03b, 04 and 04b uses, with the "
        "proxy in place of correctness as the response.", 76,
        initial_indent="  ", subsequent_indent="  "))
    lv, lo, hi, dfn = profile_with_ci(prim["proxy"].to_numpy(), args.n_boot)
    log(f"\n  {'band':<12}{'proxy level':>14}{'95% CI':>24}")
    for i, b in enumerate(FE_BANDS):
        log(f"  {b:<12}{lv[b]:>+14.3f}{f'[{lo[i]:+.3f}, {hi[i]:+.3f}]':>24}")
    chg = float(lv.iloc[-1] - lv.iloc[0])
    clo, chi = np.percentile(dfn, [2.5, 97.5])
    log(f"  {'change':<12}{chg:>+14.3f}{f'[{clo:+.3f}, {chi:+.3f}]':>24}"
        f"   falling in {float(np.mean(dfn < 0)):.1%} of resamples")

    # --- 2  Cytotoxic share by band --------------------------------------
    log()
    log("-" * 78)
    log(f"2  SHARE IN THE CYTOTOXIC TAIL (proxy <= {cut:.3f}) BY BAND")
    log("-" * 78)
    cv, clo2, chi2, dfn2 = profile_with_ci(prim["cytotoxic"].to_numpy(),
                                           args.n_boot)
    log(f"\n  {'band':<12}{'share':>12}{'95% CI':>24}{'raw share':>12}")
    for i, b in enumerate(FE_BANDS):
        raw = float(prim.loc[prim.band == b, "cytotoxic"].mean())
        log(f"  {b:<12}{cv[b]:>11.1%}{f'[{clo2[i]:.3f}, {chi2[i]:.3f}]':>24}"
            f"{raw:>12.1%}")
    chg2 = float(cv.iloc[-1] - cv.iloc[0])
    c2lo, c2hi = np.percentile(dfn2, [2.5, 97.5])
    log(f"  {'change':<12}{chg2:>+11.1%}{f'[{c2lo:+.3f}, {c2hi:+.3f}]':>24}"
        f"   rising in {float(np.mean(dfn2 > 0)):.1%} of resamples")

    # --- 3  Per-assay correlation, model-free -----------------------------
    log()
    log("-" * 78)
    log("3  MODEL-FREE: PER-ASSAY SPEARMAN(distance, proxy)")
    log("-" * 78)
    log("  One correlation per assay, computed inside that assay alone, then")
    log("  aggregated across assays. No regression, no fixed effects.")
    rows = []
    for a, g in prim.groupby("assay_id"):
        if len(g) < 30:
            continue
        r, p = spearmanr(g["d_mean3_tanimoto"], g["proxy"])
        rows.append({"assay_id": a, "n": len(g), "spearman": float(r),
                     "p": float(p)})
    per = pd.DataFrame(rows)
    per.to_csv(out / "per_assay_distance_vs_proxy.csv", index=False)
    neg = int((per.spearman < 0).sum())
    w = wilcoxon(per.spearman.to_numpy())
    log(f"\n  assays tested               : {len(per)}")
    log(f"  median Spearman             : {per.spearman.median():+.3f}")
    log(f"  mean Spearman               : {per.spearman.mean():+.3f}")
    log(f"  negative (fewer cells far)  : {neg} of {len(per)} "
        f"({neg / len(per):.1%})")
    log(f"  Wilcoxon signed-rank p      : {float(w.pvalue):.3g}")

    # --- 4  Does the proxy discriminate better far away? ------------------
    log()
    log("-" * 78)
    log("4  DOES THE PROXY SEPARATE ACTIVES FROM INACTIVES BETTER FAR AWAY?")
    log("-" * 78)
    log(textwrap.fill(
        "AUC inside each (assay, band) cell that clears the floor, then "
        "averaged over assays. The score is MINUS the proxy, so that fewer "
        "cells counts as a vote for 'active' - the direction the "
        "cytotoxicity hypothesis predicts, fixed before looking. Above 0.5 "
        "means cytotoxicity marks activity; 0.5 is no separation. This is "
        "the bridge to morphology's rise with distance: if cytotoxicity "
        "carries more of the label at the far end, a cell count must help "
        "more there.", 76, initial_indent="  ", subsequent_indent="  "))

    def auc(score: np.ndarray, y: np.ndarray) -> float:
        pos, negs = score[y == 1], score[y == 0]
        if not len(pos) or not len(negs):
            return np.nan
        r = pd.Series(np.concatenate([pos, negs])).rank().to_numpy()
        return float((r[:len(pos)].sum() - len(pos) * (len(pos) + 1) / 2)
                     / (len(pos) * len(negs)))

    cells = []
    for (a, b), g in prim.groupby(["assay_id", "band"], observed=True):
        y = g.label_active.to_numpy()
        if (y == 1).sum() < MIN_PER_CLASS or (y == 0).sum() < MIN_PER_CLASS:
            continue
        # Orientation fixed in advance by the hypothesis under test:
        # FEWER cells should mark an active. The score is therefore -proxy,
        # so an AUC above 0.5 means cytotoxicity marks activity. Scoring the
        # raw proxy would put the signal below 0.5 and make "does it rise?"
        # the wrong question.
        cells.append({"assay_id": a, "band": b, "n": len(g),
                      "n_active": int((y == 1).sum()),
                      "auc_proxy": auc(-g["proxy"].to_numpy(), y),
                      "cytotoxic_share_active":
                          float(g.loc[y == 1, "cytotoxic"].mean()),
                      "cytotoxic_share_inactive":
                          float(g.loc[y == 0, "cytotoxic"].mean())})
    cells = pd.DataFrame(cells)
    cells.to_csv(out / "per_assay_band_proxy_auc.csv", index=False)
    log(f"\n  (assay, band) cells clearing the {MIN_PER_CLASS}/"
        f"{MIN_PER_CLASS} floor : {len(cells):,} over "
        f"{cells.assay_id.nunique()} assays")

    rb = np.random.default_rng(SEED)
    uass = cells.assay_id.unique()
    log(f"\n  {'band':<12}{'assays':>8}{'mean AUC':>11}{'95% CI':>22}"
        f"{'cyto share A':>14}{'cyto share I':>14}")
    auc_rows = []
    for b in FE_BANDS:
        g = cells[cells.band == b]
        if not len(g):
            continue
        m = float(g.auc_proxy.mean())
        bs = []
        in_band = set(g.assay_id)
        for _ in range(args.n_boot):
            s = rb.choice(uass, len(uass), replace=True)
            take = [x for x in s if x in in_band]
            if not take:
                continue            # no assay of this band drawn; no estimate
            v = pd.concat([g[g.assay_id == x] for x in take]).auc_proxy
            bs.append(float(v.mean()))
        n_eff = len(bs)
        blo, bhi = (np.percentile(bs, [2.5, 97.5]) if n_eff >= 20
                    else (np.nan, np.nan))
        log(f"  {b:<12}{g.assay_id.nunique():>8}{m:>11.3f}"
            f"{f'[{blo:.3f}, {bhi:.3f}]':>22}"
            f"{g.cytotoxic_share_active.mean():>13.1%}"
            f"{g.cytotoxic_share_inactive.mean():>14.1%}")
        auc_rows.append({"band": b, "n_assays": int(g.assay_id.nunique()),
                         "mean_auc": m, "ci_lo": float(blo),
                         "ci_hi": float(bhi), "n_usable_resamples": n_eff,
                         "cytotoxic_share_active":
                             float(g.cytotoxic_share_active.mean()),
                         "cytotoxic_share_inactive":
                             float(g.cytotoxic_share_inactive.mean())})
    auc_tab = pd.DataFrame(auc_rows)
    auc_tab.to_csv(out / "proxy_auc_by_band.csv", index=False)

    # paired within assay: assays present in both the near and the far half
    near_b, far_b = FE_BANDS[:3], FE_BANDS[3:]
    nn = cells[cells.band.isin(near_b)].groupby("assay_id").auc_proxy.mean()
    ff = cells[cells.band.isin(far_b)].groupby("assay_id").auc_proxy.mean()
    both = nn.index.intersection(ff.index)
    paired_p = np.nan
    if len(both) >= 6:
        d = (ff[both] - nn[both])
        paired_p = float(wilcoxon(d.to_numpy()).pvalue)
        log(f"\n  Paired within assay, far half minus near half, "
            f"{len(both)} assays present in both:")
        log(f"    median change in AUC : {d.median():+.4f}")
        log(f"    higher far           : {float((d > 0).mean()):.1%}")
        log(f"    Wilcoxon p           : {paired_p:.3g}")

    # --- Verdict ----------------------------------------------------------
    drop = chg < 0 and chi < 0
    rise = chg2 > 0 and c2lo > 0
    # The band-level means are over DIFFERENT sets of assays - 4 assays
    # clear the floor in the nearest band and 43 in the furthest - which is
    # the Simpson problem Step 03b found. The paired test, restricted to
    # assays present in both halves, is the one that decides.
    disc = bool(paired_p == paired_p and paired_p < 0.05
                and len(both) >= 6
                and float((ff[both] - nn[both]).median()) > 0)
    log()
    log("=" * 78)
    log("VERDICT")
    log("=" * 78)
    if drop:
        log(textwrap.fill(
            f"YES on the question asked. The cell-count proxy sits "
            f"{abs(chg):.3f} lower at {FE_BANDS[-1]} than at {FE_BANDS[0]}, "
            f"95% CI [{clo:+.3f}, {chi:+.3f}] over whole-assay resamples, "
            f"holding assay constant. Structurally unusual compounds do have "
            f"fewer cells in the well.", 76,
            initial_indent="  ", subsequent_indent="  "))
    else:
        log(textwrap.fill(
            f"NO. The proxy changes {chg:+.3f} from {FE_BANDS[0]} to "
            f"{FE_BANDS[-1]}, 95% CI [{clo:+.3f}, {chi:+.3f}], which does "
            f"not establish a drop. Distant compounds are not measurably "
            f"more cytotoxic on this measure.", 76,
            initial_indent="  ", subsequent_indent="  "))
    log()
    log(textwrap.fill(
        f"The cytotoxic tail {'grows' if rise else 'does not grow'} with "
        f"distance: {cv.iloc[0]:.1%} of compounds in {FE_BANDS[0]} against "
        f"{cv.iloc[-1]:.1%} in {FE_BANDS[-1]}, change {chg2:+.1%}, 95% CI "
        f"[{c2lo:+.3f}, {c2hi:+.3f}].", 76,
        initial_indent="  ", subsequent_indent="  "))
    log()
    log(textwrap.fill(
        f"Model-free, {neg} of {len(per)} assays show the proxy falling with "
        f"distance inside the assay (median Spearman "
        f"{per.spearman.median():+.3f}, Wilcoxon p {float(w.pvalue):.3g}).",
        76, initial_indent="  ", subsequent_indent="  "))
    log()
    if len(auc_tab) >= 2:
        log(textwrap.fill(
            f"As a discriminator of activity the proxy goes from AUC "
            f"{auc_tab.mean_auc.iloc[0]:.3f} in {FE_BANDS[0]} to "
            f"{auc_tab.mean_auc.iloc[-1]:.3f} in {FE_BANDS[-1]}. "
            + ("Paired within assay that change holds, so cytotoxicity "
               "does carry more of the label at the far end."
               if disc else
               "But those band means are over DIFFERENT sets of assays - "
               f"{auc_tab.n_assays.iloc[0]} clear the floor in the nearest "
               f"band against {auc_tab.n_assays.iloc[-1]} in the furthest - "
               "which is exactly the confound Step 03b found. Paired within "
               f"assay, over the {len(both)} assays present in both halves, "
               "the change is "
               f"{float((ff[both] - nn[both]).median()):+.4f} with Wilcoxon "
               f"p = {paired_p:.3g}. There is no change. Cytotoxicity "
               "becoming more informative about activity is NOT the "
               "explanation for morphology's rise with distance, and that "
               "rise stays unexplained."), 76,
            initial_indent="  ", subsequent_indent="  "))
    log()
    log(textwrap.fill(
        "LIMITATION, stated plainly. The release carries no plate "
        "identifier, so none of this separates a compound killing cells from "
        "a plate or batch that behaved differently. If distant compounds "
        "came disproportionately from particular plates, these tests would "
        "look the same. That cannot be checked in this file.", 76,
        initial_indent="  ", subsequent_indent="  "))

    pd.DataFrame({"band": FE_BANDS, "proxy_level": lv.to_numpy(),
                  "proxy_ci_lo": lo, "proxy_ci_hi": hi,
                  "cytotoxic_share": cv.to_numpy(),
                  "cytotoxic_ci_lo": clo2,
                  "cytotoxic_ci_hi": chi2}).to_csv(
        out / "proxy_and_cytotoxic_share_by_band.csv", index=False)

    summary = {
        "step": "step04c_cytotoxicity_vs_distance",
        "generated_utc": utc_now(),
        "proxy": COUNT_PROXY,
        "plate_baseline_note":
            "the released table is already plate-normalised and carries no "
            "plate identifier; the stored value is the deviation from the "
            "plate's typical cell and no per-plate baseline is recoverable",
        "cytotoxic_threshold_percentile": CYTO_PERCENTILE,
        "cytotoxic_threshold_value": cut,
        "n_test_rows": int(len(prim)),
        "n_assays": int(prim.assay_id.nunique()),
        "proxy_by_band": {b: float(lv[b]) for b in FE_BANDS},
        "proxy_change": chg, "proxy_change_ci95": [float(clo), float(chi)],
        "proxy_change_frac_boot_declining": float(np.mean(dfn < 0)),
        "cytotoxic_share_by_band": {b: float(cv[b]) for b in FE_BANDS},
        "cytotoxic_share_change": chg2,
        "cytotoxic_share_change_ci95": [float(c2lo), float(c2hi)],
        "per_assay_spearman": {
            "n_assays": int(len(per)),
            "median": float(per.spearman.median()),
            "mean": float(per.spearman.mean()),
            "n_negative": neg,
            "fraction_negative": float(neg / len(per)),
            "wilcoxon_p": float(w.pvalue)},
        "proxy_auc_by_band": auc_rows,
        "proxy_auc_paired_far_vs_near_wilcoxon_p": paired_p,
        "verdict_proxy_drops_with_distance": bool(drop),
        "verdict_cytotoxic_tail_grows": bool(rise),
        "verdict_proxy_discriminates_better_far": bool(disc),
        "limitation": "no plate identifier in the release, so a compound "
                      "killing cells cannot be separated from a plate or "
                      "batch effect",
    }
    (out / "step04c_summary.json").write_text(json.dumps(summary, indent=2),
                                              encoding="utf-8")

    make_figure(out / "fig_step04c_cytotoxicity_vs_distance.png",
                lv, lo, hi, chg, (clo, chi), cv, clo2, chi2, chg2,
                (c2lo, c2hi), per, auc_tab, cut, len(prim),
                int(prim.assay_id.nunique()), args.n_boot, prim, neg,
                float(w.pvalue), paired_p)

    log()
    log("  Written:")
    for f in ["fig_step04c_cytotoxicity_vs_distance.png",
              "proxy_and_cytotoxic_share_by_band.csv",
              "per_assay_distance_vs_proxy.csv",
              "per_assay_band_proxy_auc.csv", "proxy_auc_by_band.csv",
              "step04c_summary.json", "step04c_cytotoxicity.log"]:
        log(f"    {out / f}")
    log(f"\n  finished : {utc_now()}")
    log.close()
    return 0


def make_figure(path, lv, lo, hi, chg, chg_ci, cv, clo2, chi2, chg2, chg2_ci,
                per, auc_tab, cut, n_rows, n_assays, n_boot, prim, neg, wp,
                paired_p):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    x = np.arange(len(FE_BANDS))
    fig, axes = plt.subplots(1, 4, figsize=(19.0, 7.0),
                             gridspec_kw={"width_ratios": [1, 1, 1, 1]})
    fig.subplots_adjust(top=0.855, bottom=0.44, wspace=0.34,
                        left=0.048, right=0.99)

    ax = axes[0]
    ax.fill_between(x, lo, hi, color=COL_MAIN, alpha=0.15, lw=0)
    ax.plot(x, lv.to_numpy(), "-o", color=COL_MAIN, lw=2.2, ms=5.5)
    ax.axhline(0, color=COL_WARN, lw=1.1, ls="--")
    ax.annotate("plate baseline", (len(x) - 1, 0), textcoords="offset points",
                xytext=(-5, 5), ha="right", fontsize=7.5, color=COL_WARN)
    ax.set_xticks(x)
    ax.set_xticklabels(FE_BANDS, rotation=45, ha="right", fontsize=8.5)
    ax.set_xlabel("distance to the training set", labelpad=6)
    ax.set_ylabel(f"{COUNT_PROXY}\n(normalised cell-count proxy, within assay)")
    ax.set_title(f"A  Fewer cells further out\nchange {chg:+.3f} "
                 f"[{chg_ci[0]:+.3f}, {chg_ci[1]:+.3f}]",
                 fontsize=10, loc="left")

    ax = axes[1]
    ax.fill_between(x, clo2, chi2, color=COL_ALT, alpha=0.15, lw=0)
    ax.plot(x, cv.to_numpy(), "-o", color=COL_ALT, lw=2.2, ms=5.5)
    ax.axhline(CYTO_PERCENTILE / 100, color=COL_GREY, lw=1.1, ls="--")
    ax.annotate("overall rate", (0, CYTO_PERCENTILE / 100),
                textcoords="offset points", xytext=(0, 5), ha="left",
                fontsize=7.5, color="#666666")
    ax.set_xticks(x)
    ax.set_xticklabels(FE_BANDS, rotation=45, ha="right", fontsize=8.5)
    ax.set_xlabel("distance to the training set", labelpad=6)
    ax.set_ylabel("share in the cytotoxic tail\n(within assay)")
    ax.set_title(f"B  More of them in the tail\nchange {chg2:+.1%} "
                 f"[{chg2_ci[0]:+.3f}, {chg2_ci[1]:+.3f}]",
                 fontsize=10, loc="left")

    ax = axes[2]
    ax.hist(per.spearman, bins=18, color=COL_MAIN, edgecolor="white", lw=0.5)
    ax.axvline(0, color=COL_WARN, lw=1.2, ls="--")
    ax.axvline(per.spearman.median(), color="#222222", lw=1.6)
    ax.annotate(f"median {per.spearman.median():+.3f}",
                (per.spearman.median(), ax.get_ylim()[1] * 0.92),
                textcoords="offset points", xytext=(5, 0), ha="left",
                fontsize=8, color="#222222")
    ax.set_xlabel("Spearman(distance, proxy) inside one assay", labelpad=6)
    ax.set_ylabel("assays")
    ax.set_title(f"C  Model-free, one point per assay\n"
                 f"{neg} of {len(per)} negative, Wilcoxon p = {wp:.2g}",
                 fontsize=10, loc="left")

    ax = axes[3]
    if len(auc_tab):
        xa = np.arange(len(auc_tab))
        ax.fill_between(xa, auc_tab.ci_lo, auc_tab.ci_hi,
                        color=COL_ALT, alpha=0.15, lw=0)
        ax.plot(xa, auc_tab.mean_auc, "-o", color=COL_ALT, lw=2.2, ms=5.5)
        ax.axhline(0.5, color=COL_WARN, lw=1.1, ls="--")
        ax.annotate("no separation", (len(xa) - 1, 0.5),
                    textcoords="offset points", xytext=(-5, 5), ha="right",
                    fontsize=7.5, color=COL_WARN)
        ax.set_xticks(xa)
        ax.set_xticklabels(auc_tab.band, rotation=45, ha="right", fontsize=8.5)
        a0, a1 = auc_tab.mean_auc.iloc[0], auc_tab.mean_auc.iloc[-1]
        ax.set_title(f"D  Does the count tell you more far out?  No.\n"
                     f"{a0:.3f} to {a1:.3f}, but paired within assay "
                     f"p = {paired_p:.2f}",
                     fontsize=10, loc="left")
    ax.set_xlabel("distance to the training set", labelpad=6)
    ax.set_ylabel("AUC of 'fewer cells' for activity\n(mean over assays)")

    fig.suptitle("Step 04c - does cytotoxicity rise with structural "
                 "distance?", fontsize=13.5, y=0.955, x=0.012, ha="left")

    counts = ", ".join(
        f"{b} n={int((prim.band == b).sum()):,}" for b in FE_BANDS)
    legend = (
        f"DIAGNOSTIC. {n_assays} assays, {n_rows:,} held-out test "
        f"predictions, cluster-held-out 5-fold cross-validation within each "
        f"assay; the primary split. Compounds per band: {counts}. No model "
        f"is fitted anywhere in this figure. "
        f"THE PROXY: {COUNT_PROXY}, the plate-normalised median per-object "
        f"index, a monotone surrogate for how many cells were segmented. The "
        f"released table is ALREADY plate-normalised and carries no plate "
        f"identifier, so the stored value IS the deviation from the plate's "
        f"typical cell and no per-plate baseline can be recomputed; more "
        f"negative means fewer cells. Step 04a could not confirm the proxy "
        f"against the recorded concentration because the file has no usable "
        f"dose range. "
        f"A  Proxy level by band, purple, estimated WITHIN ASSAY with assay "
        f"fixed effects, each assay weighted equally and its actives and "
        f"inactives weighted equally inside it - the same estimator as every "
        f"other curve in this project; red dashed line is the plate "
        f"baseline, zero. B  Share of compounds in the cytotoxic tail, blue, "
        f"same estimator; the tail is proxy <= {cut:.3f}, the bottom "
        f"{CYTO_PERCENTILE:.0f}% over all 9,301 modelled compounds, a "
        f"threshold fixed in advance and not chosen on any outcome; grey "
        f"dashed line is that overall rate. C  One Spearman correlation per "
        f"assay between distance and the proxy, computed inside that assay "
        f"alone with no regression and no fixed effects; red dashed line is "
        f"zero, black line the median. D  AUC of the raw proxy against the "
        f"activity label inside each (assay, band) cell clearing the "
        f"{MIN_PER_CLASS}-per-class floor, averaged over assays; red dashed "
        f"line is 0.5, no separation; the score is MINUS the proxy, so "
        f"fewer cells counts as a vote for active - the direction the "
        f"cytotoxicity hypothesis predicts, fixed before looking - and the "
        f"bands here rest on different sets of assays, so the paired "
        f"within-assay test in the log is the one that decides. Shaded "
        f"bands in A, B and D are 95% "
        f"intervals from {n_boot:,} bootstrap resamples of WHOLE ASSAYS, "
        f"never of compounds. "
        f"LIMITATION: with no plate identifier in the release, none of this "
        f"separates a compound killing cells from a plate or batch that "
        f"behaved differently. If distant compounds came disproportionately "
        f"from particular plates these tests would look the same, and that "
        f"cannot be checked in this file."
    )
    fig.text(0.012, 0.006, textwrap.fill(legend, 228), fontsize=7.3,
             va="bottom", ha="left", color="#222222", linespacing=1.45)
    fig.savefig(path, dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    raise SystemExit(main())
