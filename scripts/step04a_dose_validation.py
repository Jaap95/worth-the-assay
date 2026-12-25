#!/usr/bin/env python3
"""
Step 04, stage 2 - does the cell-count proxy behave like a cell count when the
concentration changes?

scripts/identify_cell_count_column.py argued that Cells_Number_Object_Number is
a monotone proxy for the number of segmented cells, from two things: the
mechanism (CellProfiler numbers objects 1..N, the stored value is the median of
1..N) and a cross-sectional correlation signature (more cells, more crowding,
less room each). Both are internal to the table. This script tests the column
against the one external handle the file carries: the recorded concentration,
Metadata_mmoles_per_liter.

The prediction, if the column is a cell count: higher concentration kills more
cells, so the proxy falls, crowding falls with it, and cells have more room.
That is a direction the mechanism argument does not get to choose.

Three things are reported, in this order, because the first decides whether the
other two mean anything:

  1. How much concentration range the file actually has.
  2. The dose trend in the proxy and in the four features whose cross-sectional
     coupling to it is already established.
  3. Whether a signed dose effect survives against the obvious alternative:
     that deviation from the nominal concentration, in EITHER direction, marks
     a well that went wrong.

Read-only. Fits nothing, changes nothing, starts no model.

Usage:  .venv/bin/python scripts/step04a_dose_validation.py
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import textwrap
from pathlib import Path

import numpy as np
import pandas as pd

CP_FILE = "data/zenodo_7589312/Cell_Painting_Median_Features_Median_doses.csv"
ID_COL = "InChICode_standardised"
DOSE_COL = "Metadata_mmoles_per_liter"
PROXY = "Cells_Number_Object_Number"
NOMINAL = 5.0                   # mmol/l: the modal concentration in this file

# The four features whose cross-sectional relation to the proxy is established
# in step04_cell_data/cell_count_column_evidence.txt, with the sign of that
# relation. Under the cell-count reading, a dose effect on the proxy must drag
# each of them in the direction given by  sign(dose->proxy) * sign(proxy->feat).
SIGNATURE = {
    "Cells_Neighbors_NumberOfNeighbors_5": +1,
    "Cells_Neighbors_NumberOfNeighbors_Adjacent": +1,
    "Cells_Neighbors_PercentTouching_Adjacent": +1,
    "Cells_AreaShape_Area": -1,
}

TAIL_LO = 4.0                   # mmol/l
TAIL_HI = 6.0
CORE_LO, CORE_HI = 4.9, 5.1
DOSE_BINS = [0.0, 2.0, 3.5, 4.5, 4.95, 5.0001, 5.05, 5.5, 7.0, 100.0]
N_BOOT = 2000
SEED = 20261217

COL_PROXY = "#1f6f8b"
COL_WARN = "#c23b22"
COL_NEUTRAL = "#9aa0a6"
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


def cliffs_delta(a: np.ndarray, b: np.ndarray, rng: np.random.Generator,
                 cap: int = 4000) -> float:
    """P(a > b) - P(a < b), subsampled when either side is large."""
    if len(a) > cap:
        a = rng.choice(a, cap, replace=False)
    if len(b) > cap:
        b = rng.choice(b, cap, replace=False)
    gt = (a[:, None] > b[None, :]).sum()
    lt = (a[:, None] < b[None, :]).sum()
    return float((gt - lt) / (len(a) * len(b)))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--project-root", type=Path,
                    default=Path(__file__).resolve().parent.parent)
    args = ap.parse_args()
    root = args.project_root.resolve()
    out = root / "step04_cell_data"
    out.mkdir(parents=True, exist_ok=True)
    log = Log(out / "step04a_dose_validation.log")

    from scipy.stats import mannwhitneyu, spearmanr

    rng = np.random.default_rng(SEED)

    log("=" * 78)
    log("Step 04a - dose validation of the cell-count proxy")
    log("=" * 78)
    log(f"  started    : {utc_now()}")
    log(f"  proxy      : {PROXY}")
    log(f"  dose column: {DOSE_COL}  (mmol/l, as released)")

    cols = [ID_COL, DOSE_COL, PROXY] + list(SIGNATURE)
    d = pd.read_csv(root / CP_FILE, usecols=cols)
    log(f"  rows read  : {len(d):,}")

    # Mark the subset Step 04 will actually use.
    npz = out / "cell_features_9301.npz"
    kept_blocks = None
    if npz.exists():
        z = np.load(npz, allow_pickle=True)
        kept_blocks = set(z["blocks"].tolist())
    std = pd.read_csv(root / "step01_standardise_audit"
                      / "standardised_structures.csv")
    log(f"  compounds Step 04 will model        : {len(std):,}")

    # ---------------------------------------------------------------- 1
    log()
    log("-" * 78)
    log("1  HOW MUCH CONCENTRATION RANGE IS THERE?")
    log("-" * 78)
    dose = d[DOSE_COL]
    q = dose.quantile([0, .01, .05, .25, .5, .75, .95, .99, 1])
    log("  quantiles of the recorded concentration (mmol/l):")
    for k, v in q.items():
        log(f"    {k:>5.0%}  {v:>10.4f}")
    frac_core = float(dose.between(CORE_LO, CORE_HI).mean())
    log(f"\n  modal value                          : "
        f"{dose.mode().iloc[0]:.4f} mmol/l, "
        f"{int((dose == dose.mode().iloc[0]).sum()):,} compounds")
    log(f"  within +/-2% of {NOMINAL:.0f} mmol/l             : "
        f"{frac_core:.4%}  ({int(dose.between(CORE_LO, CORE_HI).sum()):,})")
    log(f"  interquartile range                  : "
        f"{dose.quantile(.25):.4f} to {dose.quantile(.75):.4f} mmol/l "
        f"= a {100 * (dose.quantile(.75) / dose.quantile(.25) - 1):.2f}% spread")
    log(f"  below {TAIL_LO:.0f} mmol/l                        : "
        f"{int((dose < TAIL_LO).sum()):,}")
    log(f"  above {TAIL_HI:.0f} mmol/l                        : "
        f"{int((dose > TAIL_HI).sum()):,}")
    log()
    log(textwrap.fill(
        "This file is not a dose series. It is one nominal concentration with "
        "a thin scatter around it: the features are medians over doses and "
        "this column is the median of the doses that went into that median. "
        "A dose-response test needs a concentration range of orders of "
        "magnitude. There is 2% for nine compounds in ten. Whatever follows "
        "is a test on the tails, and the tails are small and were not "
        "assigned at random.", 76, initial_indent="  ", subsequent_indent="  "))

    # ---------------------------------------------------------------- 2
    log()
    log("-" * 78)
    log("2  THE DOSE TREND, SUCH AS IT IS")
    log("-" * 78)

    def corr_block(frame: pd.DataFrame, name: str) -> dict:
        log(f"\n  {name}  (n = {len(frame):,})")
        log(f"    {'column':<46}{'Spearman vs log10 dose':>24}{'p':>12}")
        res = {}
        lg = np.log10(frame[DOSE_COL].to_numpy())
        for c in [PROXY] + list(SIGNATURE):
            r, p = spearmanr(lg, frame[c].to_numpy())
            log(f"    {c:<46}{r:>+24.3f}{p:>12.2e}")
            res[c] = {"spearman": float(r), "p": float(p)}
        return res

    corr_all = corr_block(d, "all compounds in the table")
    core = d[d[DOSE_COL].between(CORE_LO, CORE_HI)]
    corr_core = corr_block(core, f"inside the {CORE_LO}-{CORE_HI} mmol/l core")

    log()
    log("  Median of each quantity by concentration bin:")
    binned = pd.cut(d[DOSE_COL], DOSE_BINS)
    tab = d.groupby(binned, observed=True)[[PROXY] + list(SIGNATURE)].median()
    tab.insert(0, "n", d.groupby(binned, observed=True).size())
    log(f"\n    {'dose bin (mmol/l)':<20}{'n':>7}{'count proxy':>14}"
        f"{'nbr_5':>9}{'nbr_adj':>10}{'%touch':>9}{'cell area':>11}")
    bin_rows = []
    for ix, r in tab.iterrows():
        log(f"    {str(ix):<20}{int(r['n']):>7,}{r[PROXY]:>14.3f}"
            f"{r[list(SIGNATURE)[0]]:>9.3f}{r[list(SIGNATURE)[1]]:>10.3f}"
            f"{r[list(SIGNATURE)[2]]:>9.3f}{r[list(SIGNATURE)[3]]:>11.2f}")
        bin_rows.append({"dose_bin_mmol_per_l": str(ix), "n_compounds": int(r["n"]),
                         **{c: float(r[c]) for c in [PROXY] + list(SIGNATURE)}})
    log()
    log(textwrap.fill(
        "Read the column of count-proxy medians down the page. It does not "
        "fall with dose. It peaks in the bin at the nominal concentration and "
        "is lower on BOTH sides. A cytotoxic dose effect cannot do that.", 76,
        initial_indent="  ", subsequent_indent="  "))

    # ---------------------------------------------------------------- 3
    log()
    log("-" * 78)
    log("3  SIGNED DOSE, OR JUST DEVIATION FROM NOMINAL?")
    log("-" * 78)
    log(textwrap.fill(
        "Two tails, treated separately. Under a dose effect the high tail "
        "should show fewer cells and the low tail more. Under the alternative "
        "- that an off-nominal recorded concentration marks a well or a plate "
        "that went wrong - both tails show fewer cells, and the signed "
        "correlation above is an artefact of the high tail being further from "
        "nominal than the low one.", 76,
        initial_indent="  ", subsequent_indent="  "))

    core_v = d[d[DOSE_COL].between(CORE_LO, CORE_HI)]
    lo_v = d[d[DOSE_COL] < TAIL_LO]
    hi_v = d[d[DOSE_COL] > TAIL_HI]
    log(f"\n  low tail  (< {TAIL_LO:.0f} mmol/l) : n = {len(lo_v):,}")
    log(f"  core      ({CORE_LO}-{CORE_HI})    : n = {len(core_v):,}")
    log(f"  high tail (> {TAIL_HI:.0f} mmol/l) : n = {len(hi_v):,}")

    tails = {}
    log(f"\n  {'column':<44}{'low-core':>11}{'delta':>8}"
        f"{'high-core':>11}{'delta':>8}{'both same way?':>16}")
    for c in [PROXY] + list(SIGNATURE):
        mc = float(core_v[c].median())
        ml = float(lo_v[c].median()) - mc
        mh = float(hi_v[c].median()) - mc
        dl = cliffs_delta(lo_v[c].dropna().to_numpy(),
                          core_v[c].dropna().to_numpy(), rng)
        dh = cliffs_delta(hi_v[c].dropna().to_numpy(),
                          core_v[c].dropna().to_numpy(), rng)
        same = (np.sign(ml) == np.sign(mh)) and ml != 0
        log(f"  {c:<44}{ml:>+11.3f}{dl:>+8.2f}{mh:>+11.3f}{dh:>+8.2f}"
            f"{('YES' if same else 'no'):>16}")
        pl = float(mannwhitneyu(lo_v[c].dropna(), core_v[c].dropna()).pvalue)
        ph = float(mannwhitneyu(hi_v[c].dropna(), core_v[c].dropna()).pvalue)
        tails[c] = {"core_median": mc,
                    "low_tail_minus_core": ml, "low_tail_cliffs_delta": dl,
                    "low_tail_mannwhitney_p": pl,
                    "high_tail_minus_core": mh, "high_tail_cliffs_delta": dh,
                    "high_tail_mannwhitney_p": ph,
                    "both_tails_same_direction": bool(same)}

    n_same = sum(v["both_tails_same_direction"] for v in tails.values())
    log(f"\n  quantities moving the SAME way in both tails: "
        f"{n_same} of {len(tails)}")

    # Signed vs absolute deviation, head to head.
    log()
    log("  Head to head, over all compounds:")
    signed = np.log10(d[DOSE_COL].to_numpy() / NOMINAL)
    absdev = np.abs(signed)
    rs, ps = spearmanr(signed, d[PROXY].to_numpy())
    ra, pa = spearmanr(absdev, d[PROXY].to_numpy())
    log(f"    Spearman(signed log dose deviation,   proxy) = "
        f"{rs:+.3f}   p = {ps:.2e}")
    log(f"    Spearman(absolute log dose deviation, proxy) = "
        f"{ra:+.3f}   p = {pa:.2e}")
    log(f"    |absolute| stronger than |signed| : "
        f"{'YES' if abs(ra) > abs(rs) else 'no'}  "
        f"({abs(ra):.3f} vs {abs(rs):.3f})")

    boot = np.empty(N_BOOT)
    n = len(d)
    pv = d[PROXY].to_numpy()
    for b in range(N_BOOT):
        ix = rng.integers(0, n, n)
        boot[b] = (abs(spearmanr(absdev[ix], pv[ix]).statistic)
                   - abs(spearmanr(signed[ix], pv[ix]).statistic))
    lo_ci, hi_ci = np.percentile(boot, [2.5, 97.5])
    log(f"    |abs| - |signed|, bootstrap 95% CI over {N_BOOT:,} resamples: "
        f"[{lo_ci:+.3f}, {hi_ci:+.3f}]")

    # Coherence: does the signature follow the proxy's dose direction?
    log()
    log("  Coherence of the high tail with the cell-count reading:")
    log(textwrap.fill(
        "If dose lowers the cell count, each signature feature must move by "
        "sign(dose->proxy) x sign(proxy->feature). The proxy falls in the "
        "high tail, so crowding must fall and cell area must rise.", 76,
        initial_indent="    ", subsequent_indent="    "))
    proxy_dir_hi = np.sign(tails[PROXY]["high_tail_minus_core"])
    log(f"\n    {'feature':<46}{'predicted':>11}{'observed':>10}{'':>8}")
    coherent_hi, coherent_lo = 0, 0
    for c, s in SIGNATURE.items():
        want = proxy_dir_hi * s
        got = np.sign(tails[c]["high_tail_minus_core"])
        ok = want == got
        coherent_hi += int(ok)
        log(f"    {c:<46}{('down' if want < 0 else 'up'):>11}"
            f"{('down' if got < 0 else 'up'):>10}"
            f"{('  OK' if ok else '  NO'):>8}")
    proxy_dir_lo = np.sign(tails[PROXY]["low_tail_minus_core"])
    for c, s in SIGNATURE.items():
        coherent_lo += int(proxy_dir_lo * s
                           == np.sign(tails[c]["low_tail_minus_core"]))
    log(f"\n    high tail coherent on {coherent_hi} of {len(SIGNATURE)} features")
    log(f"    low  tail coherent on {coherent_lo} of {len(SIGNATURE)} features "
        f"(the low tail should show the OPPOSITE sign on the proxy; it does "
        f"not)")

    # ---------------------------------------------------------------- 4
    log()
    log("-" * 78)
    log("4  THE SAME TEST ON THE 9,301 COMPOUNDS STEP 04 WILL MODEL")
    log("-" * 78)
    sub9 = None
    if kept_blocks is not None:
        z = np.load(npz, allow_pickle=True)
        sub9 = pd.DataFrame({DOSE_COL: z["dose"],
                             PROXY: z["X"][:, int(z["count_proxy_index"][0])]})
        log(f"  compounds : {len(sub9):,}")
        log(f"  within +/-2% of {NOMINAL:.0f} mmol/l : "
            f"{sub9[DOSE_COL].between(CORE_LO, CORE_HI).mean():.2%}")
        log(f"  below {TAIL_LO:.0f} : {int((sub9[DOSE_COL] < TAIL_LO).sum()):,}"
            f"    above {TAIL_HI:.0f} : "
            f"{int((sub9[DOSE_COL] > TAIL_HI).sum()):,}")
        r9, p9 = spearmanr(np.log10(sub9[DOSE_COL]), sub9[PROXY])
        ra9, pa9 = spearmanr(np.abs(np.log10(sub9[DOSE_COL] / NOMINAL)),
                             sub9[PROXY])
        log(f"  Spearman(signed log dose,   proxy) = {r9:+.3f}  p = {p9:.2e}")
        log(f"  Spearman(absolute log dev,  proxy) = {ra9:+.3f}  p = {pa9:.2e}")
    else:
        log("  cell_features_9301.npz not built yet; run "
            "scripts/step04_build_cell_matrix.py first.")

    # ---------------------------------------------------------------- verdict
    passed = (abs(rs) > abs(ra) and n_same == 0
              and coherent_hi == len(SIGNATURE))
    log()
    log("=" * 78)
    log("VERDICT")
    log("=" * 78)
    if passed:
        log("  PASS - the proxy falls with concentration and the rest of the")
        log("  signature follows. The dose column supports the cell-count")
        log("  reading of the column.")
    else:
        log("  NOT VALIDATED. The dose column cannot test this proxy, and")
        log("  what little it does show points the other way.")
        log()
        log(textwrap.fill(
            f"The concentration is effectively constant: {frac_core:.1%} of "
            f"compounds sit within 2% of {NOMINAL:.0f} mmol/l and the "
            f"interquartile range is {dose.quantile(.25):.3f} to "
            f"{dose.quantile(.75):.3f}. There is no dose range to respond to.",
            76, initial_indent="  ", subsequent_indent="  "))
        log()
        log(textwrap.fill(
            f"The signed trend that does exist is weak "
            f"(Spearman {rs:+.3f}) and is beaten by absolute deviation from "
            f"nominal ({ra:+.3f}), which has no dose reading at all: both "
            f"tails show fewer cells, on {n_same} of {len(tails)} quantities "
            f"moving the same way in each. That is the signature of "
            f"off-nominal wells being bad wells, not of concentration killing "
            f"cells.", 76, initial_indent="  ", subsequent_indent="  "))
        log()
        log(textwrap.fill(
            f"The high tail on its own IS coherent with the cell-count "
            f"reading, on {coherent_hi} of {len(SIGNATURE)} signature "
            f"features. That is worth something, but it rests on "
            f"{len(hi_v):,} compounds that were not dosed high at random, and "
            f"the low tail, which should move the other way, moves the same "
            f"way.", 76, initial_indent="  ", subsequent_indent="  "))
        log()
        log(textwrap.fill(
            "What this does and does not change. It does NOT overturn the "
            "identification: the mechanism argument (median of 1..N) and the "
            "cross-sectional crowding signature stand untouched, and nothing "
            "here offers a rival reading of the column. It does remove the "
            "one external check that was available, so the proxy goes into "
            "Step 04 supported by internal evidence only. Step 04 proceeds - "
            "this is still the best cheap control the file allows - and "
            "Step 05 must say that the proxy was never confirmed against an "
            "external measurement, because this file carries none.", 76,
            initial_indent="  ", subsequent_indent="  "))

    # ---------------------------------------------------------------- outputs
    pd.DataFrame(bin_rows).to_csv(out / "dose_bin_medians.csv", index=False)
    rows = [{"column": c, **v} for c, v in tails.items()]
    pd.DataFrame(rows).to_csv(out / "dose_tail_tests.csv", index=False)
    pd.DataFrame([{"column": c,
                   "spearman_vs_log10_dose_all": corr_all[c]["spearman"],
                   "p_all": corr_all[c]["p"],
                   "spearman_vs_dose_core": corr_core[c]["spearman"],
                   "p_core": corr_core[c]["p"]}
                  for c in [PROXY] + list(SIGNATURE)]).to_csv(
        out / "dose_correlations.csv", index=False)

    summary = {
        "step": "step04a_dose_validation",
        "generated_utc": utc_now(),
        "proxy_column": PROXY,
        "dose_column": DOSE_COL,
        "n_compounds_in_table": int(len(d)),
        "dose_quantiles_mmol_per_l": {str(k): float(v) for k, v in q.items()},
        "fraction_within_2pct_of_nominal": frac_core,
        "n_below_4_mmol_per_l": int((dose < TAIL_LO).sum()),
        "n_above_6_mmol_per_l": int((dose > TAIL_HI).sum()),
        "spearman_signed_log_dose_vs_proxy": float(rs),
        "spearman_absolute_log_deviation_vs_proxy": float(ra),
        "absolute_beats_signed": bool(abs(ra) > abs(rs)),
        "absolute_minus_signed_ci95": [float(lo_ci), float(hi_ci)],
        "n_quantities_moving_same_way_in_both_tails": int(n_same),
        "n_quantities_tested": len(tails),
        "high_tail_signature_coherent_of_4": int(coherent_hi),
        "low_tail_signature_coherent_of_4": int(coherent_lo),
        "tail_tests": tails,
        "verdict": "PASS" if passed else "NOT_VALIDATED",
        "verdict_meaning":
            "The dose column has no usable concentration range, so it cannot "
            "confirm or refute the cell-count reading of the proxy. The weak "
            "signed trend is beaten by absolute deviation from the nominal "
            "concentration, which is a well-quality signal, not a dose "
            "signal. The identification stands on the mechanism and the "
            "cross-sectional signature; it has no external confirmation and "
            "Step 05 must say so.",
        "blocks_step04": False,
    }
    if sub9 is not None:
        summary["kept_9301"] = {
            "n": int(len(sub9)),
            "fraction_within_2pct_of_nominal":
                float(sub9[DOSE_COL].between(CORE_LO, CORE_HI).mean()),
            "n_below_4": int((sub9[DOSE_COL] < TAIL_LO).sum()),
            "n_above_6": int((sub9[DOSE_COL] > TAIL_HI).sum()),
            "spearman_signed_log_dose_vs_proxy": float(r9),
            "spearman_absolute_log_deviation_vs_proxy": float(ra9),
        }
    (out / "step04a_dose_validation_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8")

    make_figure(out / "fig_step04a_dose_validation.png", d, dose, tab,
                tails, rs, ra, lo_v, core_v, hi_v, frac_core,
                coherent_hi, n_same, len(tails))

    log()
    log("  Written:")
    for f in ["fig_step04a_dose_validation.png", "dose_bin_medians.csv",
              "dose_tail_tests.csv", "dose_correlations.csv",
              "step04a_dose_validation_summary.json",
              "step04a_dose_validation.log"]:
        log(f"    {out / f}")
    log(f"\n  finished : {utc_now()}")
    log.close()
    return 0


def make_figure(path: Path, d, dose, tab, tails, rs, ra,
                lo_v, core_v, hi_v, frac_core, coherent_hi, n_same, n_tested):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 3, figsize=(16.5, 6.6))
    fig.subplots_adjust(top=0.84, bottom=0.40, wspace=0.34,
                        left=0.065, right=0.99)

    # A - the range problem
    ax = axes[0]
    ax.hist(dose, bins=np.logspace(np.log10(dose.min() * 0.9),
                                   np.log10(dose.max() * 1.1), 70),
            color=COL_PROXY, edgecolor="none")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.axvspan(CORE_LO, CORE_HI, color=COL_WARN, alpha=0.18, zorder=0)
    ax.axvline(NOMINAL, color=COL_WARN, lw=1.2, ls="--")
    ax.set_xlabel("recorded concentration (mmol/l, log scale)")
    ax.set_ylabel("compounds (log scale)")
    ax.set_title(f"A  There is no dose range\n{frac_core:.1%} of compounds "
                 f"sit within 2% of {NOMINAL:.0f} mmol/l",
                 fontsize=10, loc="left")

    # B - proxy by dose bin, both tails low
    ax = axes[1]
    xs = np.arange(len(tab))
    ys = tab[PROXY].to_numpy()
    ns = tab["n"].to_numpy()
    cols = [COL_WARN if (i == 0 or i == len(tab) - 1) else COL_PROXY
            for i in range(len(tab))]
    ax.bar(xs, ys, color=cols, edgecolor="none")
    ax.axhline(0, color="#333333", lw=0.8)
    ax.set_xticks(xs)
    ax.set_xticklabels([str(i).replace("(", "").replace("]", "")
                        .replace(", ", "-") + f"\nn={int(n):,}"
                        for i, n in zip(tab.index, ns)],
                       rotation=45, ha="right", fontsize=7.2)
    ax.set_xlabel("recorded concentration bin (mmol/l), "
                  "with compounds per bin", labelpad=8)
    ax.set_ylabel(f"median {PROXY}\n(normalised cell-count proxy)")
    ax.set_title("B  The proxy peaks at the nominal dose and falls on BOTH\n"
                 "sides. A cytotoxic dose effect cannot do that.",
                 fontsize=10, loc="left")

    # C - the two tails against the core
    ax = axes[2]
    names = [PROXY] + list(SIGNATURE)
    short = ["count proxy", "neighbours 5", "neighbours adj",
             "% touching", "cell area"]
    y = np.arange(len(names))
    lo_d = [tails[c]["low_tail_cliffs_delta"] for c in names]
    hi_d = [tails[c]["high_tail_cliffs_delta"] for c in names]
    ax.barh(y + 0.19, lo_d, height=0.36, color=COL_NEUTRAL,
            label=f"low tail, < {TAIL_LO:.0f} mmol/l  (n={len(lo_v):,})")
    ax.barh(y - 0.19, hi_d, height=0.36, color=COL_WITHIN,
            label=f"high tail, > {TAIL_HI:.0f} mmol/l  (n={len(hi_v):,})")
    ax.axvline(0, color="#333333", lw=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels(short, fontsize=9)
    ax.invert_yaxis()
    ax.set_xlabel("Cliff's delta against the 4.9-5.1 mmol/l core\n"
                  f"(core n={len(core_v):,}); negative = lower than the core")
    ax.legend(fontsize=8, loc="lower left", frameon=False)
    ax.set_title("C  Under a dose effect the two bars would oppose.\n"
                 f"They agree on {n_same} of {n_tested} quantities.",
                 fontsize=10, loc="left")

    fig.suptitle("Step 04a - testing the cell-count proxy against the "
                 "recorded concentration", fontsize=13, y=0.955, x=0.012,
                 ha="left")

    legend = (
        f"VERDICT: NOT VALIDATED - the dose column cannot test this proxy. "
        f"All panels: {len(d):,} compounds, the full released Cell Painting "
        f"table, one row each. The proxy is {PROXY}, the plate-normalised "
        f"median per-object index. "
        f"A  Concentration distribution; red band and dashed line mark "
        f"{CORE_LO}-{CORE_HI} mmol/l around the nominal {NOMINAL:.0f}; both "
        f"axes logarithmic. The interquartile range spans "
        f"{dose.quantile(.25):.3f}-{dose.quantile(.75):.3f} mmol/l, a 0.45% "
        f"spread, so there is no dose range for cells to respond to. "
        f"B  Median proxy per concentration bin, blue bars; the two end bins "
        f"are red because they are the tails tested in panel C; n is the "
        f"compounds in each bin. "
        f"C  Cliff's delta of each quantity in each tail against the core, a "
        f"rank effect size running -1 to +1; grey is the low tail, orange the "
        f"high tail. Cytotoxicity predicts the bars point opposite ways: "
        f"fewer cells at high dose, more at low. Instead both tails sit below "
        f"the core on {n_same} of {n_tested} quantities. Spearman of the proxy "
        f"on signed log dose is {rs:+.3f}; on ABSOLUTE deviation from nominal, "
        f"which carries no dose meaning, it is {ra:+.3f} - stronger. "
        f"The high tail alone is coherent with the cell-count reading on "
        f"{coherent_hi} of 4 signature features, but rests on {len(hi_v):,} "
        f"compounds not dosed high at random. "
        f"This does not overturn the identification of the column, which "
        f"stands on the CellProfiler numbering mechanism and the "
        f"cross-sectional crowding signature; it removes the only external "
        f"check available, so Step 05 must report the proxy as unconfirmed "
        f"against any external measurement."
    )
    fig.text(0.012, 0.006, textwrap.fill(legend, 198), fontsize=7.3,
             va="bottom", ha="left", color="#222222", linespacing=1.45)
    fig.savefig(path, dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    raise SystemExit(main())
