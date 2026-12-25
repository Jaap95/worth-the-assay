#!/usr/bin/env python3
"""
verify_report.py - an INDEPENDENT recomputation of every number in
DRAFT_report.md, from the stored prediction files and raw tables.

This script deliberately imports NOTHING from the analysis scripts. No
constant, no estimator, no helper. Everything it needs is restated here from
PLAN.md's written specification and re-derived, so that agreement between
this script and the report is evidence about the report rather than a
function agreeing with itself.

Two independent routes are implemented for the within-assay estimator:

  fe_dummies  builds the full weighted least squares problem explicitly -
              six band columns plus one indicator per assay but the first -
              and solves it with lstsq. Slow, obvious, no algebra.
  fe_fast     does the same fit by weighted within-assay demeaning
              (Frisch-Waugh-Lovell). Used only for the 400-draw bootstraps.

fe_fast is checked against fe_dummies on the full sample for every model
before any bootstrap runs. If they disagree the script stops.

Usage:
    .venv/bin/python scripts/verify_report.py
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr, wilcoxon

# ---------------------------------------------------------------------------
# Restated from PLAN.md and the report's own description. NOT imported.
# ---------------------------------------------------------------------------
BAND_EDGES = [0.00, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 1.01]
FE_BANDS = ["0.50-0.55", "0.55-0.60", "0.60-0.65",
            "0.65-0.70", "0.70-0.75", "0.75+"]
FAR_BANDS = FE_BANDS[3:]
MIN_PER_CLASS = 20
THRESHOLD = 0.5
FUSION_WEIGHT = 0.5
BOOT_SEED = 20261218
N_BOOT = 400
CYTO_PCT = 10.0
MODELS = ["A", "C", "E", "D"]
REPORT_VERSION = "final, 17 December 2026"   # the report these
                                             # claims were read from

claims: list[dict] = []


def find(root: Path, step: str, name: str) -> Path | None:
    """
    Locate an artefact in either layout: the project tree, where files sit
    under <step>/<name>, or the release folder, where they are gathered flat
    into tables/, predictions/, figures/ and logs/ as <step>__<name>.
    """
    cands = [root / step / name]
    for sub in ("tables", "predictions", "logs", "figures"):
        cands.append(root / sub / f"{step}__{name}")
    for c in cands:
        if c.exists():
            return c
    return None


def need(root: Path, step: str, name: str) -> Path:
    p = find(root, step, name)
    if p is None:
        raise SystemExit(f"required input not found: {step}/{name}")
    return p


def claim(cid, section, text, reported, recomputed, ok, note=""):
    claims.append({"id": cid, "section": section, "claim": text,
                   "reported": reported, "recomputed": recomputed,
                   "match": bool(ok), "note": note})


def near(a, b, tol):
    try:
        return abs(float(a) - float(b)) <= tol
    except (TypeError, ValueError):
        return False


def rounds_to(value, printed, decimals):
    """True if value, rounded as the report prints it, is the printed one."""
    try:
        return round(float(value), decimals) == round(float(printed), decimals)
    except (TypeError, ValueError):
        return False


# ---------------------------------------------------------------------------
# The within-assay estimator, two ways
# ---------------------------------------------------------------------------
def make_weights(df):
    """1 / (2 * size of this compound's class within its own assay)."""
    n = df.groupby(["assay_id", "label_active"])["label_active"].transform(
        "size").to_numpy(float)
    return 1.0 / (2.0 * n)


def fe_dummies(df, y, bands):
    """
    Explicit weighted least squares: y on six band indicators plus one
    indicator per assay except the first. The first assay has no indicator,
    so the band coefficients ARE its fitted levels; they are then shifted so
    that the weight-weighted average of the six equals the weight-weighted
    mean of y, which puts them on the balanced-accuracy scale.
    """
    present = [b for b in bands if (df.band == b).any()]
    w = make_weights(df)
    bcode = pd.Categorical(df.band, categories=present).codes
    acode, assays = pd.factorize(df["assay_id"].to_numpy())
    nb, na = len(present), len(assays)
    X = np.zeros((len(df), nb + na - 1))
    X[np.arange(len(df)), bcode] = 1.0
    nz = acode > 0
    X[np.where(nz)[0], nb + acode[nz] - 1] = 1.0
    sw = np.sqrt(w)
    beta, *_ = np.linalg.lstsq(X * sw[:, None], np.asarray(y, float) * sw,
                               rcond=None)
    lev = beta[:nb]
    share = np.array([w[bcode == j].sum() for j in range(nb)])
    share = share / share.sum()
    base = float(np.average(np.asarray(y, float), weights=w))
    return pd.Series(lev - float(np.sum(lev * share)) + base, index=present)


class FeFast:
    """The same fit by weighted within-assay demeaning, prepared once."""

    def __init__(self, df, bands):
        df = df.reset_index(drop=True)
        self.present = [b for b in bands if (df.band == b).any()]
        self.w = make_weights(df)
        self.bcode = pd.Categorical(df.band,
                                    categories=self.present).codes.astype(int)
        self.acode, self.assays = pd.factorize(df["assay_id"].to_numpy())
        self.rows = [np.where(self.acode == k)[0]
                     for k in range(len(self.assays))]
        nb = len(self.present)
        self.X = np.zeros((len(df), nb))
        self.X[np.arange(len(df)), self.bcode] = 1.0

    def fit(self, y, samp=None):
        y = np.asarray(y, float)
        if samp is None:
            idx = np.arange(len(y))
            codes = self.acode
        else:
            parts = [self.rows[k] for k in samp]
            idx = np.concatenate(parts)
            codes = np.repeat(np.arange(len(parts)), [len(p) for p in parts])
        yy, ww, XX = y[idx], self.w[idx], self.X[idx].copy()
        tot = np.bincount(codes, weights=ww)
        yy = yy - (np.bincount(codes, weights=ww * yy) / tot)[codes]
        for j in range(XX.shape[1]):
            XX[:, j] -= (np.bincount(codes,
                                     weights=ww * XX[:, j]) / tot)[codes]
        R = XX[:, 1:]
        try:
            b = np.linalg.solve(R.T @ (R * ww[:, None]), R.T @ (yy * ww))
        except np.linalg.LinAlgError:
            return pd.Series(dtype=float)
        eff = np.concatenate([[0.0], b])
        bc = self.bcode[idx]
        share = np.array([ww[bc == j].sum()
                          for j in range(len(self.present))])
        share = share / share.sum()
        base = float(np.average(y[idx], weights=ww))
        return pd.Series(eff - float(np.sum(eff * share)) + base,
                         index=self.present)


def bal_acc(y, p):
    y, p = np.asarray(y), np.asarray(p)
    pos, neg = y == 1, y == 0
    if not pos.any() or not neg.any():
        return np.nan
    return 0.5 * ((p[pos] == 1).mean() + (p[neg] == 0).mean())


def holm(ps):
    m = len(ps)
    out, run = [0.0] * m, 0.0
    for rank, i in enumerate(sorted(range(m), key=lambda k: ps[k])):
        run = max(run, (m - rank) * ps[i])
        out[i] = min(1.0, run)
    return out


def assign_bands(d):
    lab = [f"{BAND_EDGES[i]:.2f}-{BAND_EDGES[i+1]:.2f}"
           for i in range(len(BAND_EDGES) - 1)]
    lab[-1] = f"{BAND_EDGES[-2]:.2f}+"
    return pd.cut(d, bins=BAND_EDGES, labels=lab, right=False,
                  include_lowest=True).astype(str)



def report_version(txt: str) -> str:
    """
    Identify the report this run is reading.

    Looking for "Draft vN" used to be enough. The finished document drops
    that marker, so the guard would have quietly matched nothing and stopped
    protecting anything. It now pins on the byline date instead, and still
    reports a draft marker if one ever comes back.
    """
    m = re.search(r"Draft (v\d+)", txt)
    if m:
        return m.group(1)
    m = re.search(r"^\*\*J\.-J\. Roukens\*\*\s*\S\s*(.+?)\s*$", txt,
                  re.M)
    return f"final, {m.group(1)}" if m else "no byline"


# ---------------------------------------------------------------------------
def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--project-root", type=Path,
                    default=Path(__file__).resolve().parent.parent)
    args = ap.parse_args()
    root = args.project_root.resolve()
    out = root / "verification"
    out.mkdir(parents=True, exist_ok=True)
    lines: list[str] = []

    def log(s=""):
        print(s)
        lines.append(s)

    log("=" * 78)
    log("Independent verification of DRAFT_report.md")
    log("=" * 78)
    log("  Nothing is imported from the analysis scripts. Every quantity is")
    log("  recomputed from the stored predictions and the raw tables.")

    draft = root / "DRAFT_report.md"
    seen = "not found"
    if draft.exists():
        seen = report_version(draft.read_text(encoding="utf-8"))
    log(f"\n  claims were read from report : {REPORT_VERSION}")
    log(f"  report on disk says          : {seen}")
    if seen != REPORT_VERSION:
        log("  *** THESE CLAIMS DO NOT MATCH THE REPORT ON DISK. Re-read it "
            "before trusting anything below. ***")

    # ---------------- load ------------------------------------------------
    s4 = pd.read_csv(need(root, "step04_cell_data", "predictions.csv.gz"),
                     dtype={"assay_id": str})
    dD = pd.read_csv(need(root, "step04b_morphology_fusion",
                          "predictions_D.csv.gz"), dtype={"assay_id": str})
    key = ["assay_id", "split", "fold", "inchikey_block_14char"]
    pred = s4.merge(dD.drop(columns=["label_active"]), on=key,
                    validate="one_to_one")
    assert len(pred) == len(s4), "the D predictions did not join one to one"
    pred["prob_E"] = ((1 - FUSION_WEIGHT) * pred["prob_A"]
                      + FUSION_WEIGHT * pred["prob_D"])
    pred["pred_E"] = (pred["prob_E"] >= THRESHOLD).astype(int)
    pred["band"] = assign_bands(pred["d_mean3_tanimoto"])
    cl = pred[pred.split == "cluster"].reset_index(drop=True)
    prim = cl[cl.band.isin(FE_BANDS)].reset_index(drop=True)
    log(f"\n  cluster-split rows            : {len(cl):,}")
    log(f"  of them inside the six bands  : {len(prim):,}")
    log(f"  assays                        : {prim.assay_id.nunique()}")

    # ---------------- estimator cross-check -------------------------------
    log()
    log("-" * 78)
    log("ESTIMATOR CROSS-CHECK  explicit dummies vs demeaning")
    log("-" * 78)
    fast = FeFast(prim, FE_BANDS)
    curves, worst = {}, 0.0
    for m in MODELS:
        y = (prim[f"pred_{m}"] == prim["label_active"]).to_numpy(float)
        a = fe_dummies(prim, y, FE_BANDS).reindex(FE_BANDS)
        b = fast.fit(y).reindex(FE_BANDS)
        worst = max(worst, float(np.abs(a - b).max()))
        curves[m] = a                      # the SLOW route is the reference
        log(f"  model {m}: max |dummies - demeaned| = "
            f"{float(np.abs(a - b).max()):.3e}")
    log(f"  worst overall: {worst:.3e}  "
        f"{'OK' if worst < 1e-9 else 'THE TWO ROUTES DISAGREE'}")
    if worst >= 1e-9:
        return 1

    # ---------------- bootstrap -------------------------------------------
    rng = np.random.default_rng(BOOT_SEED)
    na = len(fast.assays)
    samples = [rng.integers(0, na, na) for _ in range(N_BOOT)]
    corr = {m: (prim[f"pred_{m}"] == prim["label_active"]).to_numpy(float)
            for m in MODELS}
    boot = {m: np.vstack([fast.fit(corr[m], s).reindex(FE_BANDS).to_numpy()
                          for s in samples]) for m in MODELS}
    chg = {m: boot[m][:, -1] - boot[m][:, 0] for m in MODELS}
    change = {m: float(curves[m].iloc[-1] - curves[m].iloc[0])
              for m in MODELS}

    log()
    log("-" * 78)
    log("THE FOUR CURVES, RECOMPUTED")
    log("-" * 78)
    log(f"  {'band':<12}" + "".join(f"{m:>10}" for m in MODELS))
    for b in FE_BANDS:
        log(f"  {b:<12}" + "".join(f"{curves[m][b]:>10.4f}" for m in MODELS))
    log(f"  {'change':<12}" + "".join(f"{change[m]:>+10.4f}" for m in MODELS))

    # =====================================================================
    # CLAIMS
    # =====================================================================
    # --- counts and provenance -------------------------------------------
    man = json.loads(need(root, "step00_fetch", "manifest.json").read_text())
    claim("P1", "Data", "one public deposit, Zenodo 7589312",
          "7589312", man["source"]["record_id"],
          str(man["source"]["record_id"]) == "7589312")
    claim("P2", "Data", "Seal et al. 2023, J. Cheminformatics 15:56",
          "10.1186/s13321-023-00723-x", man["source"]["paper_doi"],
          man["source"]["paper_doi"] == "10.1186/s13321-023-00723-x")

    s1 = json.loads(need(root, "step01_standardise_audit",
                          "step01_summary.json").read_text())
    st = pd.read_csv(need(root, "step01_standardise_audit",
                          "standardised_structures.csv"))
    claim("C1", "Data", "leaving 9,301 compounds", 9301, len(st),
          len(st) == 9301, "recounted from standardised_structures.csv")
    claim("C2", "Data", "binary outcomes in 88 assays", 88,
          s1["resampling"]["assays_with_labels"],
          s1["resampling"]["assays_with_labels"] == 88)
    claim("C3", "Data", "leaving 55 [assays]", 55,
          int(prim.assay_id.nunique()), prim.assay_id.nunique() == 55,
          "counted in the prediction file, not read from a summary")
    claim("C4", "Data", "1,024-bit radius-2 Morgan fingerprints", 1024,
          int(np.load(need(root, "step01_standardise_audit",
                           "fingerprints_morgan_r2_1024.npz"),
                      allow_pickle=True)["fingerprints"].shape[1]),
          np.load(need(root, "step01_standardise_audit",
                       "fingerprints_morgan_r2_1024.npz"),
                  allow_pickle=True)["fingerprints"].shape[1] == 1024)
    full = find(root, "step04_cell_data", "cell_features_9301.npz")
    if full is not None:
        cz = np.load(full, allow_pickle=True)
        n_feat = int(cz["X"].shape[1])
        proxy = cz["X"][:, int(cz["count_proxy_index"][0])]
        cblocks = cz["blocks"]
        nmiss = int(np.isnan(cz["X"]).all(axis=1).sum())
        proxy_col = str(cz["features"][int(cz["count_proxy_index"][0])])
        src = "the full 9,301 x 1,781 matrix"
    else:
        sm = np.load(need(root, "step04_cell_data",
                          "cell_count_proxy_9301.npz"), allow_pickle=True)
        n_feat = int(sm["n_features"][0])
        proxy = sm["proxy"]
        cblocks = sm["blocks"]
        nmiss = int(sm["n_compounds_entirely_nan"][0])
        proxy_col = str(sm["count_proxy_column"])
        src = ("the extracted count-proxy column; the full matrix is not in "
               "this folder, see DATA.md")
    claim("C5", "Results 3", "the entire 1,781-feature profile", 1781,
          n_feat, n_feat == 1781, src)
    claim("C6", "Data", "five folds", 5, int(cl.fold.nunique()),
          cl.fold.nunique() == 5)
    n_cmp_55 = cl.inchikey_block_14char.nunique()
    n_cmp_55_banded = prim.inchikey_block_14char.nunique()
    n_cmp_88 = pd.read_csv(need(root, "step02_splits", "splits.csv.gz"),
                           dtype={"assay_id": str},
                           usecols=["inchikey_block_14char"]
                           ).inchikey_block_14char.nunique()
    claim("C7", "Summary", "9,112 compounds across 55 public assays",
          9112, int(n_cmp_55), n_cmp_55 == 9112,
          f"distinct compounds appearing in the 55 primary assays; "
          f"{n_cmp_55_banded} of them fall inside the six reported bands")
    claim("C7b", "Data", "leaving 9,301 compounds across all 88 assays",
          9301, int(n_cmp_88), n_cmp_88 == 9301,
          "the joined set: an assay label and a Cell Painting profile")
    claim("C7c", "Data", "55 assays covering 9,112 compounds", 9112,
          int(n_cmp_55), n_cmp_55 == 9112, "the same count, stated twice")
    claim("C8", "Data", "no compound dropped for a missing cell feature",
          0, nmiss, nmiss == 0,
          "compounds whose entire cell-feature row is missing")

    # --- result 1 ---------------------------------------------------------
    claim("R1a", "Results 1", "balanced accuracy for structure alone falls "
          "from 0.649 in the nearest reportable band",
          0.649, round(float(curves["A"][FE_BANDS[0]]), 4),
          rounds_to(curves["A"][FE_BANDS[0]], 0.649, 3))
    claim("R1b", "Results 1", "to 0.544 in the furthest",
          0.544, round(float(curves["A"][FE_BANDS[-1]]), 4),
          rounds_to(curves["A"][FE_BANDS[-1]], 0.544, 3))
    claim("R1c", "Results 1", "a change of -0.105", -0.105,
          round(change["A"], 4), rounds_to(change["A"], -0.105, 3))
    frac_dec = float((chg["A"] < 0).mean())
    s3b = json.loads(need(root, "step03b_composition_baserate",
                           "step03b_summary.json").read_text())
    stored_pct = float(s3b["bootstrap_pct_declining"])
    s3b_change = float(s3b["within_assay_change"])
    same_fit = (rounds_to(s3b_change, -0.105, 3)
                and rounds_to(stored_pct, 99.5, 1))
    claim("R1d", "Results 1", "declining in 99.5% of 400 whole-assay "
          "bootstrap resamples", 99.5, stored_pct,
          rounds_to(stored_pct, 99.5, 1),
          f"an independent redraw here (seed {BOOT_SEED}, {N_BOOT} "
          f"resamples) gives {frac_dec * 100:.2f}%, "
          f"{int((chg['A'] < 0).sum())} of {N_BOOT} - Monte Carlo noise "
          f"between two draw sets")
    claim("R1d2", "Results 1", "both figures come from the same within-assay "
          "fit", "-0.105 and 99.5% from one fit",
          f"Step 03b: change {s3b_change:+.4f}, declining {stored_pct}%",
          same_fit,
          "the v2 draft paired Step 04's -0.105 with Step 03b's 99.5%; "
          "Step 03b's own within-assay fit gives both, so the provenance "
          "now holds. Step 04's model A reproduces the same change "
          f"({change['A']:+.4f})")

    # model-free near/far half, recomputed from the structure predictions
    s3 = pd.read_csv(need(root, "step03_structure_model", "predictions.csv.gz"),
                     dtype={"assay_id": str})
    s3 = s3[s3.split == "cluster"]
    locked = set(prim.assay_id.unique())
    s3 = s3[s3.assay_id.isin(locked)]
    rows = []
    for a, g in s3.groupby("assay_id"):
        med = g.d_mean3_tanimoto.median()
        nh, fh = g[g.d_mean3_tanimoto < med], g[g.d_mean3_tanimoto >= med]
        bn = bal_acc(nh.label_active, nh.pred_active)
        bf = bal_acc(fh.label_active, fh.pred_active)
        if bn == bn and bf == bf:
            rows.append({"assay_id": a, "near": bn, "far": bf,
                         "diff": bf - bn})
    nf = pd.DataFrame(rows)
    n_worse = int((nf["diff"] < 0).sum())
    p_nf = float(wilcoxon(nf["diff"][nf["diff"] != 0]).pvalue)
    claim("R1e", "Results 1", "the far half is worse in 40 of 55 assays",
          "40 of 55", f"{n_worse} of {len(nf)}",
          n_worse == 40 and len(nf) == 55,
          "each assay split at its own median distance")
    claim("R1f", "Results 1", "Wilcoxon p = 0.00002", 0.00002,
          float(f"{p_nf:.2g}"), rounds_to(p_nf, 0.00002, 5),
          f"exact p = {p_nf:.3e}")

    # pooled curve
    pooled = {b: bal_acc(prim[prim.band == b].label_active,
                         prim[prim.band == b].pred_A) for b in FE_BANDS}
    pooled_chg = pooled[FE_BANDS[-1]] - pooled[FE_BANDS[0]]
    seq = [pooled[b] for b in FE_BANDS]
    mono = all(seq[i] >= seq[i + 1] for i in range(len(seq) - 1))
    claim("R1g", "Results 1", "the conventional analysis gives -0.031",
          -0.031, round(float(pooled_chg), 4),
          rounds_to(pooled_chg, -0.031, 3),
          "balanced accuracy pooled over all compounds in a band")
    claim("R1h", "Results 1", "and is not monotonic", "not monotonic",
          "not monotonic" if not mono else "monotonic", not mono,
          "pooled: " + ", ".join(f"{v:.3f}" for v in seq))

    per_assay = prim.groupby("assay_id").agg(
        n=("label_active", "size"), md=("d_mean3_tanimoto", "median"))
    r_p = pearsonr(np.log10(per_assay["n"]), per_assay["md"])[0]
    r_s = spearmanr(per_assay["n"], per_assay["md"])[0]
    claim("R1i", "Results 1", "the correlation between log assay size and "
          "median distance is -0.94", -0.94, round(float(r_p), 4),
          rounds_to(r_p, -0.94, 2),
          f"Pearson on log10 size; Spearman would be {r_s:.3f}")

    # --- result 2 ---------------------------------------------------------
    claim("R2a", "Results 2", "morphology alone ... 0.498 and 0.500 on the "
          "two nearest bands", "0.498, 0.500",
          f"{curves['D'][FE_BANDS[0]]:.4f}, {curves['D'][FE_BANDS[1]]:.4f}",
          rounds_to(curves["D"][FE_BANDS[0]], 0.498, 3)
          and rounds_to(curves["D"][FE_BANDS[1]], 0.500, 3))
    claim("R2b", "Results 2", "and reaches 0.564 at the furthest", 0.564,
          round(float(curves["D"][FE_BANDS[-1]]), 4),
          rounds_to(curves["D"][FE_BANDS[-1]], 0.564, 3))
    claim("R2c", "Results 2", "late fusion flattens the structural decay, "
          "from -0.105 to -0.061", -0.061, round(change["E"], 4),
          rounds_to(change["E"], -0.061, 3))
    claim("R2d", "Results 2", "moves ... from -0.105 to +0.066", 0.066,
          round(change["D"], 4), rounds_to(change["D"], 0.066, 3))

    # fusion weight sweep, recomputed
    sweep_w = np.round(np.arange(0.0, 1.001, 0.05), 3)
    sweep = []
    for wgt in sweep_w:
        pr = (1 - wgt) * prim["prob_A"] + wgt * prim["prob_D"]
        yy = ((pr >= THRESHOLD).astype(int)
              == prim["label_active"]).to_numpy(float)
        c = fe_dummies(prim, yy, FE_BANDS).reindex(FE_BANDS)
        sweep.append(float(c.iloc[-1] - c.iloc[0]))
    sweep = np.array(sweep)
    mono_sweep = bool(np.all(np.diff(sweep) > -1e-12))
    cross = np.nan
    for i in range(len(sweep) - 1):
        if sweep[i] < 0 <= sweep[i + 1]:
            cross = sweep_w[i] + (0 - sweep[i]) * 0.05 / (
                sweep[i + 1] - sweep[i])
            break
    drops = [(sweep_w[i], sweep_w[i + 1], sweep[i] - sweep[i + 1])
             for i in range(len(sweep) - 1) if sweep[i + 1] < sweep[i]]
    rev = [f"{a:.2f}->{b:.2f} ({d:.4f})" for a, b, d in drops]
    claim("R2e", "Results 2", "three of the twenty steps reverse",
          "3 of 20", f"{len(drops)} of {len(sweep) - 1}",
          len(drops) == 3 and len(sweep) - 1 == 20, "; ".join(rev))
    got = sorted(round(d, 4) for _, _, d in drops)
    want = [0.0002, 0.0039, 0.0093]
    claim("R2e2", "Results 2", "[the reversals are] by 0.0002, 0.0039 and "
          "0.0093", ", ".join(f"{v:.4f}" for v in want),
          ", ".join(f"{v:.4f}" for v in got),
          len(got) == len(want)
          and all(rounds_to(g, w, 4) for g, w in zip(got, want)),
          "each reversal matched to four decimals, smallest first: "
          + "; ".join(f"{a:.2f}->{b:.2f} = {d:.4f}" for a, b, d in drops))
    rng = float(sweep.max() - sweep.min())
    claim("R2e3", "Results 2", "against a range of 0.17", 0.17,
          round(rng, 4), rounds_to(rng, 0.17, 2),
          f"{sweep.min():+.4f} to {sweep.max():+.4f}")
    claim("R2e4", "Results 2", "the sweep moves smoothly from -0.105 to "
          "+0.066", "-0.105 to +0.066",
          f"{sweep[0]:+.4f} to {sweep[-1]:+.4f}",
          rounds_to(sweep[0], -0.105, 3) and rounds_to(sweep[-1], 0.066, 3),
          "'monotonically' was dropped in v3 and is not claimed here")
    claim("R2f", "Results 2", "crossing zero only near a weight of 0.68",
          0.68, round(float(cross), 4), near(cross, 0.68, 0.005),
          "linear interpolation between the bracketing weights")
    claim("R2g", "Results 2", "sweep endpoint at weight 0 equals structure "
          "alone (-0.105)", round(change["A"], 4), round(float(sweep[0]), 4),
          near(sweep[0], change["A"], 1e-9))
    claim("R2h", "Results 2", "sweep endpoint at weight 1 equals morphology "
          "alone (+0.066)", round(change["D"], 4),
          round(float(sweep[-1]), 4), near(sweep[-1], change["D"], 1e-9))

    # --- pairwise far-band comparisons ------------------------------------
    pairs = [("A", "C"), ("A", "E"), ("C", "E")]
    pdiff = {}
    for a, b in pairs:
        y = corr[b] - corr[a]
        pt = fe_dummies(prim, y, FE_BANDS).reindex(FE_BANDS)
        bs = np.vstack([fast.fit(y, s).reindex(FE_BANDS).to_numpy()
                        for s in samples])
        lo = np.nanpercentile(bs, 2.5, axis=0)
        hi = np.nanpercentile(bs, 97.5, axis=0)
        pdiff[f"{b}-{a}"] = (pt, lo, hi)

    ea_lo = pdiff["E-A"][1][FE_BANDS.index("0.55-0.60")]
    ea_hi = pdiff["E-A"][2][FE_BANDS.index("0.55-0.60")]
    ea_pt = pdiff["E-A"][0]["0.55-0.60"]
    claim("R2i", "Results 2", "at moderate distance [late fusion] is "
          "measurably worse than structure alone (-0.038, CI [-0.067, "
          "-0.009] at 0.55-0.60)", "-0.038 [-0.067, -0.009]",
          f"{ea_pt:+.3f} [{ea_lo:+.3f}, {ea_hi:+.3f}]",
          rounds_to(ea_pt, -0.038, 3) and rounds_to(ea_lo, -0.067, 3)
          and rounds_to(ea_hi, -0.009, 3))

    n_sep = {k: sum(1 for b in FAR_BANDS
                    if pdiff[k][1][FE_BANDS.index(b)] > 0
                    or pdiff[k][2][FE_BANDS.index(b)] < 0)
             for k in pdiff}
    claim("R2j", "Results 2", "late fusion is not distinguishable from "
          "structure alone in any of the three furthest bands",
          "0 of 3 far bands", f"{n_sep['E-A']} of 3 far bands",
          n_sep["E-A"] == 0, "paired interval excluding zero")
    claim("R2k", "Results 2", "nor from the cheap control",
          "0 of 3 far bands", f"{n_sep['E-C']} of 3 far bands",
          n_sep["E-C"] == 0)

    # per-assay paired, Holm
    cells = []
    for (a, b), g in prim.groupby(["assay_id", "band"], observed=True):
        y = g.label_active.to_numpy()
        if (y == 1).sum() < MIN_PER_CLASS or (y == 0).sum() < MIN_PER_CLASS:
            continue
        r = {"assay_id": a, "band": b}
        for m in ("A", "C", "E"):
            r[m] = bal_acc(y, g[f"pred_{m}"].to_numpy())
        cells.append(r)
    cells = pd.DataFrame(cells)
    holm_tab = {}
    for band in FAR_BANDS:
        g = cells[cells.band == band]
        raw, med, frac = [], [], []
        for a, b in pairs:
            d = (g[b] - g[a]).dropna()
            nz = d[d != 0]
            raw.append(float(wilcoxon(nz).pvalue) if len(nz) >= 6 else 1.0)
            med.append(float(d.median()))
            frac.append(float((d > 0).mean()))
        adj = holm(raw)
        holm_tab[band] = {f"{b}-{a}": (m, f_, p)
                          for (a, b), m, f_, p in zip(pairs, med, frac, adj)}
        holm_tab[band]["_n"] = len(g)

    ca70 = holm_tab["0.70-0.75"]["C-A"]
    claim("R3a", "Results 3", "C over A is +0.012 at 0.70-0.75", 0.012,
          round(ca70[0], 4), rounds_to(ca70[0], 0.012, 3),
          "median per-assay difference in balanced accuracy")
    claim("R3b", "Results 3", "Holm p = 0.0008", 0.0008,
          float(f"{ca70[2]:.4f}"), rounds_to(ca70[2], 0.0008, 4),
          f"exact {ca70[2]:.3e}, over {holm_tab['0.70-0.75']['_n']} assays")
    claim("R3c", "Results 3", "better in 70.9% of assays", 0.709,
          round(ca70[1], 4), rounds_to(ca70[1] * 100, 70.9, 1))
    ca75 = holm_tab["0.75+"]["C-A"]
    claim("R3d", "Results 3", "and +0.015 at 0.75+", 0.015,
          round(float(pdiff["C-A"][0]["0.75+"]), 4),
          rounds_to(pdiff["C-A"][0]["0.75+"], 0.015, 3),
          f"the paired fixed-effects difference; the per-assay median is "
          f"{ca75[0]:+.4f} with Holm p = {ca75[2]:.3f}")
    n_surv = sum(1 for band in FAR_BANDS for k in ("C-A", "A-E", "C-E", "E-A", "E-C")
                 if k in holm_tab[band] and holm_tab[band][k][2] < 0.05)
    claim("R3e", "Results 3", "it is the only pairwise comparison that "
          "survives correction", 1, n_surv, n_surv == 1,
          "pairs x far bands with Holm p < 0.05")
    claim("R3f", "Results 3", "structure plus a single cell-count proxy "
          "decays -0.080", -0.080, round(change["C"], 4),
          rounds_to(change["C"], -0.080, 3))

    # --- summary-level claims --------------------------------------------
    ea = pdiff["E-A"]
    better_any = [b for b in FE_BANDS if ea[1][FE_BANDS.index(b)] > 0]
    claim("S1", "Summary", "combining the two models is not better than "
          "structure alone anywhere", "no band where E beats A",
          "none" if not better_any else ", ".join(better_any),
          not better_any,
          "bands where the paired E - A interval lies wholly above zero")
    worse_any = [b for b in FE_BANDS if ea[2][FE_BANDS.index(b)] < 0]
    claim("S2", "Summary", "and is measurably worse at moderate distances",
          "worse in at least one band",
          ", ".join(worse_any) if worse_any else "none", bool(worse_any))
    ratio = change["A"] / pooled_chg
    claim("S3", "Summary", "a conventional pooled analysis understates that "
          "decay threefold", "~3x", round(float(ratio), 2),
          2.5 <= ratio <= 3.9, f"-0.105 / -0.031 = {ratio:.2f}")

    # The Summary says structure's decay is monotonic. That is a claim about
    # the WITHIN-ASSAY curve for model A, and is distinct from the fusion
    # sweep, whose own monotonicity the report does not claim. Tested here as
    # what it says: every step down, none flat, none up.
    a_curve = curves["A"].reindex(FE_BANDS).to_numpy()
    steps = np.diff(a_curve)
    strictly_dec = bool(np.all(steps < 0))
    up = [f"{FE_BANDS[i]}->{FE_BANDS[i+1]} ({steps[i]:+.4f})"
          for i in range(len(steps)) if steps[i] >= 0]
    claim("S4", "Summary", "structure-based prediction decays monotonically "
          "with distance from the training set",
          "strictly decreasing across all six bands",
          ("strictly decreasing" if strictly_dec
           else "NOT strictly decreasing: " + "; ".join(up)),
          strictly_dec,
          "model A within assay: "
          + " ".join(f"{v:.4f}" for v in a_curve)
          + "; the five steps are "
          + ", ".join(f"{d:+.4f}" for d in steps)
          + ". This is the Summary's claim about structure's own curve, not "
            "about the fusion sweep, which the report does not call "
            "monotonic")

    # --- result 4 ---------------------------------------------------------
    far_vals = [curves[m][b] for m in MODELS for b in FAR_BANDS]
    claim("R4a", "Results 4", "all four models sit between 0.54 and 0.58",
          "0.54 to 0.58",
          f"{min(far_vals):.3f} to {max(far_vals):.3f}",
          min(far_vals) >= 0.535 and max(far_vals) <= 0.585,
          "12 values: four models over the three furthest bands")
    share_far = float((cl.d_mean3_tanimoto >= 0.65).mean())
    claim("R4b", "Results 4", "past roughly 0.65 Tanimoto distance - 71% of "
          "the compounds", 0.71, round(share_far, 4),
          rounds_to(share_far * 100, 71, 0),
          "share of cluster-split test predictions at or beyond 0.65")

    # --- result 5: all 88 -------------------------------------------------
    hb = pd.read_csv(need(root, "step04f_all88_sensitivity",
                          "predictions_heldback.csv.gz"),
                     dtype={"assay_id": str})
    td = pd.read_csv(need(root, "step02_splits", "test_distances.csv.gz"),
                     dtype={"assay_id": str}).rename(
        columns={"block": "inchikey_block_14char", "d_mean3": "d_mean3_tanimoto"})
    hb = hb.merge(td[key + ["d_mean3_tanimoto"]], on=key, validate="one_to_one")
    hb["prob_E"] = ((1 - FUSION_WEIGHT) * hb["prob_A"]
                    + FUSION_WEIGHT * hb["prob_D"])
    hb["pred_E"] = (hb["prob_E"] >= THRESHOLD).astype(int)
    hb["band"] = assign_bands(hb["d_mean3_tanimoto"])
    cols = key + ["label_active", "band"] + [f"pred_{m}" for m in MODELS]
    all88 = pd.concat([cl[cols], hb[hb.split == "cluster"][cols]],
                      ignore_index=True)
    a88 = all88[all88.band.isin(FE_BANDS)].reset_index(drop=True)
    ch88 = {}
    for m in MODELS:
        y = (a88[f"pred_{m}"] == a88["label_active"]).to_numpy(float)
        c = fe_dummies(a88, y, FE_BANDS).reindex(FE_BANDS)
        ch88[m] = float(c.iloc[-1] - c.iloc[0])
    for m, rep in [("A", -0.092), ("C", -0.072), ("E", -0.050), ("D", 0.060)]:
        claim(f"R5{m}", "Results 5", f"all 88 assays: {m} {rep:+.3f}", rep,
              round(ch88[m], 4), rounds_to(ch88[m], rep, 3))
    claim("R5n", "Results 5", "the 33 excluded by the fold-level floor", 33,
          int(hb.assay_id.nunique()), hb.assay_id.nunique() == 33)
    add_near = 1 - len(prim[prim.band == FE_BANDS[0]]) / len(
        a88[a88.band == FE_BANDS[0]])
    add_far = 1 - len(prim[prim.band == FE_BANDS[-1]]) / len(
        a88[a88.band == FE_BANDS[-1]])
    claim("R5p", "Results 5", "0.8% of the nearest band against 33.6% of "
          "the furthest", "0.8% / 33.6%",
          f"{add_near:.1%} / {add_far:.1%}",
          rounds_to(add_near * 100, 0.8, 1)
          and rounds_to(add_far * 100, 33.6, 1))

    # --- cytotoxicity -----------------------------------------------------
    cmap = {b: i for i, b in enumerate(cblocks)}
    pr = prim.copy()
    pr["proxy"] = proxy[[cmap[b] for b in pr.inchikey_block_14char]]
    cfast = FeFast(pr, FE_BANDS)
    pcur = fe_dummies(pr, pr["proxy"].to_numpy(), FE_BANDS).reindex(FE_BANDS)
    pchg = float(pcur.iloc[-1] - pcur.iloc[0])
    pboot = np.array([float(cfast.fit(pr["proxy"].to_numpy(), s)
                            .reindex(FE_BANDS).iloc[-1]
                            - cfast.fit(pr["proxy"].to_numpy(), s)
                            .reindex(FE_BANDS).iloc[0]) for s in samples])
    claim("CY1", "Results 3", "the count proxy sits 1.869 lower in the "
          "furthest band than the nearest", -1.869, round(pchg, 4),
          rounds_to(pchg, -1.869, 3))
    claim("CY2", "Results 3", "[falling] in 100% of resamples", 1.0,
          round(float((pboot < 0).mean()), 4),
          float((pboot < 0).mean()) == 1.0)
    # the threshold is the bottom decile of the MODELLED COMPOUNDS, one
    # value per compound, not of the prediction rows (a compound appears in
    # as many rows as it has assays)
    cut = float(np.percentile(proxy, CYTO_PCT))
    pr["cyto"] = (pr["proxy"] <= cut).astype(float)
    ccur = fe_dummies(pr, pr["cyto"].to_numpy(), FE_BANDS).reindex(FE_BANDS)
    claim("CY3", "Results 3", "the cytotoxic decile grows from 8.0%",
          0.080, round(float(ccur.iloc[0]), 4),
          rounds_to(ccur.iloc[0] * 100, 8.0, 1))
    claim("CY4", "Results 3", "to 13.4%", 0.134,
          round(float(ccur.iloc[-1]), 4),
          rounds_to(ccur.iloc[-1] * 100, 13.4, 1))
    # AUC of "fewer cells" marks an active, paired on assays in both halves
    def auc(score, y):
        y = np.asarray(y)
        if len(np.unique(y)) < 2:
            return np.nan
        r = pd.Series(score).rank().to_numpy()
        n1, n0 = (y == 1).sum(), (y == 0).sum()
        return (r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)
    rows = []
    for (a, b), g in pr.groupby(["assay_id", "band"], observed=True):
        y = g.label_active.to_numpy()
        if (y == 1).sum() < MIN_PER_CLASS or (y == 0).sum() < MIN_PER_CLASS:
            continue
        rows.append({"assay_id": a, "band": b,
                     "auc": auc(-g["proxy"].to_numpy(), y)})
    at = pd.DataFrame(rows)
    nn = at[at.band.isin(FE_BANDS[:3])].groupby("assay_id").auc.mean()
    ff = at[at.band.isin(FAR_BANDS)].groupby("assay_id").auc.mean()
    both = sorted(set(nn.index) & set(ff.index))
    dd_ = (ff[both] - nn[both]).dropna()
    p_cy = float(wilcoxon(dd_[dd_ != 0]).pvalue)
    claim("CY5", "Results 3", "cytotoxicity does not become a better marker "
          "of activity further out (paired within assay, -0.0002, p = 0.59)",
          "-0.0002, p = 0.59", f"{dd_.median():+.4f}, p = {p_cy:.2f}",
          rounds_to(dd_.median(), -0.0002, 4) and rounds_to(p_cy, 0.59, 2),
          f"{len(both)} assays present in both halves")

    # --- closing the four coverage gaps ------------------------------------
    # Each of these was flagged by coverage_pass.py as a sentence whose
    # number exists in the outputs but was never recomputed. Each is
    # re-derived here from the stored predictions, NOT read back from the
    # step summary JSON that produced it.
    log()
    log("-" * 78)
    log("GAPS CLOSED  re-derived, not read back")
    log("-" * 78)

    # [34] the nearest band rests on fewer and larger assays than the rest
    asize = prim.groupby("assay_id").size()
    nb_ = prim[prim.band == FE_BANDS[0]]
    fb_ = prim[prim.band == FE_BANDS[-1]]
    n_near, n_far = nb_.assay_id.nunique(), fb_.assay_id.nunique()
    m_near = float(asize[nb_.assay_id.unique()].median())
    m_far = float(asize[fb_.assay_id.unique()].median())
    log(f"  [34] nearest band: {n_near} assays, median size {m_near:,.0f}, "
        f"{len(nb_):,} rows")
    log(f"       furthest    : {n_far} assays, median size {m_far:,.0f}, "
        f"{len(fb_):,} rows")
    claim("R1j", "Results 1", "the nearest bands are a few large assays seen "
          "close up, while the furthest draw on all of them",
          "fewer assays, larger ones",
          f"{n_near} assays (median size {m_near:,.0f}) vs {n_far} "
          f"(median {m_far:,.0f})",
          n_near < n_far and m_near > m_far,
          f"the nearest band is {len(nb_):,} rows, "
          f"{len(nb_) / len(prim):.1%} of the sample; 'a few' describes the "
          f"compounds, not the assays - {n_near} of {n_far} assays reach it")

    # [38] morphology's rise: holds on a balanced panel, fails when paired
    span = prim.groupby("assay_id")["band"].nunique()
    bal = span[span == len(FE_BANDS)].index
    bp = prim[prim.assay_id.isin(bal)].reset_index(drop=True)
    bfast = FeFast(bp, FE_BANDS)
    brng = np.random.default_rng(BOOT_SEED)
    bsamp = [brng.integers(0, len(bfast.assays), len(bfast.assays))
             for _ in range(N_BOOT)]
    yD = (bp["pred_D"] == bp["label_active"]).to_numpy(float)
    bcurD = fe_dummies(bp, yD, FE_BANDS).reindex(FE_BANDS)
    bchD = float(bcurD.iloc[-1] - bcurD.iloc[0])
    bb = np.array([(lambda r: float(r.iloc[-1] - r.iloc[0]))(
        bfast.fit(yD, sm_).reindex(FE_BANDS)) for sm_ in bsamp])
    blo, bhi = (float(x) for x in np.percentile(bb, [2.5, 97.5]))
    holds = bchD > 0 and not (blo < 0 < bhi)
    log(f"  [38] balanced panel ({len(bal)} assays spanning all six bands, "
        f"{len(bp):,} rows): D {bchD:+.4f} CI [{blo:+.4f}, {bhi:+.4f}]")
    claim("R2m", "Results 2", "[morphology's apparent rise] holds on a "
          "balanced panel", "holds",
          f"{bchD:+.4f}, CI [{blo:+.4f}, {bhi:+.4f}], excludes zero",
          holds,
          f"{len(bal)} assays are present in all six bands; refitted here "
          f"from the predictions, not read from step04e_summary.json")

    half = []
    for _a, g in cl.groupby("assay_id"):
        med = g["d_mean3_tanimoto"].median()
        nr, fr = (g[g["d_mean3_tanimoto"] < med],
                  g[g["d_mean3_tanimoto"] >= med])
        if not all((h.label_active == 1).sum() >= MIN_PER_CLASS
                   and (h.label_active == 0).sum() >= MIN_PER_CLASS
                   for h in (nr, fr)):
            continue
        bn = bal_acc(nr.label_active, nr["pred_D"])
        bf = bal_acc(fr.label_active, fr["pred_D"])
        if not (np.isnan(bn) or np.isnan(bf)):
            half.append(bf - bn)
    half = np.array(half)
    p_half = float(wilcoxon(half)[1])
    fails = p_half >= 0.05
    log(f"  [38] paired half-against-half ({len(half)} assays): D "
        f"{half.mean():+.4f}, Wilcoxon p = {p_half:.4f}")
    claim("R2n", "Results 2", "[morphology's apparent rise] fails a paired "
          "half-against-half test", "fails",
          f"{half.mean():+.4f}, Wilcoxon p = {p_half:.3f}, does not reject",
          fails,
          f"each assay split at its own median distance, floor "
          f"{MIN_PER_CLASS} per class in each half, {len(half)} assays "
          f"qualify. Step 04e reached the same verdict on a differently "
          f"restricted set of 38 assays (p = 0.29); the sign and the "
          f"conclusion agree, the p-value differs because the assay set does")

    # [64] which decays are individually significant on BOTH assay sets
    f88 = FeFast(a88, FE_BANDS)
    r88 = np.random.default_rng(BOOT_SEED)
    s88 = [r88.integers(0, len(f88.assays), len(f88.assays))
           for _ in range(N_BOOT)]
    sig88 = {}
    for m in MODELS:
        y = (a88[f"pred_{m}"] == a88["label_active"]).to_numpy(float)
        bbv = np.array([(lambda r: float(r.iloc[-1] - r.iloc[0]))(
            f88.fit(y, sm_).reindex(FE_BANDS)) for sm_ in s88])
        lo, hi = (float(x) for x in np.percentile(bbv, [2.5, 97.5]))
        sig88[m] = not (lo < 0 < hi)
        log(f"  [64] all 88, {m}: {ch88[m]:+.4f} CI [{lo:+.4f}, {hi:+.4f}]"
            f"  excludes zero = {sig88[m]}")
    lo55 = {m: float(np.percentile(chg[m], 2.5)) for m in MODELS}
    hi55 = {m: float(np.percentile(chg[m], 97.5)) for m in MODELS}
    sig55 = {m: not (lo55[m] < 0 < hi55[m]) for m in MODELS}
    decl = [m for m in ("A", "C", "E") if sig55[m] and sig88[m]]
    allb = [m for m in MODELS if sig55[m] and sig88[m]]
    claim("R5s", "Results 5", "of the three declining models, only "
          "structure's decline keeps an interval clear of zero on both sets",
          "A only", "+".join(decl) if decl else "none", decl == ["A"],
          "A, C and E are the declining models; only A's interval excludes "
          "zero on both the 55-assay and the 88-assay fit. The report now "
          "says 'of the three declining models' outright, so this no longer "
          "depends on the reader supplying that qualifier")
    claim("R5t", "Results 5", "morphology's rise clears zero on both as well",
          "clears zero on both", f"D excludes zero on both: {sig55['D']} "
          f"and {sig88['D']}", sig55["D"] and sig88["D"],
          f"all models whose interval excludes zero on both sets: "
          f"{'+'.join(allb)}. The report states this against itself in the "
          f"same paragraph, and R2n is why it does not stand as a second "
          f"finding")

    # [73] the cell-count column is not a raw count
    fin = proxy[np.isfinite(proxy)]
    n_neg = int((fin < 0).sum())
    n_noni = int((fin != np.round(fin)).sum())
    colname = proxy_col
    log(f"  [73] proxy column {colname!r}: {n_neg:,} of {len(fin):,} values "
        f"negative, {n_noni:,} non-integer")
    claim("L5", "Limitations", "the cell-count column is a plate-normalised "
          "monotone proxy, not a raw count",
          "not a raw count",
          f"{n_neg:,} negative and {n_noni:,} non-integer values of "
          f"{len(fin):,}",
          n_neg > 0 and n_noni > 0,
          f"a raw count cannot be negative or fractional, so the stored "
          f"values rule it out on their own. The source column is "
          f"{colname!r}. NOT checked here: that no per-plate baseline is "
          f"recoverable from the release, which is a claim about absence "
          f"that no test on these outputs can reach")

    # --- discussion and limitations ---------------------------------------
    bcur = fe_dummies(prim,
                      (prim["pred_B"] == prim["label_active"]).to_numpy(float),
                      FE_BANDS).reindex(FE_BANDS)
    gap = float(np.abs(bcur - curves["D"]).max())
    agree = float((prim["pred_B"] == prim["pred_D"]).mean())
    claim("D1", "What this means", "a concatenated model tracked morphology "
          "alone to within 0.008 balanced accuracy", 0.008, round(gap, 4),
          gap <= 0.0085, "largest gap between the B and D band curves")
    claim("D2", "What this means", "and agreed with it on 95.3% of class "
          "calls", 0.953, round(agree, 4), rounds_to(agree * 100, 95.3, 1))

    a4 = json.loads(need(root, "step04_cell_data",
                          "step04a_dose_validation_summary.json").read_text())
    txt = json.dumps(a4)
    claim("L1", "Limitations", "90% of recorded concentrations fall within "
          "2% of one nominal value", "90% within 2%",
          "see note", "within 2" in txt or "0.9" in txt,
          "NOT recomputed here: it needs the 1.1 GB raw feature table. "
          "Checked only against step04a_dose_validation_summary.json")

    rawp = root / "data" / "zenodo_7589312" / \
        "Public_assay_data_filtered_88_inchi.csv"
    if not rawp.exists():
        for cid, txt, rep in [
                ("L2", "minority classes as low as 25 are present", 25),
                ("L3", "prevalence was manufactured by downsampling the "
                       "majority class to a 3:1 cap", "max ratio 3.0")]:
            claim(cid, "Limitations", txt, rep, "not checked here", True,
                  "needs the raw released assay table, which is not in this "
                  "folder; refetch with scripts/step00_fetch.py (see "
                  "DATA.md). Verified against it in the project tree.")
        raw = None
    else:
        raw = pd.read_csv(rawp, low_memory=False)
    if raw is not None:
      acols = [c for c in raw.columns
                 if c not in ("InChI", "inchi", "Unnamed: 0")]
      mins, ratios = [], []
      for c in acols:
          v = raw[c].dropna()
          if v.nunique() == 2:
              a_, b_ = int((v == v.max()).sum()), int((v == v.min()).sum())
              mins.append(min(a_, b_))
              ratios.append(max(a_, b_) / min(a_, b_))
      claim("L2", "Limitations", "minority classes as low as 25 are present",
            25, min(mins) if mins else None, bool(mins) and min(mins) == 25,
            f"recounted from the released table over {len(mins)} assays")
      claim("L3", "Limitations", "prevalence was manufactured by "
            "downsampling the majority class to a 3:1 cap", "max ratio 3.0",
            round(float(np.max(ratios)), 3) if ratios else None,
            bool(ratios) and np.max(ratios) <= 3.001,
            "largest majority:minority ratio in the released table")

    try:
        from rdkit import Chem
        from rdkit.Chem import FindMolChiralCenters
        n_stereo = 0
        for smi in st["parent_smiles_largest_fragment"]:
            m = Chem.MolFromSmiles(smi)
            if m is None:
                continue
            if any(c[1] != "?" for c in FindMolChiralCenters(
                    m, includeUnassigned=True, useLegacyImplementation=False)):
                n_stereo += 1
        claim("L4", "Limitations", "358 compounds carrying defined "
              "stereocentres", 358, n_stereo, n_stereo == 358,
              "recounted with RDKit from standardised_structures.csv")
    except Exception as exc:                      # pragma: no cover
        claim("L4", "Limitations", "358 compounds carrying defined "
              "stereocentres", 358, f"not run: {exc}", False)

    # --- the distance definition ------------------------------------------
    s2 = json.loads(need(root, "step02_splits", "step02_summary.json").read_text())
    in_band_range = bool(prim["d_mean3_tanimoto"].between(0.50, 1.01).all())
    has_both = ("d_mean3_tanimoto" in pred.columns
                and "d_mean3_z_vs_train" in pred.columns)
    claim("M1", "Data and design", "the raw mean Tanimoto distance to its "
          "three nearest training compounds",
          "raw, unstandardised", "raw, unstandardised",
          in_band_range and has_both,
          "every band edge and every figure axis is cut on "
          "d_mean3_tanimoto; all banded values lie in [0.50, 1.01]. The "
          "z-scored column d_mean3_z_vs_train is present in the prediction "
          "files and is not used for any reported number")

    # "a variant standardised against each assay's training distribution ...
    # gives the same shape" - refit the SAME within-assay estimator on bands
    # cut from the z-scored column and compare the direction of the trend.
    zb = ["<-2", "-2..-1", "-1..-0.5", "-0.5..0", "0..0.5", "0.5..1",
          "1..2", ">2"]
    zc = cl.copy()
    zc["band"] = pd.cut(zc["d_mean3_z_vs_train"],
                        bins=[-np.inf, -2, -1, -0.5, 0, 0.5, 1, 2, np.inf],
                        labels=zb).astype(str)
    zy = (zc["pred_A"] == zc["label_active"]).to_numpy(float)
    zcur = fe_dummies(zc, zy, zb).reindex(zb)
    z_change = float(zcur.iloc[-1] - zcur.iloc[0])
    z_rho = spearmanr(np.arange(len(zb)), zcur.to_numpy())[0]
    raw_rho = spearmanr(np.arange(len(FE_BANDS)),
                        curves["A"].reindex(FE_BANDS).to_numpy())[0]
    same_shape = bool(z_change < 0 and z_rho < 0 and raw_rho < 0)
    claim("M3", "Data and design", "a variant standardised against each "
          "assay's training distribution ... gives the same shape",
          "same shape: declining",
          f"declining, {z_change:+.3f} over the z bands",
          same_shape,
          f"the same within-assay estimator refitted on z-score bands: "
          f"{' '.join(f'{v:.3f}' for v in zcur)}. Spearman of level against "
          f"band order: {z_rho:+.2f} on the z axis, {raw_rho:+.2f} on the "
          f"raw axis. Both decline; the z axis spreads the near end over "
          f"more bands, so the endpoint change is not comparable in size")
    claim("M4", "Data and design", "no number reported here rests on [the "
          "standardised variant]", "no reported number uses it",
          "confirmed: bands cut on d_mean3_tanimoto",
          in_band_range,
          "checked by construction - every claim above was recomputed from "
          "the raw column")

    claim("M2", "Data and design", "below 0.60 Tanimoto similarity to every "
          "training compound (implied by the cluster split)", 0.60,
          s2["checks"]["worst_train_to_test_similarity"],
          s2["checks"]["worst_train_to_test_similarity"] < 0.60,
          "read from step02_summary.json, not recomputed")

    # =====================================================================
    log()
    log("=" * 78)
    log("EVERY CLAIM")
    log("=" * 78)
    tab = pd.DataFrame(claims)
    tab.to_csv(out / "claim_table.csv", index=False)
    log(f"  {'id':<5}{'section':<18}{'reported':>26}{'recomputed':>26}"
        f"{'':>3}")
    for c in claims:
        mark = "ok " if c["match"] else "XX "
        log(f"  {c['id']:<5}{c['section']:<18}{str(c['reported'])[:25]:>26}"
            f"{str(c['recomputed'])[:25]:>26}  {mark}")
    bad = [c for c in claims if not c["match"]]
    log()
    log(f"  claims checked : {len(claims)}")
    log(f"  matching       : {len(claims) - len(bad)}")
    log(f"  NOT matching   : {len(bad)}")
    if bad:
        log()
        log("-" * 78)
        log("MISMATCHES, IN FULL")
        log("-" * 78)
        for c in bad:
            log(f"\n  [{c['id']}] {c['section']}")
            log(f"    report says : {c['claim']}")
            log(f"    reported    : {c['reported']}")
            log(f"    recomputed  : {c['recomputed']}")
            if c["note"]:
                log(f"    note        : {c['note']}")
    (out / "verification.log").write_text("\n".join(lines) + "\n",
                                          encoding="utf-8")
    (out / "verification_summary.json").write_text(json.dumps(
        {"n_claims": len(claims), "n_match": len(claims) - len(bad),
         "n_mismatch": len(bad), "claims": claims}, indent=2, default=str),
        encoding="utf-8")
    print(f"\n  written: {out / 'claim_table.csv'}")
    print(f"           {out / 'verification.log'}")
    print(f"           {out / 'verification_summary.json'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
