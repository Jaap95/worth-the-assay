#!/usr/bin/env python3
"""
Step 02 - Splits.

Builds, for every assay, a 5-fold cross-validation split in which whole
structural clusters are held out, so that test compounds are unfamiliar
chemistry rather than near neighbours of the training set.

Per PLAN.md, Step 02, this script:
  * clusters compounds so that a MINIMUM TANIMOTO DISTANCE between training
    and test clusters is guaranteed by construction rather than checked
    afterwards (see "The clustering" below);
  * keeps scaffold grouping ABOVE the connectivity-block level, by forcing
    every compound sharing a Bemis-Murcko scaffold into one cluster;
  * splits WITHIN each assay, because each assay covers a different subset of
    the 9,301 compounds and a single global split would leave small assays
    below the locked per-fold floor;
  * builds a stratified RANDOM 5-fold split per assay as well, purely as the
    comparison the Step 02 figure needs. It is not used for modelling.

The clustering
--------------
Compounds are the nodes of a graph. An edge joins two compounds when their
Tanimoto similarity is at least SIM_CUTOFF, or when they share a Murcko
scaffold. Clusters are the CONNECTED COMPONENTS of that graph, and whole
components are assigned to folds.

The point of connected components, rather than Butina or k-means clustering,
is the guarantee it buys: if two compounds sit in different components then no
edge joins them, so their similarity is below SIM_CUTOFF. Training and test
compounds are always in different components, so EVERY test compound is below
SIM_CUTOFF to EVERY training compound. The minimum train/test distance is then
a property of the construction, not a number to measure and hope about. The
script verifies it anyway.

Labels
------
Step 01 did not persist the collapsed label matrix, so it is rebuilt here from
the released assay table under Step 01's rule: one row per connectivity block,
taking the first non-null call per assay. The rebuild is checked against Step
01's per_assay_class_balance.csv and the script aborts if it does not match
exactly, so the two steps cannot silently disagree about what the labels are.

Outputs go to step02_splits/.

Usage:  .venv/bin/python scripts/step02_splits.py
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from rdkit import Chem, RDLogger
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parent.parent
RAW_DIR = ROOT / "data" / "zenodo_7589312"
ASSAY_FILE = "Public_assay_data_filtered_88_inchi.csv"
STEP01_DIR = ROOT / "step01_standardise_audit"
OUT_DIR = ROOT / "step02_splits"

# Columns of the released assay table that are not assays.
NON_ASSAY_COLS = ("InChICode_standardised", "smi", "smiles_r")

INCHIKEY_BLOCK = 14
N_FOLDS = 5
FLOOR_PER_FOLD = 20  # Step 01's locked criterion, per test fold, per class

# Similarity at or above which two compounds are joined into one cluster, so
# also the guaranteed ceiling on train-to-test similarity. Chosen in Step 02
# on measured feasibility, not by assertion - see DECISIONS.md. Single-linkage
# chaining makes lower cutoffs collapse the dataset into one giant component,
# and 0.60 is the strictest cutoff at which all 55 locked assays still meet
# the per-fold floor. Alternatives are re-measured at run time and reported.
SIM_CUTOFF = 0.60
SIM_CUTOFF_ALTERNATIVES = (0.50, 0.55, 0.60)

RANDOM_SEED = 20261215

# Distance to the training set, defined as PLAN.md Step 03 defines it, so the
# two steps measure the same quantity: mean Tanimoto distance to the k nearest
# training neighbours. Step 03 standardises it; here it is kept raw.
N_NEIGHBOURS = 3

# Row-block size for the pairwise similarity sweep. 9,301 x 9,301 float32 is
# ~346 MB held once; the sweep itself works in strips to keep peak use down.
STRIP = 512


def utc_now() -> str:
    return dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")


class Log:
    def __init__(self, path: Path):
        self.fh = path.open("w", encoding="utf-8")

    def __call__(self, msg: str = "") -> None:
        print(msg, flush=True)
        self.fh.write(msg + "\n")
        self.fh.flush()

    def close(self) -> None:
        self.fh.close()


class Fail(Exception):
    """A check that must hold before later steps may run."""


# ----------------------------------------------------------------------------
# Inputs
# ----------------------------------------------------------------------------

def load_step01():
    z = np.load(STEP01_DIR / "fingerprints_morgan_r2_1024.npz", allow_pickle=True)
    blocks = z["blocks"].astype(str)
    fps = z["fingerprints"].astype(np.float32)
    structures = (
        pd.read_csv(STEP01_DIR / "standardised_structures.csv")
        .set_index("inchikey_block_14char")
        .reindex(blocks)
    )
    if structures["parent_smiles_largest_fragment"].isna().any():
        raise Fail("standardised_structures.csv does not cover every fingerprint row")
    lock = json.loads((STEP01_DIR / "LOCKED_assay_list.json").read_text())
    balance = pd.read_csv(STEP01_DIR / "per_assay_class_balance.csv")
    return blocks, fps, structures, lock, balance


def rebuild_labels(blocks: np.ndarray, log: Log) -> pd.DataFrame:
    """
    Rebuild the per-block label matrix under Step 01's rule, and verify it
    reproduces Step 01's per-assay counts exactly.
    """
    assays = pd.read_csv(RAW_DIR / ASSAY_FILE, low_memory=False)
    assay_cols = [c for c in assays.columns if c not in NON_ASSAY_COLS]

    chooser = rdMolStandardize.LargestFragmentChooser()
    block_of = []
    for inchi in assays["InChICode_standardised"]:
        mol = Chem.MolFromInchi(inchi) if isinstance(inchi, str) else None
        if mol is None:
            block_of.append(None)
            continue
        try:
            parent = chooser.choose(mol)
            block_of.append(Chem.MolToInchiKey(parent)[:INCHIKEY_BLOCK])
        except Exception:
            block_of.append(None)
    assays["block"] = block_of

    keep = set(blocks.tolist())
    labels = (
        assays[assays["block"].isin(keep)]
        .groupby("block", as_index=False)[assay_cols]
        .first()
        .set_index("block")
        .reindex(blocks)
    )
    log(f"  assay table rows                    : {len(assays):,}")
    log(f"  assay columns                       : {len(assay_cols)}")
    log(f"  blocks carried forward from Step 01 : {len(blocks):,}")
    return labels[assay_cols]


def check_labels(labels: pd.DataFrame, balance: pd.DataFrame, log: Log) -> None:
    mismatches = []
    for row in balance.itertuples():
        a = str(row.assay_id)
        if a not in labels.columns:
            mismatches.append((a, "missing", None))
            continue
        col = labels[a]
        got = (int((col == 1.0).sum()), int((col == 0.0).sum()))
        want = (int(row.n_actives), int(row.n_inactives))
        if got != want:
            mismatches.append((a, want, got))
    if mismatches:
        for m in mismatches[:10]:
            log(f"    MISMATCH assay {m[0]}: Step 01 {m[1]}, rebuilt {m[2]}")
        raise Fail(
            f"label rebuild disagrees with Step 01 on {len(mismatches)} assay(s). "
            "Step 02 will not proceed on labels Step 01 did not audit."
        )
    log(f"  label rebuild matches Step 01 on all {len(balance)} assays : OK")


# ----------------------------------------------------------------------------
# Clustering
# ----------------------------------------------------------------------------

class UnionFind:
    def __init__(self, n: int):
        self.parent = np.arange(n)

    def find(self, x: int) -> int:
        p = self.parent
        while p[x] != x:
            p[x] = p[p[x]]
            x = p[x]
        return int(x)

    def union(self, a: int, b: int) -> None:
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.parent[max(ra, rb)] = min(ra, rb)

    def labels(self, n: int) -> np.ndarray:
        roots = np.array([self.find(i) for i in range(n)])
        _, out = np.unique(roots, return_inverse=True)
        return out


def murcko_scaffolds(structures: pd.DataFrame, log: Log) -> np.ndarray:
    """
    Bemis-Murcko scaffold SMILES per compound. Acyclic compounds have no
    scaffold; they are left as "" and are NOT grouped together, since grouping
    every acyclic compound into one cluster would be an artefact, not chemistry.
    """
    out = []
    failed = 0
    for smi in structures["parent_smiles_largest_fragment"]:
        mol = Chem.MolFromSmiles(smi)
        scaffold = ""
        if mol is None:
            failed += 1
        else:
            try:
                core = MurckoScaffold.GetScaffoldForMol(mol)
                if core is not None and core.GetNumAtoms() > 0:
                    scaffold = Chem.MolToSmiles(core)
            except Exception:
                failed += 1
        out.append(scaffold)
    arr = np.array(out, dtype=object)
    sizes = pd.Series(arr[arr != ""]).value_counts()
    log(f"  compounds with no ring system (no scaffold) : {int((arr == '').sum())}")
    log(f"  distinct scaffolds                          : {len(sizes):,}")
    log(f"  scaffolds shared by >1 compound             : {int((sizes > 1).sum()):,}"
        f"  covering {int(sizes[sizes > 1].sum()):,} compounds")
    log(f"  largest scaffold group                      : {int(sizes.max()):,} compounds")
    if failed:
        log(f"  scaffold perception failed on              : {failed} compounds")
    return arr


def similarity_matrix(fps: np.ndarray, log: Log) -> np.ndarray:
    """Full Tanimoto similarity matrix, float32."""
    n = fps.shape[0]
    counts = fps.sum(axis=1)
    sim = np.empty((n, n), dtype=np.float32)
    for i0 in range(0, n, STRIP):
        i1 = min(i0 + STRIP, n)
        inter = fps[i0:i1] @ fps.T
        denom = counts[i0:i1, None] + counts[None, :] - inter
        np.divide(inter, np.maximum(denom, 1e-9), out=sim[i0:i1])
    np.fill_diagonal(sim, 1.0)
    log(f"  Tanimoto similarity matrix : {n:,} x {n:,} float32 "
        f"({sim.nbytes / 2**20:.0f} MB)")
    return sim


def cluster(sim: np.ndarray, scaffolds: np.ndarray, cutoff: float) -> np.ndarray:
    n = sim.shape[0]
    uf = UnionFind(n)
    for scaffold, idx in pd.Series(range(n)).groupby(scaffolds):
        if scaffold == "":
            continue
        members = list(idx)
        for j in members[1:]:
            uf.union(members[0], j)
    for i0 in range(0, n, STRIP):
        i1 = min(i0 + STRIP, n)
        rows, cols = np.nonzero(sim[i0:i1] >= cutoff)
        rows = rows + i0
        upper = rows < cols
        for a, b in zip(rows[upper], cols[upper]):
            uf.union(int(a), int(b))
    return uf.labels(n)


# ----------------------------------------------------------------------------
# Fold assignment
# ----------------------------------------------------------------------------

def assign_clusters_to_folds(n_act, n_ina, k: int = N_FOLDS) -> np.ndarray:
    """
    Greedy: largest cluster first, each cluster to the fold whose WORST class
    load would grow least. Balancing the two classes separately, rather than
    total size, is what keeps small assays above the per-fold floor - with a
    size-only rule the minority class piles into one fold.
    """
    order = np.argsort(-(n_act + n_ina), kind="stable")
    fold_act = np.zeros(k)
    fold_ina = np.zeros(k)
    target_act = max(n_act.sum() / k, 1e-9)
    target_ina = max(n_ina.sum() / k, 1e-9)
    out = np.empty(len(n_act), dtype=int)
    for i in order:
        cost = np.maximum(
            (fold_act + n_act[i]) / target_act,
            (fold_ina + n_ina[i]) / target_ina,
        )
        best = int(np.argmin(cost))
        out[i] = best
        fold_act[best] += n_act[i]
        fold_ina[best] += n_ina[i]
    return out


def stratified_random_folds(y: np.ndarray, rng: np.random.Generator,
                            k: int = N_FOLDS) -> np.ndarray:
    """Stratified random 5-fold, ignoring structure. Comparison only."""
    fold = np.empty(len(y), dtype=int)
    for cls in (0.0, 1.0):
        idx = np.nonzero(y == cls)[0]
        rng.shuffle(idx)
        fold[idx] = np.arange(len(idx)) % k
    return fold


# ----------------------------------------------------------------------------
# Distance to the training set
# ----------------------------------------------------------------------------

def distances_to_train(sim: np.ndarray, test_idx: np.ndarray,
                       train_idx: np.ndarray, k: int = N_NEIGHBOURS):
    """
    Returns (d_nearest, d_mean_k): Tanimoto distance to the single nearest
    training compound, and the mean distance to the k nearest.
    """
    block = sim[np.ix_(test_idx, train_idx)]
    kk = min(k, block.shape[1])
    part = np.partition(block, -kk, axis=1)[:, -kk:]
    d_nearest = 1.0 - block.max(axis=1)
    d_mean_k = 1.0 - part.mean(axis=1)
    return d_nearest.astype(np.float64), d_mean_k.astype(np.float64)


# ----------------------------------------------------------------------------
# Figure
# ----------------------------------------------------------------------------

COL_RANDOM = "#9aa0a6"
COL_CLUSTER = "#1f6f8b"
COL_GUARD = "#c23b22"


def make_figure(dist: pd.DataFrame, n_assays: int, path: Path) -> dict:
    """
    Panel A is the whole distribution; panel B is the near tail.

    Panel A alone would be misleading. This compound set is diverse, so under
    EITHER split most test compounds are already far from training and the two
    distributions sit almost on top of each other - the medians differ by less
    than 0.01. What the cluster split is for is the near tail: the minority of
    test compounds that would otherwise have a close analogue in training and
    could be predicted by memorising it. A tail of a few per cent is invisible
    in a density plot, so panel B shows the cumulative fraction instead, where
    it is the whole story.
    """
    primary = dist[dist["in_primary"]]
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 5.4))

    # --- Panel A: full distribution ----------------------------------------
    ax = axes[0]
    bins = np.linspace(0, 1, 61)
    for split, colour in (("random", COL_RANDOM), ("cluster", COL_CLUSTER)):
        vals = primary.loc[primary["split"] == split, "d_mean3"].to_numpy()
        ax.hist(vals, bins=bins, density=True, histtype="stepfilled",
                alpha=0.35 if split == "random" else 0.55,
                color=colour, edgecolor=colour, linewidth=1.3, zorder=3)
    ax.set_xlabel(f"Mean Tanimoto distance to the {N_NEIGHBOURS} nearest "
                  f"training compounds")
    ax.set_ylabel("Density of test compounds")
    ax.set_title("A  Whole distribution: the two splits barely differ",
                 fontsize=10, loc="left")
    ax.grid(alpha=0.25, lw=0.5)
    ax.set_xlim(0, 1)

    # --- Panel B: the near tail, cumulative --------------------------------
    ax = axes[1]
    xmax = 0.62
    grid = np.linspace(0, xmax, 250)
    tail = {}
    for split, colour in (("random", COL_RANDOM), ("cluster", COL_CLUSTER)):
        vals = np.sort(primary.loc[primary["split"] == split,
                                   "d_nearest"].to_numpy())
        frac = 100.0 * np.searchsorted(vals, grid, side="right") / len(vals)
        ax.plot(grid, frac, color=colour, lw=2.2, zorder=3)
        ax.fill_between(grid, 0, frac, color=colour, alpha=0.18, zorder=2)
        tail[split] = {f"pct_within_{t:.2f}": round(
            100.0 * float((vals <= t).mean()), 2) for t in (0.3, 0.4, 0.5)}
    ax.axvline(1.0 - SIM_CUTOFF, color=COL_GUARD, lw=1.4, ls="--", zorder=4)

    r40 = tail["random"]["pct_within_0.40"]
    c50 = tail["cluster"]["pct_within_0.50"]
    r50 = tail["random"]["pct_within_0.50"]
    ax.annotate(
        f"{r40:.1f}% of random-split test compounds\n"
        f"have a training neighbour closer than {1 - SIM_CUTOFF:.2f}\n"
        f"(similarity above {SIM_CUTOFF:.2f}).\n"
        f"Under the cluster split, none do.",
        xy=(1 - SIM_CUTOFF, r40), xytext=(0.045, 10.6),
        fontsize=8.5, color="#333333", va="top",
        arrowprops=dict(arrowstyle="->", color="#666666", lw=1.0,
                        connectionstyle="arc3,rad=-0.15"),
    )
    ax.set_xlabel("Tanimoto distance to the single nearest training compound")
    ax.set_ylabel("Cumulative % of test compounds")
    ax.set_title("B  Near tail: where the split actually bites",
                 fontsize=10, loc="left")
    ax.grid(alpha=0.25, lw=0.5)
    ax.set_xlim(0, xmax)
    ax.set_ylim(0, 15)

    n_cluster = int((primary["split"] == "cluster").sum())
    n_random = int((primary["split"] == "random").sum())
    med_c = primary.loc[primary["split"] == "cluster", "d_mean3"].median()
    med_r = primary.loc[primary["split"] == "random", "d_mean3"].median()

    handles = [
        Line2D([], [], color=COL_RANDOM, lw=6, alpha=0.6),
        Line2D([], [], color=COL_CLUSTER, lw=6, alpha=0.75),
        Line2D([], [], color=COL_GUARD, lw=1.4, ls="--"),
    ]
    labels = [
        f"Stratified random 5-fold split, ignoring structure. Comparison only, "
        f"not used for modelling (n={n_random:,} test predictions; "
        f"median panel A {med_r:.3f}; {r50:.1f}% within 0.50 in panel B)",
        f"Cluster-held-out 5-fold split, used for modelling from Step 03 on "
        f"(n={n_cluster:,} test predictions; median panel A {med_c:.3f}; "
        f"{c50:.1f}% within 0.50 in panel B)",
        f"Guaranteed floor: no test compound is within "
        f"{1.0 - SIM_CUTOFF:.2f} of any training compound of its own assay, "
        f"by construction",
    ]
    fig.legend(handles, labels, fontsize=8.5, loc="lower center", ncol=1,
               frameon=True, framealpha=0.95, bbox_to_anchor=(0.5, -0.005))

    fig.suptitle(
        "Step 02 - did the split do what it was meant to?\n"
        f"Distance from each test compound to its own assay's training set, "
        f"pooled over {n_assays} locked assays x {N_FOLDS} folds; "
        f"{primary['block'].nunique():,} distinct compounds",
        fontsize=11,
    )
    fig.tight_layout(rect=(0, 0.17, 1, 0.99))
    fig.subplots_adjust(wspace=0.26)
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return tail


# ----------------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------------

def main() -> int:
    ap = argparse.ArgumentParser(description="Step 02 - splits")
    ap.add_argument("--cutoff", type=float, default=SIM_CUTOFF,
                    help="similarity cutoff joining compounds into one cluster")
    args = ap.parse_args()
    cutoff = float(args.cutoff)

    OUT_DIR.mkdir(exist_ok=True)
    log = Log(OUT_DIR / "step02_splits.log")
    log(f"Step 02 - splits        started {utc_now()}")
    log(f"  cutoff {cutoff:.2f}   folds {N_FOLDS}   seed {RANDOM_SEED}")
    log()

    log("Inputs from Step 01")
    blocks, fps, structures, lock, balance = load_step01()
    primary_ids = [str(a) for a in lock["primary_assay_list"]["assay_ids"]]
    log(f"  compounds                           : {len(blocks):,}")
    log(f"  locked primary assays               : {len(primary_ids)}")
    log()

    log("Labels")
    labels = rebuild_labels(blocks, log)
    check_labels(labels, balance, log)
    assay_cols = [c for c in labels.columns
                  if ((labels[c] == 1.0).sum() + (labels[c] == 0.0).sum()) > 0]
    log(f"  assays with usable labels           : {len(assay_cols)}")
    log()

    log("Scaffolds")
    scaffolds = murcko_scaffolds(structures, log)
    log()

    log("Clustering")
    sim = similarity_matrix(fps, log)
    clusters = cluster(sim, scaffolds, cutoff)
    sizes = pd.Series(clusters).value_counts()
    log(f"  cutoff                              : {cutoff:.2f}")
    log(f"  clusters                            : {len(sizes):,}")
    log(f"  largest cluster                     : {int(sizes.iloc[0]):,} compounds "
        f"({100 * sizes.iloc[0] / len(blocks):.1f}% of the set)")
    log(f"  singletons                          : {int((sizes == 1).sum()):,}")

    alt = {}
    for c in SIM_CUTOFF_ALTERNATIVES:
        lab = clusters if abs(c - cutoff) < 1e-9 else cluster(sim, scaffolds, c)
        s = pd.Series(lab).value_counts()
        alt[f"{c:.2f}"] = {
            "n_clusters": int(len(s)),
            "largest_cluster": int(s.iloc[0]),
            "largest_cluster_pct_of_set": round(100 * s.iloc[0] / len(blocks), 2),
            "singletons": int((s == 1).sum()),
        }
    log("  cutoff sensitivity (clusters / largest cluster as % of set):")
    for c, v in alt.items():
        log(f"    {c}  {v['n_clusters']:6,}  {v['largest_cluster_pct_of_set']:5.1f}%")
    log()

    log("Splits")
    rng = np.random.default_rng(RANDOM_SEED)
    split_rows = []
    dist_rows = []
    per_assay = []
    guarantee_worst = 0.0

    for assay in assay_cols:
        y_all = labels[assay].to_numpy(dtype=float)
        mask = ~np.isnan(y_all)
        idx = np.nonzero(mask)[0]
        y = y_all[idx]
        in_primary = assay in primary_ids

        cl = clusters[idx]
        frame = pd.DataFrame({
            "cluster": cl,
            "act": (y == 1.0).astype(int),
            "ina": (y == 0.0).astype(int),
        })
        grouped = frame.groupby("cluster")[["act", "ina"]].sum()
        fold_of_cluster = assign_clusters_to_folds(
            grouped["act"].to_numpy(float), grouped["ina"].to_numpy(float)
        )
        mapping = dict(zip(grouped.index.to_numpy(), fold_of_cluster))
        fold_cluster = np.array([mapping[c] for c in cl], dtype=int)
        fold_random = stratified_random_folds(y, rng)

        for split, fold in (("cluster", fold_cluster), ("random", fold_random)):
            split_rows.append(pd.DataFrame({
                "assay_id": assay,
                "in_primary": in_primary,
                "split": split,
                "inchikey_block_14char": blocks[idx],
                "cluster_id": cl,
                "fold": fold,
                "label_active": y.astype(int),
            }))
            for f in range(N_FOLDS):
                te = idx[fold == f]
                tr = idx[fold != f]
                if len(te) == 0 or len(tr) == 0:
                    continue
                d_nn, d_mk = distances_to_train(sim, te, tr)
                if split == "cluster":
                    guarantee_worst = max(guarantee_worst, float(1.0 - d_nn.min()))
                dist_rows.append(pd.DataFrame({
                    "assay_id": assay,
                    "in_primary": in_primary,
                    "split": split,
                    "fold": f,
                    "block": blocks[te],
                    "d_nearest": d_nn,
                    "d_mean3": d_mk,
                }))

        act = np.array([int(((y == 1.0) & (fold_cluster == f)).sum())
                        for f in range(N_FOLDS)])
        ina = np.array([int(((y == 0.0) & (fold_cluster == f)).sum())
                        for f in range(N_FOLDS)])
        size = act + ina
        per_assay.append({
            "assay_id": assay,
            "in_primary": in_primary,
            "n_compounds": int(len(idx)),
            "n_clusters": int(len(grouped)),
            "largest_cluster": int((grouped["act"] + grouped["ina"]).max()),
            "min_actives_in_a_test_fold": int(act.min()),
            "min_inactives_in_a_test_fold": int(ina.min()),
            "fold_size_min": int(size.min()),
            "fold_size_max": int(size.max()),
            "meets_per_fold_floor": bool(act.min() >= FLOOR_PER_FOLD
                                         and ina.min() >= FLOOR_PER_FOLD),
        })

    splits = pd.concat(split_rows, ignore_index=True)
    dist = pd.concat(dist_rows, ignore_index=True)
    per_assay = pd.DataFrame(per_assay)
    log(f"  assays split                        : {len(per_assay)}")
    log(f"  split assignments written           : {len(splits):,} rows")
    log()

    # --- Checks -------------------------------------------------------------
    log("Checks")

    leak = (
        splits.groupby(["assay_id", "split", "inchikey_block_14char"])["fold"]
        .nunique().max()
    )
    log(f"  a compound never appears in two folds of one split : "
        f"{'OK' if leak == 1 else 'FAILED'}")
    if leak != 1:
        raise Fail("a connectivity block was assigned to more than one fold")

    spread = (
        splits[splits["split"] == "cluster"]
        .groupby(["assay_id", "cluster_id"])["fold"].nunique().max()
    )
    log(f"  a cluster never straddles two folds                : "
        f"{'OK' if spread == 1 else 'FAILED'}")
    if spread != 1:
        raise Fail("a cluster was split across folds")

    scaffold_of = pd.Series(scaffolds, index=blocks)
    cl_split = splits[splits["split"] == "cluster"].copy()
    cl_split["scaffold"] = scaffold_of.loc[
        cl_split["inchikey_block_14char"]].to_numpy()
    named = cl_split[cl_split["scaffold"] != ""]
    scaf_spread = named.groupby(["assay_id", "scaffold"])["fold"].nunique().max()
    log(f"  a scaffold never straddles two folds               : "
        f"{'OK' if scaf_spread == 1 else 'FAILED'}")
    if scaf_spread != 1:
        raise Fail("a Murcko scaffold was split across folds")

    held = guarantee_worst < cutoff + 1e-6
    log(f"  worst train-to-test similarity, cluster split      : "
        f"{guarantee_worst:.4f}  (< {cutoff:.2f}: {'OK' if held else 'FAILED'})")
    if not held:
        raise Fail("the minimum-distance guarantee does not hold")

    floor_ok = per_assay[per_assay["in_primary"]]["meets_per_fold_floor"]
    log(f"  locked assays meeting the per-fold floor           : "
        f"{int(floor_ok.sum())} of {len(floor_ok)}")
    if not floor_ok.all():
        bad = per_assay[per_assay["in_primary"] & ~per_assay["meets_per_fold_floor"]]
        for row in bad.itertuples():
            log(f"    assay {row.assay_id}: worst fold has "
                f"{row.min_actives_in_a_test_fold} actives, "
                f"{row.min_inactives_in_a_test_fold} inactives")
    log()

    # --- Distances ----------------------------------------------------------
    log("Distance to the training set, locked assays only")
    p = dist[dist["in_primary"]]
    tbl = p.groupby("split")[["d_nearest", "d_mean3"]].describe(
        percentiles=[0.05, 0.5, 0.95])
    for split in ("random", "cluster"):
        s = p[p["split"] == split]
        log(f"  {split:8s} n={len(s):>7,}  "
            f"nearest: median {s['d_nearest'].median():.3f} "
            f"5th {s['d_nearest'].quantile(0.05):.3f}   "
            f"mean-of-{N_NEIGHBOURS}: median {s['d_mean3'].median():.3f} "
            f"5th {s['d_mean3'].quantile(0.05):.3f}")
    shift = (p[p["split"] == "cluster"]["d_mean3"].median()
             - p[p["split"] == "random"]["d_mean3"].median())
    log(f"  median shift, random -> cluster     : +{shift:.3f} Tanimoto distance")
    log()

    # --- Outputs ------------------------------------------------------------
    splits.to_csv(OUT_DIR / "splits.csv.gz", index=False, compression="gzip")
    dist.to_csv(OUT_DIR / "test_distances.csv.gz", index=False, compression="gzip")
    per_assay.to_csv(OUT_DIR / "per_assay_split_summary.csv", index=False)
    pd.DataFrame({
        "inchikey_block_14char": blocks,
        "murcko_scaffold_smiles": scaffolds,
        "cluster_id": clusters,
    }).to_csv(OUT_DIR / "clusters.csv", index=False)

    fig_path = OUT_DIR / "fig_step02_split_distance.png"
    near_tail = make_figure(dist, int(per_assay["in_primary"].sum()), fig_path)
    log("Near tail, locked assays only (cumulative % of test compounds)")
    for split in ("random", "cluster"):
        t = near_tail[split]
        log(f"  {split:8s} within 0.30: {t['pct_within_0.30']:5.2f}%   "
            f"within 0.40: {t['pct_within_0.40']:5.2f}%   "
            f"within 0.50: {t['pct_within_0.50']:5.2f}%")
    log()
    log("Outputs")

    summary = {
        "step": "step02_splits",
        "generated_utc": utc_now(),
        "status": "COMPLETE",
        "inputs": {
            "fingerprints": "step01_standardise_audit/fingerprints_morgan_r2_1024.npz",
            "locked_assay_list": "step01_standardise_audit/LOCKED_assay_list.json",
            "assay_table": ASSAY_FILE,
        },
        "design": {
            "folds": N_FOLDS,
            "split_unit": "connected component of the similarity-and-scaffold graph",
            "similarity_cutoff": cutoff,
            "guarantee": (
                f"every test compound is below {cutoff:.2f} Tanimoto similarity "
                f"to every training compound of its own assay, i.e. at least "
                f"{1 - cutoff:.2f} distance, by construction"
            ),
            "scaffold_rule": (
                "compounds sharing a Bemis-Murcko scaffold are forced into one "
                "cluster; acyclic compounds are not grouped together"
            ),
            "per_assay": "split within each assay, not once globally",
            "random_seed": RANDOM_SEED,
            "random_split_use": "comparison for the figure only; not used for modelling",
        },
        "labels": {
            "rebuilt_from": ASSAY_FILE,
            "rule": "one row per connectivity block, first non-null call per assay",
            "verified_against": "step01_standardise_audit/per_assay_class_balance.csv",
            "assays_checked": int(len(balance)),
            "mismatches": 0,
        },
        "scaffolds": {
            "compounds_without_ring_system": int((scaffolds == "").sum()),
            "distinct_scaffolds": int(len(set(scaffolds[scaffolds != ""]))),
        },
        "clustering": {
            "clusters": int(len(sizes)),
            "largest_cluster": int(sizes.iloc[0]),
            "largest_cluster_pct_of_set": round(100 * sizes.iloc[0] / len(blocks), 2),
            "singletons": int((sizes == 1).sum()),
            "cutoff_sensitivity": alt,
        },
        "checks": {
            "compound_in_one_fold_only": True,
            "cluster_not_split_across_folds": True,
            "scaffold_not_split_across_folds": True,
            "worst_train_to_test_similarity": round(guarantee_worst, 4),
            "guarantee_holds": bool(held),
            "locked_assays_meeting_per_fold_floor":
                f"{int(floor_ok.sum())} of {len(floor_ok)}",
        },
        "distance": {
            "definition": (
                f"Tanimoto distance to the nearest training compound, and mean "
                f"distance to the {N_NEIGHBOURS} nearest, as PLAN.md Step 03 "
                f"defines it (unstandardised here)"
            ),
            "locked_assays_only": True,
            **{
                f"{split}_{stat}": round(float(val), 4)
                for split in ("random", "cluster")
                for stat, val in (
                    ("d_nearest_median",
                     p[p["split"] == split]["d_nearest"].median()),
                    ("d_mean3_median", p[p["split"] == split]["d_mean3"].median()),
                    ("d_mean3_p05", p[p["split"] == split]["d_mean3"].quantile(0.05)),
                )
            },
            "median_shift_random_to_cluster": round(float(shift), 4),
            "near_tail_pct_of_test_compounds": near_tail,
            "note": (
                "The medians barely differ because the compound set is diverse: "
                "under either split most test compounds are already far from "
                "training. The cluster split acts on the near tail, which it "
                "removes entirely down to the guaranteed floor."
            ),
        },
        "outputs": {
            "splits": "splits.csv.gz",
            "test_distances": "test_distances.csv.gz",
            "per_assay": "per_assay_split_summary.csv",
            "clusters": "clusters.csv",
            "figure": fig_path.name,
        },
    }
    (OUT_DIR / "step02_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    for name in ("splits.csv.gz", "test_distances.csv.gz",
                 "per_assay_split_summary.csv", "clusters.csv",
                 fig_path.name, "step02_summary.json"):
        log(f"  {OUT_DIR / name}")
    log()
    log(f"Step 02 complete {utc_now()}")
    log.close()
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Fail as exc:
        print(f"\nSTEP 02 FAILED: {exc}", file=sys.stderr)
        sys.exit(2)
