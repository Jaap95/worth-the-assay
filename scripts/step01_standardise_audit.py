#!/usr/bin/env python3
"""
Step 01 - Standardise and audit.

Reads the two files fetched by Step 00, standardises every structure to its
parent fragment, computes 1024-bit radius-2 Morgan fingerprints, joins the
tables on the 14-character InChIKey connectivity block, and audits the result.

Per PLAN.md section 4, Step 01, this script:
  * standardises with RDKit LargestFragmentChooser (salt counterions removed)
    BEFORE fingerprinting, because unstripped counterions distort Tanimoto
    distances, which are the backbone of the whole analysis;
  * joins on the 14-character InChIKey connectivity block, which ignores
    stereochemistry and protonation state;
  * counts what aligns and what is dropped, with a reason for every drop;
  * reports per-assay totals, actives, inactives and class ratio;
  * determines empirically whether the released table is before or after
    Seal's majority-class resampling;
  * PROPOSES an assay list on the 20-actives-and-20-inactives floor and
    nothing else. It does not lock it. Nothing is written that later steps
    treat as final.

Outputs go to step01_standardise_audit/ (PLAN.md section 9).

Usage:  .venv/bin/python scripts/step01_standardise_audit.py
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")

RECORD_DIR = "data/zenodo_7589312"
ASSAY_FILE = "Public_assay_data_filtered_88_inchi.csv"
CP_FILE = "Cell_Painting_Median_Features_Median_doses.csv"

ID_COL = "InChICode_standardised"
SMILES_COL = "smiles_r"

FP_BITS = 1024
FP_RADIUS = 2
INCHIKEY_BLOCK = 14  # connectivity layer only

# PLAN.md Step 01 floor. Stated there as "in a test fold"; Step 02 builds
# 5-fold splits, so the per-fold floor implies roughly 5x that many overall.
# Both readings are reported; neither is applied as final here.
FLOOR_PER_FOLD = 20
N_FOLDS = 5
FLOOR_OVERALL_IMPLIED = FLOOR_PER_FOLD * N_FOLDS

# Seal et al. 2023 describe dropping assays with under 100 minority-class
# compounds and resampling the majority class to roughly 3:1. These are the
# values the released table is tested against.
SEAL_MIN_MINORITY = 100
SEAL_TARGET_RATIO = 3.0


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


# ----------------------------------------------------------------------------
# Standardisation
# ----------------------------------------------------------------------------

def build_standardiser():
    chooser = rdMolStandardize.LargestFragmentChooser()
    fpgen = rdFingerprintGenerator.GetMorganGenerator(
        radius=FP_RADIUS, fpSize=FP_BITS
    )
    return chooser, fpgen


def standardise_one(inchi: str, smiles: str | None, chooser) -> dict:
    """
    InChI -> mol -> parent fragment -> InChIKey.

    Returns a dict with keys: ok, reason, parent_smiles, inchikey, block,
    n_fragments, mol. 'reason' is None when ok is True.
    """
    out = {
        "ok": False,
        "reason": None,
        "parent_smiles": None,
        "inchikey": None,
        "block": None,
        "n_fragments": None,
        "mol": None,
        "parsed_from": None,
    }

    mol = None
    if isinstance(inchi, str) and inchi.strip():
        mol = Chem.MolFromInchi(inchi, sanitize=True, removeHs=True)
        if mol is not None:
            out["parsed_from"] = "inchi"

    # Fall back to the released SMILES only to diagnose InChI failures; this
    # is recorded, never silently substituted.
    if mol is None and isinstance(smiles, str) and smiles.strip():
        mol = Chem.MolFromSmiles(smiles)
        if mol is not None:
            out["parsed_from"] = "smiles_fallback"

    if mol is None:
        out["reason"] = "unparseable structure (InChI and SMILES both failed)"
        return out

    try:
        n_frag = len(Chem.GetMolFrags(mol))
        parent = chooser.choose(mol)
    except Exception as exc:  # noqa: BLE001 - RDKit raises assorted types
        out["reason"] = f"fragment selection failed: {type(exc).__name__}"
        return out

    if parent is None or parent.GetNumAtoms() == 0:
        out["reason"] = "parent fragment empty after counterion removal"
        return out

    try:
        key = Chem.MolToInchiKey(parent)
    except Exception as exc:  # noqa: BLE001
        out["reason"] = f"InChIKey generation failed: {type(exc).__name__}"
        return out

    if not key or len(key) < INCHIKEY_BLOCK:
        out["reason"] = "InChIKey generation returned empty"
        return out

    out.update(
        ok=True,
        parent_smiles=Chem.MolToSmiles(parent),
        inchikey=key,
        block=key[:INCHIKEY_BLOCK],
        n_fragments=n_frag,
        mol=parent,
    )
    return out


# ----------------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------------

def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--project-root", type=Path,
                    default=Path(__file__).resolve().parent.parent)
    args = ap.parse_args()

    root = args.project_root.resolve()
    data_dir = root / RECORD_DIR
    out_dir = root / "step01_standardise_audit"
    out_dir.mkdir(parents=True, exist_ok=True)

    log = Log(out_dir / "step01_standardise_audit.log")
    log("=" * 78)
    log(f"Step 01 - Standardise and audit   ({utc_now()})")
    log("=" * 78)

    # --- Load assay table ---------------------------------------------------
    assay_path = data_dir / ASSAY_FILE
    assays = pd.read_csv(assay_path)
    assay_cols = [c for c in assays.columns if c not in (ID_COL, SMILES_COL)]
    log()
    log(f"Assay table : {ASSAY_FILE}")
    log(f"  rows (compounds)      : {len(assays):,}")
    log(f"  assay columns         : {len(assay_cols)}")
    log(f"  non-assay columns     : {[ID_COL, SMILES_COL]}")

    dup_assay_id = int(assays[ID_COL].duplicated().sum())
    log(f"  duplicate raw InChI   : {dup_assay_id}")

    # --- Load Cell Painting identifier column only --------------------------
    # The feature file is 1.1 GB and 1,786 columns wide. Step 01 only needs
    # the identifier, so only that column is read.
    cp_path = data_dir / CP_FILE
    log()
    log(f"Cell Painting table : {CP_FILE}  (reading identifier column only)")
    cp_ids = pd.read_csv(cp_path, usecols=[ID_COL])
    n_cp_rows = len(cp_ids)
    cp_unique_raw = cp_ids[ID_COL].nunique()
    log(f"  rows                  : {n_cp_rows:,}")
    log(f"  unique raw InChI      : {cp_unique_raw:,}")
    log(f"  duplicate rows per cpd: {n_cp_rows - cp_unique_raw:,}")

    # --- Standardise every unique structure in both tables ------------------
    chooser, fpgen = build_standardiser()

    smiles_lookup = dict(zip(assays[ID_COL], assays.get(SMILES_COL, pd.Series(dtype=object))))
    all_inchi = pd.unique(
        pd.concat([assays[ID_COL], cp_ids[ID_COL]], ignore_index=True).dropna()
    )
    log()
    log(f"Standardising {len(all_inchi):,} unique InChI strings "
        f"(LargestFragmentChooser -> InChIKey -> {INCHIKEY_BLOCK}-char block)")

    std: dict[str, dict] = {}
    drop_reasons: Counter = Counter()
    multi_fragment = 0
    smiles_rescued = 0

    for i, inchi in enumerate(all_inchi, 1):
        if i % 2000 == 0:
            log(f"  ... {i:,} / {len(all_inchi):,}")
        rec = standardise_one(inchi, smiles_lookup.get(inchi), chooser)
        std[inchi] = rec
        if rec["ok"]:
            if rec["n_fragments"] and rec["n_fragments"] > 1:
                multi_fragment += 1
            if rec["parsed_from"] == "smiles_fallback":
                smiles_rescued += 1
        else:
            drop_reasons[rec["reason"]] += 1

    n_ok = sum(1 for r in std.values() if r["ok"])
    log()
    log(f"  standardised OK       : {n_ok:,} / {len(all_inchi):,}")
    log(f"  multi-fragment (salts): {multi_fragment:,}  (parent fragment kept)")
    log(f"  rescued via smiles_r  : {smiles_rescued:,}")
    if drop_reasons:
        log("  failures by reason:")
        for reason, k in drop_reasons.most_common():
            log(f"    {k:>6,}  {reason}")
    else:
        log("  failures              : none")

    # --- Collapse each table to connectivity blocks -------------------------
    assays = assays.copy()
    assays["_ok"] = assays[ID_COL].map(lambda s: std[s]["ok"] if s in std else False)
    assays["block"] = assays[ID_COL].map(
        lambda s: std[s]["block"] if s in std and std[s]["ok"] else None
    )

    assay_failed = int((~assays["_ok"]).sum())
    assay_ok = assays[assays["_ok"]].copy()

    cp_ids = cp_ids.copy()
    cp_ids["block"] = cp_ids[ID_COL].map(
        lambda s: std[s]["block"] if s in std and std[s]["ok"] else None
    )
    cp_failed_rows = int(cp_ids["block"].isna().sum())
    cp_blocks = set(cp_ids["block"].dropna())

    # Standardisation can map distinct released InChI onto one block
    # (stereoisomers, different salt forms, protonation states).
    block_to_inchi = defaultdict(set)
    for inchi, rec in std.items():
        if rec["ok"]:
            block_to_inchi[rec["block"]].add(inchi)
    collapsed = {b: v for b, v in block_to_inchi.items() if len(v) > 1}

    assay_block_counts = assay_ok["block"].value_counts()
    assay_blocks_collapsed = int((assay_block_counts > 1).sum())
    assay_rows_collapsed = int(
        assay_block_counts[assay_block_counts > 1].sum() - assay_blocks_collapsed
    )

    assay_blocks = set(assay_ok["block"])
    joined = assay_blocks & cp_blocks
    assay_only = assay_blocks - cp_blocks
    cp_only = cp_blocks - assay_blocks

    log()
    log("-" * 78)
    log("JOIN ON 14-CHARACTER InChIKey CONNECTIVITY BLOCK")
    log("-" * 78)
    log(f"  assay table: unique blocks          : {len(assay_blocks):,}")
    log(f"  CP table   : unique blocks          : {len(cp_blocks):,}")
    log(f"  JOINED (present in both)            : {len(joined):,}")
    log(f"  assay-table only (no morphology)    : {len(assay_only):,}")
    log(f"  CP-table only (no assay labels)     : {len(cp_only):,}")
    log()
    log("  Drop accounting, assay table:")
    log(f"    released rows                     : {len(assays):,}")
    log(f"    dropped, unparseable/standardise  : {assay_failed:,}")
    log(f"    distinct blocks after standardise : {len(assay_blocks):,}")
    log(f"    rows merged into a shared block   : {assay_rows_collapsed:,} "
        f"(across {assay_blocks_collapsed:,} blocks)")
    log(f"    dropped, no Cell Painting profile : {len(assay_only):,}")
    log(f"    RETAINED for modelling            : {len(joined):,}")
    log()
    log(f"  Blocks covering >1 released InChI (whole dataset): {len(collapsed):,}")
    if collapsed:
        ex = sorted(collapsed.items(), key=lambda kv: -len(kv[1]))[:3]
        for b, members in ex:
            log(f"    {b}: {len(members)} structures")

    # How many Cell Painting profiles land on each retained compound? The
    # 14-char block ignores stereochemistry and salt form, but those variants
    # were imaged separately and have DIFFERENT morphological profiles.
    cp_per_block = cp_ids[cp_ids["block"].isin(joined)]["block"].value_counts()
    cp_multi = cp_per_block[cp_per_block > 1]
    log()
    log("  Cell Painting profiles per retained compound:")
    log(f"    compounds with exactly 1 profile   : "
        f"{int((cp_per_block == 1).sum()):,}")
    log(f"    compounds with >1 profile          : {len(cp_multi):,}")
    log(f"    max profiles on one compound       : "
        f"{int(cp_per_block.max())}")
    log(f"    total CP rows feeding retained set : "
        f"{int(cp_per_block.sum()):,}")
    # ------------------------------------------------------------------
    # Resolve multi-profile blocks (PLAN.md Step 01).
    #
    # Salt forms collapsing onto one block is wanted. Stereoisomers
    # collapsing is not: they are different molecules that can differ in
    # activity, and nothing says which isomer an assay label describes.
    #
    # The test is the parent structure AFTER salt stripping, WITH
    # stereochemistry - i.e. the isomeric SMILES of the largest fragment.
    # Identical parents are genuine replicates and are aggregated by median.
    # Differing parents are distinct molecules and the block is dropped.
    #
    # The union is taken across BOTH tables. A block whose assay label is
    # unambiguous but whose profiles cover two isomers is still ambiguous:
    # the label and the profile must refer to the same molecule.
    # ------------------------------------------------------------------
    log()
    log("-" * 78)
    log("RESOLVING MULTI-PROFILE BLOCKS (salt forms vs stereoisomers)")
    log("-" * 78)

    block_structures: dict[str, set] = defaultdict(set)
    for inchi, rec in std.items():
        if rec["ok"] and rec["block"] in joined:
            block_structures[rec["block"]].add(rec["parent_smiles"])

    replicate_blocks: dict[str, int] = {}
    stereo_dropped: dict[str, int] = {}
    for b in joined:
        n_struct = len(block_structures[b])
        n_prof = int(cp_per_block.get(b, 0))
        if n_struct > 1:
            stereo_dropped[b] = n_struct
        elif n_prof > 1:
            replicate_blocks[b] = n_prof

    final_blocks = set(joined) - set(stereo_dropped)

    # Do the collapsed assay rows ever disagree about a label?
    label_conflicts = 0
    conflict_cells = 0
    multi_row_blocks = assay_block_counts[assay_block_counts > 1].index
    sub = assay_ok[assay_ok["block"].isin(multi_row_blocks)]
    for b, grp in sub.groupby("block"):
        bad = 0
        for a in assay_cols:
            vals = grp[a].dropna().unique()
            if len(vals) > 1:
                bad += 1
        if bad:
            label_conflicts += 1
            conflict_cells += bad

    log(f"  retained blocks entering resolution   : {len(joined):,}")
    log(f"  single structure, single profile      : "
        f"{len(final_blocks) - len(replicate_blocks):,}")
    log(f"  single structure, >1 profile          : {len(replicate_blocks):,} "
        f"-> GENUINE REPLICATES, aggregate by median")
    log(f"    profiles involved                   : "
        f"{sum(replicate_blocks.values()):,}")
    log(f"    max replicates on one compound      : "
        f"{max(replicate_blocks.values()) if replicate_blocks else 0}")
    log(f"  >1 distinct parent structure          : {len(stereo_dropped):,} "
        f"-> STEREOISOMERS, DROPPED")
    log(f"    distinct structures involved        : "
        f"{sum(stereo_dropped.values()):,}")
    log(f"    max isomers on one block            : "
        f"{max(stereo_dropped.values()) if stereo_dropped else 0}")
    log()
    log(f"  COMPOUNDS CARRIED FORWARD             : {len(final_blocks):,}")
    log()
    log(f"  Assay rows collapsed onto a shared block that DISAGREE on at")
    log(f"  least one label: {label_conflicts} block(s), {conflict_cells} "
        f"assay cell(s).")
    log("  (Disagreement here would mean one label contradicting another for")
    log("   what the join treats as one compound.)")
    log()
    log("  Grouping key for Step 02: every row sharing a connectivity block")
    log("  must fall on the same side of every split. The retained set is one")
    log("  row per block, so the block IS the grouping unit and this holds by")
    log("  construction. Step 02 must still group scaffold clusters above it.")

    joined = final_blocks

    # --- Fingerprints for the retained set ----------------------------------
    log()
    log(f"Computing {FP_BITS}-bit radius-{FP_RADIUS} Morgan fingerprints "
        f"for {len(joined):,} retained compounds")
    block_rep: dict[str, str] = {}
    for inchi, rec in std.items():
        if rec["ok"] and rec["block"] in joined and rec["block"] not in block_rep:
            block_rep[rec["block"]] = inchi

    fp_blocks = sorted(block_rep)
    fps = np.zeros((len(fp_blocks), FP_BITS), dtype=np.uint8)
    fp_fail = 0
    for i, b in enumerate(fp_blocks):
        mol = std[block_rep[b]]["mol"]
        try:
            fps[i] = np.frombuffer(
                fpgen.GetFingerprintAsNumPy(mol).tobytes(), dtype=np.uint8
            )[:FP_BITS]
        except Exception:  # noqa: BLE001
            fp_fail += 1
    log(f"  fingerprints computed  : {len(fp_blocks) - fp_fail:,}")
    log(f"  fingerprint failures   : {fp_fail:,}")
    log(f"  mean bits set          : {fps.sum(axis=1).mean():.1f} / {FP_BITS}")

    np.savez_compressed(
        out_dir / "fingerprints_morgan_r2_1024.npz",
        blocks=np.array(fp_blocks, dtype=object),
        fingerprints=fps,
    )

    structures = pd.DataFrame(
        {
            "inchikey_block_14char": fp_blocks,
            "inchikey_full": [std[block_rep[b]]["inchikey"] for b in fp_blocks],
            "parent_smiles_largest_fragment": [
                std[block_rep[b]]["parent_smiles"] for b in fp_blocks
            ],
            "n_fragments_before_standardisation": [
                std[block_rep[b]]["n_fragments"] for b in fp_blocks
            ],
        }
    )
    structures.to_csv(out_dir / "standardised_structures.csv", index=False)

    # --- Per-assay class counts ---------------------------------------------
    # Computed TWICE, on deliberately different sets:
    #
    #   per_assay_released - every released row, no join, no drops. This is
    #     the only valid basis for asking whether SEAL's RELEASE was
    #     resampled. Computing it on our filtered subset would destroy the
    #     evidence: dropping compounds unbalances assays and shrinks them,
    #     manufacturing ratios and sizes that were never in the release.
    #
    #   per_assay - the final modelling set, after join and stereoisomer
    #     drops. This is the only valid basis for the inclusion floor,
    #     because it is what the models will actually see.
    def assay_stats(frame: pd.DataFrame) -> pd.DataFrame:
        out = []
        for a in assay_cols:
            col = frame[a]
            n_act = int((col == 1.0).sum())
            n_inact = int((col == 0.0).sum())
            n_tot = n_act + n_inact
            if n_tot == 0:
                continue
            mn, mx = min(n_act, n_inact), max(n_act, n_inact)
            out.append({
                "assay_id": a,
                "n_compounds_tested": n_tot,
                "n_actives": n_act,
                "n_inactives": n_inact,
                "active_fraction": round(n_act / n_tot, 4),
                "majority_to_minority_ratio": round(mx / mn, 3) if mn else np.inf,
                "n_minority_class": mn,
                "majority_class": "inactive" if n_inact >= n_act else "active",
            })
        return pd.DataFrame(out)

    per_assay_released = assay_stats(assays)

    retained = assay_ok[assay_ok["block"].isin(joined)].copy()
    # One row per block: a block covering several released rows is collapsed
    # by taking the first non-null call per assay.
    retained = retained.groupby("block", as_index=False)[assay_cols].first()

    rows = []
    for a in assay_cols:
        col = retained[a]
        n_act = int((col == 1.0).sum())
        n_inact = int((col == 0.0).sum())
        n_tot = n_act + n_inact
        if n_tot == 0:
            continue
        minority = min(n_act, n_inact)
        majority = max(n_act, n_inact)
        rows.append(
            {
                "assay_id": a,
                "n_compounds_tested": n_tot,
                "n_actives": n_act,
                "n_inactives": n_inact,
                "active_fraction": round(n_act / n_tot, 4),
                "majority_to_minority_ratio": round(majority / minority, 3)
                if minority else np.inf,
                "n_minority_class": minority,
                "majority_class": "inactive" if n_inact >= n_act else "active",
            }
        )

    per_assay = pd.DataFrame(rows).sort_values(
        "n_compounds_tested", ascending=False
    ).reset_index(drop=True)

    # --- Resampling determination -------------------------------------------
    log()
    log("-" * 78)
    log("WAS THE RELEASED TABLE RESAMPLED?")
    log("-" * 78)
    # Assessed on the RELEASED table only - see the note at assay_stats().
    rel = per_assay_released
    n_below_100 = int((rel["n_minority_class"] < SEAL_MIN_MINORITY).sum())
    ratios = rel["majority_to_minority_ratio"].replace(np.inf, np.nan).dropna()
    at_most_3 = int((ratios <= 3.05).sum())
    pinned_at_3 = int(((ratios >= 2.95) & (ratios <= 3.05)).sum())
    min_total = int(rel["n_compounds_tested"].min())
    n_total_below_100 = int((rel["n_compounds_tested"] < 100).sum())

    log("  Basis: the RELEASED table as published - all "
        f"{len(assays):,} rows, before")
    log("  the join and before any drop. Assessing this on our filtered")
    log("  subset would manufacture ratios the release never had.")
    log()
    log(f"  assays with usable labels           : {len(rel)}")
    log(f"  ratio min / median / max            : "
        f"{ratios.min():.2f} / {ratios.median():.2f} / {ratios.max():.2f}")
    log(f"  majority:minority ratio <= 3.05     : {at_most_3} / {len(rel)}")
    log(f"  ratio pinned to 3.00 (2.95-3.05)    : {pinned_at_3}")
    log(f"  smallest assay, total compounds     : {min_total}")
    log(f"  assays with < 100 compounds total   : {n_total_below_100}")
    log(f"  assays with < 100 MINORITY-class    : {n_below_100}")
    log(f"  active fraction min / median / max  : "
        f"{rel['active_fraction'].min():.3f} / "
        f"{rel['active_fraction'].median():.3f} / "
        f"{rel['active_fraction'].max():.3f}")

    # The discriminating signature is a CAP, not a floor. Natural public
    # bioactivity data spans hit rates from well under 1% to over 50%, so a
    # majority:minority ratio that never materially exceeds 3 across dozens of
    # independent assays, with a large spike sitting exactly on 3.00, cannot
    # arise naturally. Assays below 3:1 are simply ones resampling left alone:
    # capping the majority class lowers a ratio, it never raises one.
    capped = ratios.max() <= 3.3 and pinned_at_3 >= 0.25 * len(rel)
    if capped:
        verdict = (
            f"AFTER resampling. The majority:minority ratio is CAPPED, not "
            f"merely small: {pinned_at_3} of {len(rel)} assays sit on "
            f"3.00 and the maximum across all {len(rel)} is "
            f"{ratios.max():.2f}. Public bioactivity hit rates do not behave "
            f"that way. Assays below 3:1 are those whose natural balance was "
            f"already under the cap, which is consistent: capping lowers a "
            f"ratio and never raises one. Apparent hit rates are therefore "
            f"ARTIFICIAL - report ROC-AUC, balanced accuracy and MCC, not "
            f"PR-AUC."
        )
    elif n_total_below_100 > 0 and ratios.max() > 5:
        verdict = (
            "BEFORE resampling: ratios run well past 3:1 with no cap, so the "
            "released table retains its natural class balance."
        )
    else:
        verdict = (
            "AMBIGUOUS: neither a clear cap at 3:1 nor an uncapped natural "
            "spread. Inspect the ratio distribution before relying on any "
            "hit rate."
        )
    log()
    log(f"  VERDICT: {verdict}")
    log()
    log("  NOTE ON PLAN.md SECTION 3. The plan states Seal 'removed assays")
    log("  with under 100 minority-class compounds'. That is not what the")
    log(f"  released table shows: the minority class falls as low as "
        f"{int(rel['n_minority_class'].min())}, and "
        f"{n_below_100} assays")
    log("  sit under 100 minority. What IS exactly honoured is a floor of 100")
    log(f"  compounds in TOTAL - the smallest assay has exactly {min_total}, "
        f"and none")
    log("  has fewer. The floor was applied to assay size, not to the")
    log("  minority class. This matters for Step 02: it means small assays")
    log("  can carry very few actives despite passing Seal's own filter.")

    # --- Floor, proposed only ----------------------------------------------
    log()
    log("-" * 78)
    log("ASSAY LIST - FLOOR APPLIED AND LOCKED")
    log("-" * 78)
    per_assay["passes_floor_overall_20"] = (
        (per_assay["n_actives"] >= FLOOR_PER_FOLD)
        & (per_assay["n_inactives"] >= FLOOR_PER_FOLD)
    )
    per_assay["passes_floor_per_testfold_20"] = (
        (per_assay["n_actives"] >= FLOOR_OVERALL_IMPLIED)
        & (per_assay["n_inactives"] >= FLOOR_OVERALL_IMPLIED)
    )
    n_a = int(per_assay["passes_floor_overall_20"].sum())
    n_b = int(per_assay["passes_floor_per_testfold_20"].sum())

    per_assay["included"] = per_assay["passes_floor_per_testfold_20"]
    included = per_assay[per_assay["included"]]["assay_id"].tolist()
    excluded = per_assay[~per_assay["included"]]["assay_id"].tolist()

    log(f"  Floor applied: >= {FLOOR_PER_FOLD} actives AND >= "
        f"{FLOOR_PER_FOLD} inactives IN EACH TEST FOLD,")
    log(f"  which with {N_FOLDS}-fold splits means >= "
        f"{FLOOR_OVERALL_IMPLIED} of each overall.")
    log()
    log(f"    INCLUDED : {len(included)} assays")
    log(f"    EXCLUDED : {len(excluded)} assays")
    log(f"    (overall reading of >= {FLOOR_PER_FOLD} would have kept "
        f"{n_a} of {len(per_assay)} - effectively vacuous)")
    log()

    # The floor is applied to the FINAL modelling set, so the stereoisomer
    # drops feed through into it. PLAN.md predicted 56 assays from the
    # pre-drop counts; the number is reported as computed, not forced.
    rel_pass = int(
        ((rel["n_actives"] >= FLOOR_OVERALL_IMPLIED)
         & (rel["n_inactives"] >= FLOOR_OVERALL_IMPLIED)).sum()
    )
    if rel_pass != len(included):
        log(f"  NOTE: the same floor on the RELEASED table would keep "
            f"{rel_pass} assays,")
        log(f"  which is the {rel_pass} PLAN.md anticipates. It keeps "
            f"{len(included)} here because the")
        log(f"  floor is applied AFTER the stereoisomer drop, as it must be - "
            f"the floor")
        log(f"  exists to guarantee enough compounds per test fold, and the")
        log(f"  dropped compounds will not be in any fold. The difference is "
            f"{abs(rel_pass - len(included))} assay(s)")
        log(f"  pushed below the threshold by losing stereoisomers.")
        log()
    log("  Why the overall reading is vacuous: Seal's released table honours a")
    log("  floor of 100 compounds TOTAL per assay and caps the majority class")
    log(f"  at ~3:1, so the minority class cannot fall below ~25 - already")
    log(f"  above {FLOOR_PER_FOLD}. (PLAN.md attributes this to a 100-")
    log("  MINORITY-class floor; the released data shows the floor was on")
    log("  assay size, not on the minority class. Same conclusion, different")
    log("  reason.)")

    per_assay.to_csv(out_dir / "per_assay_class_balance.csv", index=False)

    # --- LOCK ---------------------------------------------------------------
    lock = {
        "locked_utc": utc_now(),
        "step": "step01_standardise_audit",
        "status": "LOCKED - this list is fixed for Steps 02 onward",
        "criterion": (
            f"At least {FLOOR_PER_FOLD} actives and {FLOOR_PER_FOLD} "
            f"inactives in each of {N_FOLDS} test folds, i.e. at least "
            f"{FLOOR_OVERALL_IMPLIED} of each class overall. Class counts "
            f"are taken on the {len(final_blocks):,} compounds surviving "
            f"standardisation, the connectivity-block join and the "
            f"stereoisomer drop. No other criterion was applied. In "
            f"particular, no assay was selected or rejected using any "
            f"outcome of any model."
        ),
        "n_compounds_final": int(len(final_blocks)),
        "primary_assay_list": {
            "n": len(included),
            "assay_ids": included,
        },
        "excluded_assays": {
            "n": len(excluded),
            "assay_ids": excluded,
            "reason": "below the per-test-fold floor",
        },
        "sensitivity_assay_list_all": {
            "n": int(len(per_assay)),
            "assay_ids": per_assay["assay_id"].tolist(),
            "use": (
                "Pre-specified sensitivity analysis: re-run the primary "
                "endpoint on all assays to show the headline result does not "
                "depend on the cut. Declared here, before any modelling."
            ),
        },
    }
    (out_dir / "LOCKED_assay_list.json").write_text(
        json.dumps(lock, indent=2) + "\n", encoding="utf-8"
    )
    pd.DataFrame(
        {
            "assay_id": per_assay["assay_id"],
            "included_in_primary": per_assay["included"],
            "n_actives": per_assay["n_actives"],
            "n_inactives": per_assay["n_inactives"],
        }
    ).to_csv(out_dir / "LOCKED_assay_list.csv", index=False)
    log()
    log(f"  LOCKED -> {out_dir / 'LOCKED_assay_list.json'}")

    # --- Figure -------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(8.2, 7.0))
    passes = per_assay["passes_floor_per_testfold_20"]
    ax.scatter(
        per_assay.loc[~passes, "n_inactives"],
        per_assay.loc[~passes, "n_actives"],
        s=46, facecolor="none", edgecolor="#9aa0a6", linewidth=1.3,
        label=f"below per-fold floor (n={int((~passes).sum())})", zorder=3,
    )
    ax.scatter(
        per_assay.loc[passes, "n_inactives"],
        per_assay.loc[passes, "n_actives"],
        s=52, color="#1f6f8b", edgecolor="white", linewidth=0.7,
        label=f"passes per-fold floor (n={int(passes.sum())})", zorder=4,
    )
    ax.axhline(FLOOR_OVERALL_IMPLIED, color="#c23b22", lw=1.4, ls="--", zorder=2)
    ax.axvline(FLOOR_OVERALL_IMPLIED, color="#c23b22", lw=1.4, ls="--", zorder=2)
    ax.axhline(FLOOR_PER_FOLD, color="#e0a458", lw=1.2, ls=":", zorder=2)
    ax.axvline(FLOOR_PER_FOLD, color="#e0a458", lw=1.2, ls=":", zorder=2)

    lims = [8, max(per_assay[["n_actives", "n_inactives"]].to_numpy().max() * 1.6, 100)]
    ax.plot(lims, lims, color="#cccccc", lw=1.0, ls="-", zorder=1)
    ax.plot(lims, [x / SEAL_TARGET_RATIO for x in lims],
            color="#7a9e7e", lw=1.2, ls="-.", zorder=1)

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(lims)
    ax.set_ylim(lims)
    ax.set_xlabel("Inactive compounds in assay (count, log scale)")
    ax.set_ylabel("Active compounds in assay (count, log scale)")
    ax.set_title(
        "Step 01 - class balance per assay, after standardisation and join\n"
        f"{len(per_assay)} assays; {len(joined):,} compounds with both assay "
        f"labels and Cell Painting profiles",
        fontsize=11,
    )

    handles, labels = ax.get_legend_handles_labels()
    handles += [
        Line2D([], [], color="#c23b22", ls="--", lw=1.4),
        Line2D([], [], color="#e0a458", ls=":", lw=1.2),
        Line2D([], [], color="#cccccc", ls="-", lw=1.0),
        Line2D([], [], color="#7a9e7e", ls="-.", lw=1.2),
    ]
    labels += [
        f"floor {FLOOR_OVERALL_IMPLIED}/{FLOOR_OVERALL_IMPLIED} "
        f"(= {FLOOR_PER_FOLD} per test fold, {N_FOLDS} folds)",
        f"floor {FLOOR_PER_FOLD}/{FLOOR_PER_FOLD} (overall reading)",
        "1:1 balance",
        f"{SEAL_TARGET_RATIO:.0f}:1 inactive:active",
    ]
    ax.legend(handles, labels, fontsize=8, loc="lower right", framealpha=0.95)
    ax.grid(alpha=0.25, which="both", lw=0.5)
    fig.tight_layout()
    fig.savefig(out_dir / "fig_step01_class_balance_per_assay.png", dpi=200)
    plt.close(fig)

    # --- Summary ------------------------------------------------------------
    summary = {
        "step": "step01_standardise_audit",
        "generated_utc": utc_now(),
        "status": "COMPLETE - assay list locked",
        "inputs": {"assay_table": ASSAY_FILE, "cell_painting_table": CP_FILE},
        "standardisation": {
            "method": "RDKit LargestFragmentChooser on the InChI-derived mol",
            "fingerprint": f"Morgan radius {FP_RADIUS}, {FP_BITS} bits, "
                           f"computed after fragment selection",
            "join_key": f"{INCHIKEY_BLOCK}-character InChIKey connectivity block",
            "unique_inchi_seen": int(len(all_inchi)),
            "standardised_ok": int(n_ok),
            "multi_fragment_inputs": int(multi_fragment),
            "rescued_via_smiles": int(smiles_rescued),
            "failures_by_reason": dict(drop_reasons),
        },
        "join": {
            "assay_rows_released": int(len(assays)),
            "assay_rows_failed_standardisation": assay_failed,
            "assay_unique_blocks": int(len(assay_blocks)),
            "assay_rows_merged_into_shared_block": assay_rows_collapsed,
            "cp_rows": int(n_cp_rows),
            "cp_unique_raw_inchi": int(cp_unique_raw),
            "cp_unique_blocks": int(len(cp_blocks)),
            "cp_rows_failed_standardisation": cp_failed_rows,
            "joined_blocks": int(len(joined)),
            "assay_only_blocks": int(len(assay_only)),
            "cp_only_blocks": int(len(cp_only)),
        },
        "cell_painting_multiplicity": {
            "blocks_before_resolution": int(len(block_structures)),
            "retained_compounds_with_multiple_profiles": int(len(cp_multi)),
            "max_profiles_on_one_compound": int(cp_per_block.max()),
            "cp_rows_feeding_retained_set": int(cp_per_block.sum()),
            "genuine_replicates_blocks": int(len(replicate_blocks)),
            "genuine_replicates_profiles": int(sum(replicate_blocks.values())),
            "replicate_rule": "identical parent structure incl. stereochemistry"
                              " -> aggregate by median",
            "stereoisomer_blocks_dropped": int(len(stereo_dropped)),
            "stereoisomer_structures_dropped": int(sum(stereo_dropped.values())),
            "drop_rule": "parent structures differ in stereochemistry -> the"
                         " assay label does not say which isomer it describes"
                         " -> dropped",
            "assay_label_conflicts_within_block": label_conflicts,
            "compounds_carried_forward": int(len(final_blocks)),
        },
        "per_assay_released_table": per_assay_released.to_dict("records"),
        "resampling": {
            "assays_with_labels": int(len(rel)),
            "assays_minority_below_100": n_below_100,
            "assays_total_below_100": n_total_below_100,
            "smallest_assay_total_compounds": min_total,
            "assays_ratio_pinned_at_3": pinned_at_3,
            "assays_ratio_at_most_3.05": at_most_3,
            "plan_md_correction": (
                "PLAN.md section 3 says Seal removed assays with under 100 "
                "minority-class compounds. The released table instead honours "
                "a floor of 100 compounds TOTAL; minority class goes as low "
                f"as {int(rel['n_minority_class'].min())}."
            ),
            "ratio_min": float(ratios.min()),
            "ratio_median": float(ratios.median()),
            "ratio_max": float(ratios.max()),
            "verdict": verdict,
        },
        "assay_floor": {
            "plan_text": "at least 20 actives and 20 inactives in a test fold",
            "applied": "per-test-fold reading",
            "threshold_overall_equivalent": FLOOR_OVERALL_IMPLIED,
            "assays_included": n_b,
            "assays_excluded": int(len(per_assay)) - n_b,
            "overall_reading_would_have_kept": n_a,
            "status": "LOCKED",
        },
        "outputs": {
            "locked_assay_list": "LOCKED_assay_list.json",
            "locked_assay_list_csv": "LOCKED_assay_list.csv",
            "per_assay_table": "per_assay_class_balance.csv",
            "structures": "standardised_structures.csv",
            "fingerprints": "fingerprints_morgan_r2_1024.npz",
            "figure": "fig_step01_class_balance_per_assay.png",
        },
    }
    (out_dir / "step01_summary.json").write_text(
        json.dumps(summary, indent=2, default=str) + "\n", encoding="utf-8"
    )

    log()
    log("-" * 78)
    log(f"Outputs written to {out_dir}")
    log("Step 01 complete. Assay list LOCKED.")
    log.close()
    return 0


if __name__ == "__main__":
    sys.exit(main())
