#!/usr/bin/env python3
"""
Step 04, stage 1 - build the Cell Painting feature matrix for the 9,301
compounds carried forward by Step 01.

The released Cell Painting table is keyed by a raw InChI string, not by the
14-character InChIKey block that every later step joins on. Step 01 built that
mapping but did not save it, so it is rebuilt here with exactly the same
standardiser (RDKit LargestFragmentChooser on the InChI-derived mol) and
checked against the counts Step 01 recorded. If the counts disagree the script
stops rather than quietly using a different join.

Read-only with respect to data/. Writes one cached matrix and one report.

Usage:  .venv/bin/python scripts/step04_build_cell_matrix.py
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
from pathlib import Path

import numpy as np
import pandas as pd

CP_FILE = "data/zenodo_7589312/Cell_Painting_Median_Features_Median_doses.csv"
ID_COL = "InChICode_standardised"
DOSE_COL = "Metadata_mmoles_per_liter"
INCHIKEY_BLOCK = 14
FEATURE_PREFIXES = ("Cells_", "Cytoplasm_", "Nuclei_")

COUNT_PROXY = "Cells_Number_Object_Number"
COUNT_ALIASES = ["Cytoplasm_Number_Object_Number", "Nuclei_Number_Object_Number"]

# What Step 01 recorded; the rebuild must reproduce these exactly.
EXPECT = {
    "unique_inchi_seen": 30404,
    "standardised_ok": 30404,
    "cp_unique_blocks": 15409,
    "joined_blocks": 9301,
}

CHUNK = 1000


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


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--project-root", type=Path,
                    default=Path(__file__).resolve().parent.parent)
    args = ap.parse_args()
    root = args.project_root.resolve()
    out = root / "step04_cell_data"
    out.mkdir(parents=True, exist_ok=True)
    log = Log(out / "step04_build_cell_matrix.log")

    from rdkit import Chem, RDLogger
    from rdkit.Chem.MolStandardize import rdMolStandardize
    RDLogger.DisableLog("rdApp.*")

    log("=" * 78)
    log("Step 04 stage 1 - Cell Painting matrix for the 9,301 kept compounds")
    log("=" * 78)
    log(f"  started : {utc_now()}")

    kept = pd.read_csv(root / "step01_standardise_audit"
                       / "standardised_structures.csv")
    kept_blocks = set(kept["inchikey_block_14char"])
    log(f"  compounds carried forward by Step 01 : {len(kept_blocks):,}")

    header = pd.read_csv(root / CP_FILE, nrows=0).columns.tolist()
    feats_all = [c for c in header if c.startswith(FEATURE_PREFIXES)]
    log(f"  columns in the Cell Painting table   : {len(header):,}")
    log(f"  morphology feature columns           : {len(feats_all):,}")
    log(f"  non-feature columns                  : "
        f"{[c for c in header if c not in feats_all]}")

    # --- The two alias columns -------------------------------------------
    # Verified bit-for-bit identical to COUNT_PROXY over all 30,404 rows by
    # scripts/identify_cell_count_column.py. Carrying three copies of one
    # quantity would let max_features='sqrt' draw the cell count three times
    # as often as any other feature, which flatters the full-profile model in
    # exactly the comparison this step exists to make. Removing an exact
    # duplicate column uses no labels and no split, so it is not leakage.
    log()
    log("  Re-checking the alias columns before dropping them:")
    alias_chk = pd.read_csv(root / CP_FILE, usecols=[COUNT_PROXY] + COUNT_ALIASES)
    identical = {a: bool(alias_chk[COUNT_PROXY].equals(alias_chk[a]))
                 for a in COUNT_ALIASES}
    for a, v in identical.items():
        log(f"    {a} identical to {COUNT_PROXY}: {v}")
    if not all(identical.values()):
        log("  STOP: an alias column is NOT identical. Re-run the "
            "identification before going on.")
        log.close()
        return 1
    del alias_chk
    feats = [c for c in feats_all if c not in COUNT_ALIASES]
    log(f"  feature columns after de-duplication : {len(feats):,} "
        f"(dropped {len(feats_all) - len(feats)} exact duplicates)")

    # --- Pass 1: standardise every CP identifier --------------------------
    log()
    log("-" * 78)
    log("PASS 1  standardise the Cell Painting identifiers")
    log("-" * 78)
    ids = pd.read_csv(root / CP_FILE, usecols=[ID_COL, DOSE_COL])
    log(f"  rows                : {len(ids):,}")
    log(f"  unique raw InChI    : {ids[ID_COL].nunique():,}")

    chooser = rdMolStandardize.LargestFragmentChooser()
    blocks: list[str | None] = []
    n_fail = 0
    for i, inchi in enumerate(ids[ID_COL].to_numpy()):
        b = None
        if isinstance(inchi, str) and inchi.strip():
            mol = Chem.MolFromInchi(inchi, sanitize=True, removeHs=True)
            if mol is not None:
                try:
                    parent = chooser.choose(mol)
                    if parent is not None and parent.GetNumAtoms():
                        key = Chem.MolToInchiKey(parent)
                        if key and len(key) >= INCHIKEY_BLOCK:
                            b = key[:INCHIKEY_BLOCK]
                except Exception:       # noqa: BLE001 - RDKit raises assorted types
                    b = None
        if b is None:
            n_fail += 1
        blocks.append(b)
        if (i + 1) % 5000 == 0:
            log(f"    standardised {i + 1:,}/{len(ids):,}")
    ids["block"] = blocks
    log(f"  standardised ok     : {len(ids) - n_fail:,}")
    log(f"  failed              : {n_fail:,}")
    log(f"  unique blocks       : {ids['block'].nunique():,}")

    checks = {
        "unique_inchi_seen": int(ids[ID_COL].nunique()),
        "standardised_ok": int(len(ids) - n_fail),
        "cp_unique_blocks": int(ids["block"].nunique()),
    }
    log()
    log("  Agreement with Step 01 (step01_summary.json):")
    bad = []
    for k, v in EXPECT.items():
        if k in checks:
            ok = checks[k] == v
            log(f"    {k:<22} rebuilt {checks[k]:>8,}   Step 01 {v:>8,}   "
                f"{'OK' if ok else 'MISMATCH'}")
            if not ok:
                bad.append(k)

    # --- Rows for the kept compounds --------------------------------------
    hit = ids[ids["block"].isin(kept_blocks)].copy()
    n_blocks = hit["block"].nunique()
    log(f"\n  CP rows whose block is a kept compound : {len(hit):,}")
    log(f"  distinct kept blocks covered           : {n_blocks:,}")
    ok_join = n_blocks == EXPECT["joined_blocks"]
    log(f"    joined_blocks          rebuilt {n_blocks:>8,}   "
        f"Step 01 {EXPECT['joined_blocks']:>8,}   "
        f"{'OK' if ok_join else 'MISMATCH'}")
    if not ok_join:
        bad.append("joined_blocks")

    per_block = hit.groupby("block").size()
    log(f"  kept blocks with more than one CP row  : "
        f"{int((per_block > 1).sum()):,}  "
        f"(Step 01 found 0 genuine replicates among the kept set)")
    missing = sorted(kept_blocks - set(hit['block']))
    log(f"  kept compounds with NO CP row          : {len(missing):,}")

    if bad or (per_block > 1).any() or missing:
        log()
        log("  STOP: the rebuilt join does not match Step 01. "
            "Nothing written. Investigate before continuing.")
        log.close()
        return 1

    log("\n  Join reproduced exactly. One CP row per kept compound.")

    want_rows = set(hit.index.to_numpy().tolist())
    row_to_block = dict(zip(hit.index.to_numpy(), hit["block"].to_numpy()))
    row_to_dose = dict(zip(hit.index.to_numpy(), hit[DOSE_COL].to_numpy()))

    # --- Pass 2: read the features for those rows only --------------------
    log()
    log("-" * 78)
    log("PASS 2  read the morphology features for those rows")
    log("-" * 78)
    pieces: list[np.ndarray] = []
    order: list[str] = []
    seen = 0
    for ci, chunk in enumerate(pd.read_csv(root / CP_FILE, usecols=feats,
                                           chunksize=CHUNK, dtype=np.float32)):
        take = [i for i in chunk.index if i in want_rows]
        if take:
            pieces.append(chunk.loc[take, feats].to_numpy(dtype=np.float32))
            order.extend(row_to_block[i] for i in take)
        seen += len(chunk)
        if (ci + 1) % 5 == 0:
            log(f"    read {seen:,}/{len(ids):,} rows, "
                f"kept {len(order):,}")
    X = np.vstack(pieces)
    blocks_arr = np.array(order, dtype=object)
    log(f"  matrix : {X.shape[0]:,} compounds x {X.shape[1]:,} features "
        f"({X.nbytes / 1e6:.0f} MB float32)")

    # --- What is missing, and what is constant ----------------------------
    log()
    log("-" * 78)
    log("MISSINGNESS AND DEGENERACY  (dataset-wide; the in-fold filter is "
        "fitted on training rows only)")
    log("-" * 78)
    nan_cell = int(np.isnan(X).sum())
    log(f"  NaN cells in the matrix              : {nan_cell:,} "
        f"of {X.size:,} ({100 * nan_cell / X.size:.4f}%)")
    per_cmpd = np.isnan(X).sum(axis=1)
    per_feat = np.isnan(X).sum(axis=0)
    log(f"  compounds with at least one NaN      : "
        f"{int((per_cmpd > 0).sum()):,}")
    log(f"  compounds entirely NaN               : "
        f"{int((per_cmpd == X.shape[1]).sum()):,}")
    log(f"  features with at least one NaN       : "
        f"{int((per_feat > 0).sum()):,}")
    log(f"  features entirely NaN                : "
        f"{int((per_feat == X.shape[0]).sum()):,}")
    if (per_cmpd > 0).sum():
        worst = np.argsort(-per_cmpd)[:5]
        log("  worst-affected compounds:")
        for i in worst:
            if per_cmpd[i]:
                log(f"    {blocks_arr[i]}  {int(per_cmpd[i]):,} NaN features")
    nuniq = np.array([len(np.unique(X[~np.isnan(X[:, j]), j]))
                      for j in range(X.shape[1])])
    log(f"  features constant over all 9,301     : "
        f"{int((nuniq <= 1).sum()):,}")
    const_names = [feats[j] for j in np.where(nuniq <= 1)[0]]
    for c in const_names[:10]:
        log(f"    {c}")

    inf_cells = int(np.isinf(X).sum())
    log(f"  infinite cells                       : {inf_cells:,}")

    j_proxy = feats.index(COUNT_PROXY)
    log(f"\n  cell-count proxy column index        : {j_proxy} "
        f"({COUNT_PROXY})")
    log(f"  its NaN count across the 9,301       : "
        f"{int(np.isnan(X[:, j_proxy]).sum()):,}")

    npz = out / "cell_features_9301.npz"
    np.savez_compressed(
        npz,
        X=X,
        blocks=blocks_arr,
        features=np.array(feats, dtype=object),
        dose=np.array([row_to_dose[i] for i in hit.index.to_numpy()],
                      dtype=np.float64),
        count_proxy_index=np.array([j_proxy]),
    )
    log(f"\n  written : {npz}  ({npz.stat().st_size / 1e6:.0f} MB)")

    summary = {
        "step": "step04_build_cell_matrix",
        "generated_utc": utc_now(),
        "cell_painting_table": CP_FILE,
        "rows_in_table": int(len(ids)),
        "join_checks_vs_step01": {**checks, "joined_blocks": int(n_blocks)},
        "join_expected_step01": EXPECT,
        "join_reproduced_exactly": True,
        "compounds": int(X.shape[0]),
        "features_released": len(feats_all),
        "features_after_alias_drop": len(feats),
        "alias_columns_dropped": COUNT_ALIASES,
        "alias_identical_to_proxy": identical,
        "count_proxy_column": COUNT_PROXY,
        "count_proxy_index": int(j_proxy),
        "nan_cells": nan_cell,
        "compounds_with_any_nan": int((per_cmpd > 0).sum()),
        "compounds_entirely_nan": int((per_cmpd == X.shape[1]).sum()),
        "features_with_any_nan": int((per_feat > 0).sum()),
        "features_constant_overall": int((nuniq <= 1).sum()),
        "features_constant_overall_names": const_names,
        "infinite_cells": inf_cells,
        "output_matrix": str(npz),
    }
    (out / "step04_build_cell_matrix_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8")
    log(f"  written : {out / 'step04_build_cell_matrix_summary.json'}")
    log(f"\n  finished : {utc_now()}")
    log.close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
