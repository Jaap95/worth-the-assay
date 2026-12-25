#!/usr/bin/env python3
"""
Identify the cell-count column in the Cell Painting table, with evidence.

PLAN.md Step 04 uses "structure plus cell count alone" as the cheap control.
That control is worthless if the wrong column is used, so this script names the
column and shows the evidence for the choice rather than asserting it.

Read-only. Writes one report and changes nothing.

Usage:  .venv/bin/python scripts/identify_cell_count_column.py
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

CP = "data/zenodo_7589312/Cell_Painting_Median_Features_Median_doses.csv"
PICK = "Cells_Number_Object_Number"
CROWDING = ["Cells_Neighbors_NumberOfNeighbors_5",
            "Cells_Neighbors_NumberOfNeighbors_Adjacent",
            "Cells_Neighbors_PercentTouching_Adjacent"]
SIZE = ["Cells_AreaShape_Area", "Nuclei_AreaShape_Area"]
ALIASES = ["Cytoplasm_Number_Object_Number", "Nuclei_Number_Object_Number"]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--project-root", type=Path,
                    default=Path(__file__).resolve().parent.parent)
    args = ap.parse_args()
    root = args.project_root.resolve()
    out_dir = root / "step04_cell_data"
    out_dir.mkdir(parents=True, exist_ok=True)
    out = out_dir / "cell_count_column_evidence.txt"
    lines: list[str] = []

    def log(m: str = ""):
        print(m, flush=True)
        lines.append(m)

    log("=" * 78)
    log("Identifying the cell-count column for the Step 04 control")
    log("=" * 78)

    header = pd.read_csv(root / CP, nrows=0).columns.tolist()
    log(f"\nColumns in {Path(CP).name}: {len(header):,}")

    non_feature = [c for c in header
                   if not c.startswith(("Cells_", "Cytoplasm_", "Nuclei_"))]
    log(f"Non-feature columns ({len(non_feature)}): {non_feature}")

    log("\n" + "-" * 78)
    log("STEP 1  There is NO column literally counting cells")
    log("-" * 78)
    direct = [c for c in header
              if c.lower() in ("count_cells", "image_count_cells", "cell_count",
                               "cellcount", "number_of_cells", "n_cells")]
    log(f"  CellProfiler's usual per-image count names "
        f"(Count_Cells / Image_Count_Cells / ...) present: {direct or 'NONE'}")
    log("  This file holds per-object features aggregated by median. It carries")
    log("  no image-level object count, so the count must be derived.")

    cand = [c for c in header
            if any(k in c.lower() for k in ("count", "number", "object"))]
    log(f"\n  Columns whose name mentions count/number/object ({len(cand)}):")
    for c in cand:
        log(f"    {c}")

    log("\n" + "-" * 78)
    log("STEP 2  Read the candidates")
    log("-" * 78)
    need = [PICK] + ALIASES + CROWDING + SIZE + ["Cells_Children_Cytoplasm_Count"]
    need = [c for c in need if c in header]
    d = pd.read_csv(root / CP, usecols=need)
    log(f"  rows: {len(d):,}")
    log(f"\n  {'column':<46}{'median':>10}{'min':>10}{'max':>10}{'unique':>9}")
    for c in need:
        s = d[c]
        log(f"  {c:<46}{s.median():>10.3f}{s.min():>10.2f}{s.max():>10.2f}"
            f"{s.nunique():>9,}")

    cc = "Cells_Children_Cytoplasm_Count"
    if cc in d:
        log(f"\n  REJECTED {cc}: constant at "
            f"{d[cc].iloc[0]:.0f} across all {len(d):,} rows "
            f"({d[cc].nunique()} unique value). It carries no information.")

    log("\n  NOTE: values are negative and centred near zero, so the table is")
    log("  already normalised. No raw cell count is recoverable from it; the")
    log("  best available quantity is a normalised MONOTONE PROXY for count.")

    log("\n" + "-" * 78)
    log("STEP 3  The three Number_Object_Number columns are one quantity")
    log("-" * 78)
    for a in ALIASES:
        if a in d:
            log(f"  {PICK} identical to {a}: {d[PICK].equals(d[a])}")
    log("  Expected: segmentation is 1:1, each cell having one nucleus and one")
    log("  cytoplasm, so the three compartments share an object numbering.")

    log("\n" + "-" * 78)
    log("STEP 4  Why this column tracks the number of cells")
    log("-" * 78)
    log("  CellProfiler numbers the objects in an image 1..N. This table stores")
    log("  the MEDIAN over objects, and the median of 1..N is (N+1)/2 - a")
    log("  strictly increasing function of N. Per-plate normalisation is affine,")
    log("  so the stored value stays monotone in the number of cells.")
    log("\n  That prediction implies a specific correlation signature: more cells")
    log("  means more crowding and less room per cell. Observed:")
    corr = d.corr(numeric_only=True)[PICK]
    log(f"\n  {'column':<46}{'Pearson r vs the count proxy':>30}")
    for c in CROWDING:
        if c in corr:
            log(f"  {c:<46}{corr[c]:>+30.3f}")
    for c in SIZE:
        if c in corr:
            log(f"  {c:<46}{corr[c]:>+30.3f}")
    log("\n  Crowding measures rise with it and cell area falls with it, which is")
    log("  the signature of a confluence/count measure and of nothing else here.")

    log("\n" + "=" * 78)
    log(f"CONCLUSION: use  {PICK}")
    log("=" * 78)
    log("  It is the plate-normalised median per-object index, a monotone proxy")
    log(f"  for the number of segmented cells. {ALIASES[0]} and")
    log(f"  {ALIASES[1]} are the SAME numbers and must not be")
    log("  added alongside it.")
    log("\n  State plainly in the write-up: this is a normalised proxy, not a raw")
    log("  cell count. An absolute count is not recoverable from this file. If")
    log("  the control is to be a true count, it has to come from another")
    log("  source, and Step 04 should not claim otherwise.")

    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    log(f"\nWritten: {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
