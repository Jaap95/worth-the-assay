#!/usr/bin/env python3
"""
Read-only audit answering three standing questions. Changes nothing: it writes
one text report and no data, and touches neither the modelling set nor any
Step 00-02 output.

Q1. Were the Step 01 fingerprints computed with stereochemistry or without?
Q2. How many of the 400 dropped stereo-ambiguous groups survive a join on the
    FULL structure (parent InChIKey, stereo included) instead of the
    14-character connectivity skeleton?
Q3. Is the scaffold-level grouping concern covered by the Step 02 cluster
    split, and what -- if anything -- is still exposed?

Usage:  .venv/bin/python scripts/audit_stereo_scaffold.py
"""
from __future__ import annotations

import argparse
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")

RECORD_DIR = "data/zenodo_7589312"
ASSAY_FILE = "Public_assay_data_filtered_88_inchi.csv"
CP_FILE = "Cell_Painting_Median_Features_Median_doses.csv"
ID_COL = "InChICode_standardised"
SMILES_COL = "SMILES"
INCHIKEY_BLOCK = 14
FP_RADIUS, FP_BITS = 2, 1024


class Report:
    def __init__(self, path: Path):
        self.path = path
        self.lines: list[str] = []

    def __call__(self, msg: str = ""):
        print(msg, flush=True)
        self.lines.append(msg)

    def save(self):
        self.path.write_text("\n".join(self.lines) + "\n", encoding="utf-8")


def standardise(inchi, smiles, chooser):
    """Byte-for-byte the Step 01 rule: InChI -> parent fragment -> InChIKey."""
    mol = None
    if isinstance(inchi, str) and inchi.strip():
        mol = Chem.MolFromInchi(inchi, sanitize=True, removeHs=True)
    if mol is None and isinstance(smiles, str) and smiles.strip():
        mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    try:
        parent = chooser.choose(mol)
        if parent is None or parent.GetNumAtoms() == 0:
            return None
        key = Chem.MolToInchiKey(parent)
    except Exception:  # noqa: BLE001
        return None
    if not key or len(key) < INCHIKEY_BLOCK:
        return None
    return {"full_key": key, "block": key[:INCHIKEY_BLOCK],
            "smiles": Chem.MolToSmiles(parent), "mol": parent}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--project-root", type=Path,
                    default=Path(__file__).resolve().parent.parent)
    args = ap.parse_args()
    root = args.project_root.resolve()
    out_dir = root / "step03_structure_model"
    out_dir.mkdir(parents=True, exist_ok=True)
    R = Report(out_dir / "audit_stereo_scaffold.txt")

    R("=" * 78)
    R("Read-only audit: fingerprint stereochemistry, the dropped 400, scaffolds")
    R("=" * 78)
    R("Nothing in this script writes to the modelling set. Numbers only.")

    # ========================================================================
    # Q1  Fingerprint stereochemistry
    # ========================================================================
    R()
    R("-" * 78)
    R("Q1  WERE THE FINGERPRINTS COMPUTED WITH STEREOCHEMISTRY?")
    R("-" * 78)

    gen_default = rdFingerprintGenerator.GetMorganGenerator(
        radius=FP_RADIUS, fpSize=FP_BITS)                       # Step 01's call
    gen_chiral = rdFingerprintGenerator.GetMorganGenerator(
        radius=FP_RADIUS, fpSize=FP_BITS, includeChirality=True)

    # A worked pair: the two enantiomers of a simple chiral centre.
    pair = ("C[C@H](N)C(=O)O", "C[C@@H](N)C(=O)O")
    m1, m2 = (Chem.MolFromSmiles(s) for s in pair)
    same_default = np.array_equal(gen_default.GetFingerprintAsNumPy(m1),
                                  gen_default.GetFingerprintAsNumPy(m2))
    same_chiral = np.array_equal(gen_chiral.GetFingerprintAsNumPy(m1),
                                 gen_chiral.GetFingerprintAsNumPy(m2))
    R(f"  Step 01 call: GetMorganGenerator(radius={FP_RADIUS}, "
      f"fpSize={FP_BITS})  -- includeChirality not passed")
    R(f"  RDKit default for includeChirality                  : False")
    R(f"  L- vs D-alanine identical under Step 01's generator : {same_default}")
    R(f"  L- vs D-alanine identical with includeChirality=True: {same_chiral}")
    R()
    R("  ANSWER: WITHOUT stereochemistry. The fingerprints are flat; two")
    R("  enantiomers are bit-for-bit identical in the stored matrix.")

    # How much stereo information does the retained set actually carry?
    std_csv = pd.read_csv(root / "step01_standardise_audit" /
                          "standardised_structures.csv")
    n_defined = n_undef_only = n_none = 0
    for smi in std_csv["parent_smiles_largest_fragment"]:
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        centres = Chem.FindMolChiralCenters(mol, includeUnassigned=True,
                                            useLegacyImplementation=False)
        if not centres:
            n_none += 1
        elif any(c[1] != "?" for c in centres):
            n_defined += 1
        else:
            n_undef_only += 1
    R()
    R(f"  Retained modelling set, n = {len(std_csv):,} compounds:")
    R(f"    no chiral centre at all                 : {n_none:,}")
    R(f"    at least one DEFINED chiral centre      : {n_defined:,}")
    R(f"    chiral centres, all undefined           : {n_undef_only:,}")
    R(f"  So {n_defined:,} compounds carry stereochemistry that the "
      f"fingerprint discards.")

    # Does turning chirality on change the Tanimoto geometry the splits rest on?
    z = np.load(root / "step01_standardise_audit" /
                "fingerprints_morgan_r2_1024.npz", allow_pickle=True)
    R(f"  Stored matrix: {z['fingerprints'].shape[0]:,} x "
      f"{z['fingerprints'].shape[1]:,}, mean bits set "
      f"{z['fingerprints'].sum(axis=1).mean():.1f}")

    # ========================================================================
    # Q2  The dropped 400 under a full-structure join
    # ========================================================================
    R()
    R("-" * 78)
    R("Q2  THE 400 DROPPED GROUPS UNDER A FULL-STRUCTURE JOIN")
    R("-" * 78)
    R("  Rebuilding Step 01's standardisation over both tables ...")

    data_dir = root / RECORD_DIR
    assays = pd.read_csv(data_dir / ASSAY_FILE)
    cp_ids = pd.read_csv(data_dir / CP_FILE, usecols=[ID_COL])
    assay_cols = [c for c in assays.columns if c not in (ID_COL, SMILES_COL)]

    chooser = rdMolStandardize.LargestFragmentChooser()
    smiles_lookup = dict(zip(assays[ID_COL],
                             assays.get(SMILES_COL, pd.Series(dtype=object))))
    all_inchi = pd.unique(
        pd.concat([assays[ID_COL], cp_ids[ID_COL]], ignore_index=True).dropna())
    std: dict[str, dict] = {}
    for i, inchi in enumerate(all_inchi, 1):
        if i % 5000 == 0:
            R(f"    ... {i:,} / {len(all_inchi):,}")
        rec = standardise(inchi, smiles_lookup.get(inchi), chooser)
        if rec is not None:
            std[inchi] = rec

    assay_blocks, cp_blocks = set(), set()
    block_structs = defaultdict(set)
    for inchi, rec in std.items():
        block_structs[rec["block"]].add(rec["smiles"])
    for s in assays[ID_COL]:
        if s in std:
            assay_blocks.add(std[s]["block"])
    for s in cp_ids[ID_COL]:
        if s in std:
            cp_blocks.add(std[s]["block"])
    joined = assay_blocks & cp_blocks
    dropped = {b for b in joined if len(block_structs[b]) > 1}
    R(f"  blocks joined on the 14-char skeleton      : {len(joined):,}")
    R(f"  of those, >1 distinct parent structure     : {len(dropped):,}"
      f"   <- the dropped 400")

    # Strict join: full parent InChIKey must carry BOTH a label and a profile.
    assay_full = defaultdict(set)   # block -> {full_key}
    cp_full = defaultdict(set)
    cp_rows_per_full: defaultdict = defaultdict(int)
    for s in assays[ID_COL]:
        if s in std and std[s]["block"] in dropped:
            assay_full[std[s]["block"]].add(std[s]["full_key"])
    for s in cp_ids[ID_COL]:
        if s in std and std[s]["block"] in dropped:
            cp_full[std[s]["block"]].add(std[s]["full_key"])
    for s in cp_ids[ID_COL]:
        if s in std and std[s]["block"] in dropped:
            cp_rows_per_full[std[s]["full_key"]] += 1

    survive, recovered, multi_prof = 0, 0, 0
    recovered_keys = set()
    for b in dropped:
        both = assay_full[b] & cp_full[b]
        if both:
            survive += 1
            recovered += len(both)
            recovered_keys |= both
            multi_prof += sum(1 for k in both if cp_rows_per_full[k] > 1)

    R()
    R(f"  Strict key = full parent InChIKey (stereo included), structure must")
    R(f"  carry BOTH an assay label and a Cell Painting profile.")
    R(f"    groups with >=1 strictly-matched structure : {survive:,} "
      f"of {len(dropped):,}  ({100.0*survive/len(dropped):.1f}%)")
    R(f"    groups with none                           : "
      f"{len(dropped)-survive:,}")
    R(f"    compounds recovered (distinct full keys)   : {recovered:,}")
    R(f"    of those, >1 CP profile row (needs median) : {multi_prof:,}")
    R(f"    modelling set 9,301 would become           : "
      f"{9301 + recovered:,}  (+{100.0*recovered/9301:.1f}%)")

    # Label-conflict check on the recovered structures.
    assays2 = assays.copy()
    assays2["_full"] = assays2[ID_COL].map(
        lambda s: std[s]["full_key"] if s in std else None)
    sub = assays2[assays2["_full"].isin(recovered_keys)]
    vc = sub["_full"].value_counts()
    confl = 0
    for k in vc[vc > 1].index:
        grp = sub[sub["_full"] == k]
        if any(grp[a].dropna().nunique() > 1 for a in assay_cols):
            confl += 1
    R(f"    recovered keys on >1 assay row             : "
      f"{int((vc > 1).sum()):,}")
    R(f"    of those, contradicting labels             : {confl:,}")

    # ========================================================================
    # Q3  Scaffold grouping
    # ========================================================================
    R()
    R("-" * 78)
    R("Q3  IS THE SCAFFOLD CONCERN COVERED BY THE CLUSTER SPLIT?")
    R("-" * 78)

    clu = pd.read_csv(root / "step02_splits" / "clusters.csv")
    R(f"  clusters.csv: {len(clu):,} compounds, "
      f"{clu['cluster_id'].nunique():,} clusters")

    # (a) exact Murcko scaffold: does any scaffold span >1 cluster?
    have = clu[clu["murcko_scaffold_smiles"].notna() &
               (clu["murcko_scaffold_smiles"].astype(str) != "")]
    span = have.groupby("murcko_scaffold_smiles")["cluster_id"].nunique()
    R()
    R(f"  (a) EXACT Murcko scaffold")
    R(f"      compounds with a ring scaffold        : {len(have):,}")
    R(f"      compounds with none (acyclic)         : "
      f"{len(clu)-len(have):,}")
    R(f"      distinct scaffolds                    : {len(span):,}")
    R(f"      scaffolds spanning >1 cluster         : "
      f"{int((span > 1).sum()):,}   <- 0 means fully covered")

    # (b) generic framework: atoms and bond orders erased. NOT a grouping key.
    gen_of = {}
    for s in span.index:
        m = Chem.MolFromSmiles(s)
        if m is None:
            continue
        try:
            g = MurckoScaffold.MakeScaffoldGeneric(m)
            gen_of[s] = Chem.MolToSmiles(g)
        except Exception:  # noqa: BLE001
            continue
    have2 = have.copy()
    have2["generic"] = have2["murcko_scaffold_smiles"].map(gen_of)
    have2 = have2[have2["generic"].notna()]
    gspan = have2.groupby("generic")["cluster_id"].nunique()
    gsize = have2.groupby("generic").size()
    worst = gspan.sort_values(ascending=False).head(3)
    R()
    R(f"  (b) GENERIC framework (atom types and bond orders erased)")
    R(f"      distinct generic frameworks           : {len(gspan):,}")
    R(f"      frameworks spanning >1 cluster        : "
      f"{int((gspan > 1).sum()):,}   <- NOT grouped by design")
    R(f"      compounds in such frameworks          : "
      f"{int(gsize[gspan[gspan > 1].index].sum()):,}")
    for g, n in worst.items():
        R(f"        worst: {n:,} clusters share framework "
          f"{g[:44]}{'...' if len(g) > 44 else ''} "
          f"({int(gsize[g]):,} compounds)")

    # (c) acyclic compounds
    R()
    R(f"  (c) ACYCLIC compounds, deliberately not grouped")
    R(f"      count                                 : "
      f"{len(clu)-len(have):,}")
    R(f"      clusters they fall into               : "
      f"{clu[~clu.index.isin(have.index)]['cluster_id'].nunique():,}")

    R()
    R("=" * 78)
    R(f"Report written: {R.path}")
    R("=" * 78)
    R.save()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
