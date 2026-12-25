#!/usr/bin/env python3
"""
make_release.py - assemble a clean, self-contained release folder.

What goes in: every script that was actually run, every figure, every result
table and summary, the prediction files that let the verification be re-run
without refitting anything, and the four documents.

What stays out: the 1.1 GB of raw data and the 58 MB derived feature matrix.
Both are recorded in DATA.md with their sizes and checksums, and both are
rebuildable - the raw files by step00_fetch.py, which enforces those
checksums, and the matrix by step04_build_cell_matrix.py, which refuses to
write if its join does not reproduce Step 01's counts.

Usage:  .venv/bin/python scripts/make_release.py
"""
from __future__ import annotations

import argparse
import hashlib
import json
import shutil
from pathlib import Path

# The absolute path of the machine the analysis ran on appears in the step
# logs and in three summary files. It is rewritten to <project> on the way
# in, so the published folder carries no absolute path and a REBUILD
# REPRODUCES THAT rather than undoing it. README.md states the three numbers
# below; the build checks them, so that sentence cannot quietly go stale.
PATH_PLACEHOLDER = "<project>"
NORMALISE_SUFFIXES = {".log", ".txt", ".json", ".csv"}
NORMALISE_EXPECTED = {"occurrences": 645, "logs": 16, "tables": 3}

EXCLUDE_LARGE = {
    "step04_cell_data/cell_features_9301.npz": (
        "derived Cell Painting matrix, 9,301 x 1,781 float32",
        "rebuild: .venv/bin/python scripts/step04_build_cell_matrix.py"),
}


def find_summary(rel: Path) -> dict:
    """The verification summary, wherever it landed in the release."""
    for c in (rel / "tables" / "verification__verification_summary.json",
              rel / "verification" / "verification_summary.json"):
        if c.exists():
            return json.loads(c.read_text())
    return {}


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--project-root", type=Path,
                    default=Path(__file__).resolve().parent.parent)
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args()
    root = args.project_root.resolve()
    rel = (args.out or root / "release").resolve()
    if rel.exists():
        shutil.rmtree(rel)
    for sub in ("scripts", "figures", "tables", "predictions", "logs"):
        (rel / sub).mkdir(parents=True)

    copied: list[tuple[str, int]] = []
    normalised: dict[str, int] = {}

    def put(src: Path, dst: Path):
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dst)
        name = str(dst.relative_to(rel))
        if dst.suffix in NORMALISE_SUFFIXES:
            try:
                text = dst.read_text(encoding="utf-8")
            except UnicodeDecodeError:
                text = None
            if text is not None and str(root) in text:
                normalised[name] = text.count(str(root))
                dst.write_text(text.replace(str(root), PATH_PLACEHOLDER),
                               encoding="utf-8")
        # the size written, not the size read: the rewrite shortens them
        copied.append((name, dst.stat().st_size))

    # --- documents --------------------------------------------------------
    for name in ("PLAN.md", "DECISIONS.md", "METHODS.md", "DRAFT_report.md",
                 "requirements.txt"):
        if (root / name).exists():
            put(root / name, rel / name)
    # the licence files, if they have been chosen and placed at the root
    lic = next((q for q in (root / "LICENSE", root / "LICENSE.md",
                            root / "LICENSE.txt") if q.exists()), None)
    for name in ("LICENSE", "LICENSE.md", "LICENSE.txt",
                 "LICENSE-CC-BY-4.0.txt", "NOTICE", "COPYRIGHT.md"):
        if (root / name).exists():
            put(root / name, rel / name)
    dual = (root / "COPYRIGHT.md").exists()

    # any typeset version of the report sitting at the project root
    pdfs = sorted(root.glob("*.pdf"))
    for q in pdfs:
        put(q, rel / q.name)
    if not pdfs:
        print("  note: no PDF at the project root; the markdown report is "
              "the deliverable, so this is not a problem.")

    # --- scripts ----------------------------------------------------------
    for p in sorted((root / "scripts").glob("*.py")):
        put(p, rel / "scripts" / p.name)

    # --- step outputs -----------------------------------------------------
    steps = sorted(d for d in root.iterdir()
                   if d.is_dir() and d.name.startswith("step"))
    for d in steps + [root / "verification"]:
        if not d.exists():
            continue
        for p in sorted(d.iterdir()):
            if not p.is_file():
                continue
            key = f"{d.name}/{p.name}"
            if key in EXCLUDE_LARGE:
                continue
            if p.suffix == ".png":
                put(p, rel / "figures" / p.name)
            elif p.suffix == ".log" or p.name.endswith("_preserved.txt"):
                put(p, rel / "logs" / f"{d.name}__{p.name}")
            elif p.name.endswith(".csv.gz"):
                put(p, rel / "predictions" / f"{d.name}__{p.name}")
            elif p.suffix in (".csv", ".json", ".txt"):
                put(p, rel / "tables" / f"{d.name}__{p.name}")
            elif p.suffix == ".npz":
                put(p, rel / "predictions" / f"{d.name}__{p.name}")

    # --- the count-proxy column, so the cytotoxicity claims re-run --------
    big = root / "step04_cell_data" / "cell_features_9301.npz"
    if big.exists():
        import numpy as np
        cz = np.load(big, allow_pickle=True)
        small = rel / "predictions" / "step04_cell_data__cell_count_proxy_9301.npz"
        np.savez_compressed(
            small,
            blocks=cz["blocks"],
            proxy=cz["X"][:, int(cz["count_proxy_index"][0])],
            n_features=np.array([cz["X"].shape[1]]),
            n_compounds_entirely_nan=np.array(
                [int(np.isnan(cz["X"]).all(axis=1).sum())]),
            count_proxy_column=cz["features"][
                int(cz["count_proxy_index"][0])])
        copied.append((str(small.relative_to(rel)), small.stat().st_size))

    # --- a .gitignore for the repo this folder becomes --------------------
    (rel / ".gitignore").write_text("\n".join([
        "# Python",
        ".venv/",
        "__pycache__/",
        "*.py[cod]",
        "",
        "# Refetched raw data: 1.1 GB, see DATA.md. Never commit it.",
        "data/",
        "",
        "# Rebuilt derived matrix: 56 MB, see DATA.md.",
        "step04_cell_data/cell_features_9301.npz",
        "",
        "# Written when you run scripts/verify_report.py in place. The",
        "# committed copy of its output is in tables/ and logs/.",
        "verification/",
        "",
        "# OS and transfer cruft",
        ".DS_Store",
        "Thumbs.db",
        "*:Zone.Identifier",
        "",
    ]), encoding="utf-8")

    # --- what was left out, and how to get it back ------------------------
    man = json.loads((root / "step00_fetch" / "manifest.json").read_text())
    lines = [
        "# Data not included in this release",
        "",
        "Two raw files (1.1 GB) and one derived matrix (56 MB) are left out.",
        "Both are reproducible, and both are pinned by checksum so that a",
        "refetch or a rebuild can be verified rather than trusted.",
        "",
        "## Raw data",
        "",
        f"Zenodo record **{man['source']['record_id']}**, concept DOI "
        f"`{man['source']['concept_doi']}`, record version "
        f"{man['source']['record_version']}.  ",
        f"Deposited with {man['source']['paper_doi']}.",
        "",
        "**Licence of the upstream data: CC-BY-4.0** (`metadata.license` is",
        "`cc-by-4.0`; `access_right` is `open`), read from the Zenodo API",
        "record on 2026-12-17. Redistribution and derivative works are",
        "permitted with attribution. The attribution this release carries:",
        "",
        "> Seal S., Yang H., Trapotsi M. A., Singh S., Carreras-Puigvert J.,",
        "> Spjuth O., Bender A. (2023). *Merging Bioactivity Predictions from",
        "> Cell Morphology and Chemical Fingerprint Models Using Similarity to",
        "> Training Data.* Zenodo. https://doi.org/10.5281/zenodo.7589312 ,",
        "> licensed CC-BY-4.0. *J. Cheminformatics* 15:56,",
        "> https://doi.org/10.1186/s13321-023-00723-x",
        "",
        "Confirm the licence against the record before relying on this: it is",
        "recorded here as read on one date, and a deposit can be revised.",
        "",
        "Refetch with `.venv/bin/python scripts/step00_fetch.py`, which",
        "re-reads the expected MD5 and size from the Zenodo API, compares",
        "both against the downloaded bytes, and refuses to proceed on any",
        "mismatch. It then sets the files read-only (mode 0444).",
        "",
        "| File | Bytes | MD5 | SHA-256 |",
        "|---|---:|---|---|",
    ]
    for f in man["files"]:
        lines.append(f"| `{f['file']}` | {f['size_bytes']:,} | "
                     f"`{f['checksum_md5']}` | `{f['checksum_sha256']}` |")
    lines += [
        "",
        "Destination: `data/zenodo_7589312/`.",
        "",
        "Two further released files were **deliberately not used**: "
        "`Public_CP_filtered_9876.csv` and `Public_Mfp_filtered_9876.csv`. "
        "Both were feature-selected across the whole dataset before release, "
        "which would leak test-set information into the morphology arm.",
        "",
        "## Derived feature matrix",
        "",
    ]
    for key, (what, how) in EXCLUDE_LARGE.items():
        p = root / key
        if p.exists():
            lines += [
                f"`{key}` - {what}.", "",
                f"- bytes: {p.stat().st_size:,}",
                f"- sha256: `{sha256(p)}`",
                f"- {how}", "",
                "The rebuild re-derives the Cell Painting row to InChIKey-block"
                " join from the raw table and asserts it matches "
                "`step01_summary.json`; it refuses to write if the counts "
                "disagree, so the rebuild is verified rather than assumed.",
                "",
            ]
    lines += [
        "## What IS included",
        "",
        "The prediction files under `predictions/` carry every model's "
        "held-out probability and class call for every test compound, with "
        "its distance. They are enough to re-run `scripts/verify_report.py` "
        "and reproduce every number in the report **without** the raw data "
        "and **without** refitting a single forest.",
        "",
        "`step01_standardise_audit__fingerprints_morgan_r2_1024.npz` carries "
        "the 9,301 x 1,024 fingerprint matrix, so the splits and distances "
        "can be rebuilt too.",
        "",
        "## What of the upstream data this release does contain",
        "",
        "The bulk files are out, but the material below is derived from the "
        "Zenodo deposit and is redistributed here under its CC-BY-4.0 "
        "licence, with the attribution above:",
        "",
        "- **the binary assay outcomes** (`label_active`), re-keyed to the "
        "14-character InChIKey connectivity block, in every file under "
        "`predictions/`;",
        "- **the parent structures** as SMILES, in "
        "`tables/step01_standardise_audit__standardised_structures.csv`, "
        "derived by largest-fragment standardisation of the released InChI;",
        "- **one Cell Painting feature column** "
        "(`Cells_Number_Object_Number`, 9,301 values) in "
        "`predictions/step04_cell_data__cell_count_proxy_9301.npz`;",
        "- fingerprints and distances computed from those structures.",
        "",
        "No file here reproduces the 1,781-feature profile matrix or the "
        "released assay table as such.",
        "",
        "`step04_cell_data__cell_count_proxy_9301.npz` carries the one "
        "cell-count column the report's cheap control and its cytotoxicity "
        "analysis use, extracted from the excluded matrix, so those numbers "
        "re-run here as well.",
        "",
        "Two claims cannot be rechecked in this folder: the minority-class "
        "floor and the 3:1 downsampling cap, both of which read the raw "
        "released assay table. `verify_report.py` says so rather than "
        "skipping them silently. Refetch that file to check them.",
        "",
    ]
    (rel / "DATA.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    # --- manifest of the release itself -----------------------------------
    total = sum(n for _, n in copied)
    n_scripts = sum(1 for q, _ in copied if q.startswith("scripts/"))
    vs = find_summary(rel)
    n_claims = vs.get("n_claims", 0)
    n_match = vs.get("n_match", 0)
    cov = {}
    cp = rel / "tables" / "verification__coverage_summary.json"
    if cp.exists():
        cov = json.loads(cp.read_text())
    pdf_line = ("| " + " |<br>| ".join(f"`{q.name}`" for q in pdfs)
                + " | the typeset report |") if pdfs else None
    readme = [
        "# Worth the assay - release",
        "",
        "Does Cell Painting morphology rescue bioactivity prediction when "
        "chemical structure alone fails on unfamiliar chemistry? It does not. "
        "`DRAFT_report.md` is the write-up; `METHODS.md` is the methods "
        "section; `DECISIONS.md` is the full running record, including the "
        "findings that did not make the report and the questions still open.",
        "",
        "## Layout",
        "",
        "| Folder | What is in it |",
        "|---|---|",
        "| `scripts/` | every script that was run, in step order |",
        "| `figures/` | every figure; `fig_paper_main.png` is the report's |",
        "| `tables/` | every result table and machine-readable summary |",
        "| `predictions/` | held-out predictions, distances, fingerprints |",
        "| `logs/` | the full run log of every step |",
        "",
    ] + ([
        f"The report is `DRAFT_report.md`, typeset as `{pdfs[0].name}`.",
        "",
    ] if pdfs else [
        "`DRAFT_report.md` is the report; it is the deliverable, and no "
        "typeset PDF is included.", "",
    ]) + [
        "**The log paths were normalised.** The logs are the original run "
        "output with one edit: the absolute path prefix of the machine the "
        "analysis ran on was replaced by `<project>` throughout. That is "
        f"{NORMALISE_EXPECTED['occurrences']} occurrences, in the "
        f"{NORMALISE_EXPECTED['logs']} files under `logs/` and in three "
        "under `tables/` "
        "(`step03_structure_model__audit_stereo_scaffold.txt`, "
        "`step03b_composition_baserate__step03b_summary.json`, "
        "`step04_cell_data__step04_build_cell_matrix_summary.json`). "
        "Nothing else in those files was changed, no script reads the "
        "paths, and `MANIFEST.json` records the sizes after the rewrite. "
        "`scripts/make_release.py` applies the rewrite as it copies, so a "
        "rebuild reproduces this folder rather than undoing it; the project "
        "tree it is built from keeps the original absolute paths.",
        "",
        "## Requirements",
        "",
        "[`uv`](https://docs.astral.sh/uv/) is the only prerequisite beyond "
        "Python itself. `METHODS.md` section 12 records the environment "
        "these results came from, Python 3.12.3 with the versions pinned in "
        "`requirements.txt`, and `uv venv` on its own takes whichever "
        "interpreter it finds first, so pin it:",
        "",
        "```bash",
        "uv venv --python 3.12",
        "uv pip install -r requirements.txt",
        "```",
        "",
        "Every command in these pages is written for Linux and macOS. On "
        "Windows the interpreter is `.venv\\Scripts\\python.exe` wherever "
        "a page writes `.venv/bin/python`.",
        "",
        "## Which scripts run here, and which need the raw data",
        "",
        f"Two of the {n_scripts} scripts run against the shipped files "
        f"alone:",
        "",
        "| Script | What it reads | Raw data |",
        "|---|---|---|",
        "| `scripts/verify_report.py` | the stored predictions and "
        "summaries in `predictions/` and `tables/` | not needed |",
        "| `scripts/coverage_pass.py` | `DRAFT_report.md`, and nothing "
        "else | not needed |",
        "",
        "`verify_report.py` resolves every input in either layout: the "
        "project tree, where a file sits at `<step>/<name>`, or this "
        "folder, where the same file is gathered flat into `predictions/`, "
        "`tables/`, `logs/` or `figures/` as `<step>__<name>`.",
        "",
        f"The other {n_scripts - 2} do not. They look only for "
        f"`<step>/<name>`, a directory that exists once the pipeline has "
        f"run and that a clone of this folder does not have, so running one "
        f"here raises `FileNotFoundError` on a path that was never shipped. "
        f"They are here as the record of what was run; reproducing them "
        f"means the whole chain from the raw data, in the order "
        f"`METHODS.md` section 12 gives, starting with a 1.1 GB download.",
        "",
        "**Redrawing the main figure is one of those.** "
        "`scripts/step04d_paper_figure.py` builds "
        "`figures/fig_paper_main.png` from "
        "`step04_cell_data/predictions.csv.gz`, which is in this folder as "
        "`predictions/step04_cell_data__predictions.csv.gz`, under a name "
        "the script does not look for. The numbers behind the figure need "
        "no script at all: "
        "`tables/step04d_paper_figure__paper_figure_curves.csv` holds the "
        "four curves, "
        "`tables/step04d_paper_figure__fusion_weight_sweep.csv` the weight "
        "sweep drawn in panel B, and "
        "`tables/step04d_paper_figure__per_band_counts.csv` the counts "
        "under each band.",
        "",
        "## Reading order",
        "",
        "1. `DRAFT_report.md` - the findings.",
        "2. `METHODS.md` - how every number was produced.",
        f"3. `tables/verification__claim_table.csv` - all {n_claims} claims "
        f"in the report, each with its stated value, the independently "
        f"recomputed value, and whether they match. The run log is "
        f"`logs/verification__verification.log`.",
    ] + ([
        f"4. `tables/verification__coverage_table.csv` - the report walked "
        f"one sentence at a time, each marked checked (with the claim ids "
        f"that test it), not-a-claim, or unchecked. Of its "
        f"{cov.get('n_sentences', 0)} sentences, "
        f"{cov.get('counts', {}).get('checked', 0)} are checked - "
        f"{cov.get('n_checked_but_partial', 0)} of those with an untested "
        f"clause named in the table - and "
        f"{cov.get('counts', {}).get('unchecked', 0)} are unchecked. Read "
        f"it before the claim table's clean result: {n_match} of "
        f"{n_claims} says the claims are right, not that the claims cover "
        f"the report.",
    ] if cov else []) + [
        f"{'5' if cov else '4'}. `DECISIONS.md` - the record of what was "
        f"decided and why, in order.",
        f"{'6' if cov else '5'}. `PLAN.md` - the design, written before the "
        f"analysis.",

        "",
        "## Verification",
        "",
        "`scripts/verify_report.py` recomputes every headline quantity from "
        "the stored predictions. It imports nothing from the analysis "
        "scripts - not a constant, not an estimator, not a helper - and "
        "solves the within-assay fit as a full dummy-variable least squares "
        "problem rather than by the demeaning the analysis uses, so "
        "agreement is evidence about the report rather than a function "
        "agreeing with itself. Run it with:",
        "",
        "```bash",
        "uv venv --python 3.12",
        "uv pip install -r requirements.txt",
        ".venv/bin/python scripts/verify_report.py",
        "```",
        "",
        f"It needs nothing but this folder, and writes its output to a "
        f"`verification/` directory it creates. At the last run "
        f"{n_match} of {n_claims} claims matched"
        + (f" and {n_claims - n_match} did not." if n_match != n_claims
           else ".")
        + f" Two of the {n_claims} - the minority-class floor and the 3:1 "
        f"cap - read the raw released assay table, which is not in this "
        f"folder; they are reported as unchecked rather than skipped "
        f"silently. Refetch that file to check them too.",
        "",
    ] + ([
        "## Coverage",
        "",
        f"The claim table says the {n_claims} checked claims are right. It "
        f"does not say they cover the report, because the claim list was "
        f"built by reading the report - the step at which a sentence can be "
        f"missed. `tables/verification__coverage_table.csv` is the report "
        f"walked sentence by sentence so the gap is visible rather than "
        f"asserted: "
        f"{cov.get('counts', {}).get('unchecked', 0)} of "
        f"{cov.get('n_sentences', 0)} sentences are marked unchecked, and "
        f"{cov.get('n_checked_but_partial', 0)} more are checked but carry "
        f"an untested clause. None of the unchecked ones is a number: "
        f"they are claims about the literature, generalisations beyond this "
        f"dataset, interpretations, a procedural assurance and source "
        f"metadata - the kind of sentence no numerical check reaches, and "
        f"which a reader should weigh as argument rather than as "
        f"measurement. The first pass did find four sentences whose numbers "
        f"existed in the outputs but were never recomputed; closing those "
        f"four took five claims, R1j, R2m, R2n, R5s and L5, two of them for "
        f"the one sentence that makes two separate claims, each re-derived "
        f"from the stored predictions rather than read back from the step "
        f"summary that produced it. "
        f"Rebuild this table with `scripts/coverage_pass.py`.",
        "",
    ] if cov else []) + [
        "## Data",
        "",
        "The 1.1 GB of raw data and the 56 MB derived feature matrix are not "
        "here. `DATA.md` records where they came from, their checksums, how "
        "to rebuild them, the upstream licence, and exactly which "
        "upstream-derived material this folder does carry.",
        "",
        "## Licence",
        "",
    ] + ([
        "Two kinds of material, two licences. `COPYRIGHT.md` says which "
        "applies to which file.",
        "",
        "| What | Licence | File |",
        "|---|---|---|",
        "| Code, everything under `scripts/` | Apache License 2.0 | "
        "`LICENSE` |",
        "| Data, figures, tables and prose | CC BY 4.0 | "
        "`LICENSE-CC-BY-4.0.txt` |",
        "",
        "The second is not a free choice. The upstream deposit (Seal et "
        "al., Zenodo 10.5281/zenodo.7589312) is **CC-BY-4.0**, and this "
        "folder redistributes material derived from it, so that material "
        "stays CC-BY-4.0 and carries its attribution. `NOTICE` and "
        "`DATA.md` both record it, and `DATA.md` lists exactly what is "
        "derived.",
    ] if dual else ([
        f"This work: see `{lic.name}`.",
    ] if lic is not None else [
        "No licence file has been added yet, so default copyright applies "
        "and others may not reuse this. Add one before publishing.",
    ]) + [
        "",
        "The upstream data is **CC-BY-4.0** (Seal et al., Zenodo "
        "10.5281/zenodo.7589312). Material derived from it is redistributed "
        "here under that licence; `DATA.md` carries the attribution and "
        "lists what is derived.",
    ]) + [
        "",
        "---",
        "",
        f"Built by `scripts/make_release.py` on "
        f"{__import__('datetime').datetime.now().strftime('%Y-%m-%d')}: "
        f"FILECOUNT files, SIZEMB MB.",
    ]
    (rel / "README.md").write_text("\n".join(readme) + "\n", encoding="utf-8")

    (rel / "MANIFEST.json").write_text(json.dumps(
        {"files": [{"path": p, "bytes": n} for p, n in sorted(copied)],
         "n_files_copied": len(copied), "total_bytes_copied": total,
         "verification": {"n_claims": n_claims, "n_match": n_match},
         "excluded": list(EXCLUDE_LARGE)}, indent=2), encoding="utf-8")

    # every file now exists, generated ones included, so the counts the
    # README quotes are the counts a reader will actually find
    real_files = [q for q in rel.rglob("*") if q.is_file()]
    real_n = len(real_files)
    real_mb = sum(q.stat().st_size for q in real_files) / 1e6
    txt = (rel / "README.md").read_text(encoding="utf-8")
    txt = txt.replace("FILECOUNT", str(real_n)).replace(
        "SIZEMB", f"{real_mb:.1f}")
    (rel / "README.md").write_text(txt, encoding="utf-8")

    # The README's normalisation note states three numbers. Check them
    # against what this build actually rewrote: a note that has drifted is
    # worse than no note, so say so loudly instead of shipping it.
    got = {"occurrences": sum(normalised.values()),
           "logs": sum(1 for q in normalised if q.startswith("logs/")),
           "tables": sum(1 for q in normalised if q.startswith("tables/"))}
    drifted = got != NORMALISE_EXPECTED
    if drifted:
        print("  *** THE README'S NORMALISATION NOTE IS OUT OF DATE ***")
        print(f"      it says   {NORMALISE_EXPECTED}")
        print(f"      this run  {got}")
        print("      Rewrite the note and NORMALISE_EXPECTED together.")
    else:
        print(f"  paths normalised to {PATH_PLACEHOLDER}: "
              f"{got['occurrences']} occurrences in "
              f"{len(normalised)} files, as README.md states")

    print(f"  release at {rel}")
    print(f"  {real_n} files, {real_mb:.1f} MB "
          f"({len(copied)} copied in, {real_n - len(copied)} generated)")
    for sub in sorted(p for p in rel.iterdir() if p.is_dir()):
        n = sum(1 for _ in sub.rglob("*") if _.is_file())
        b = sum(f.stat().st_size for f in sub.rglob("*") if f.is_file())
        print(f"    {sub.name + '/':<16}{n:>4} files{b / 1e6:>9.1f} MB")
    return 1 if drifted else 0


if __name__ == "__main__":
    raise SystemExit(main())
