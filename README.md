# Worth the assay - release

Does Cell Painting morphology rescue bioactivity prediction when chemical structure alone fails on unfamiliar chemistry? It does not. `DRAFT_report.md` is the write-up; `METHODS.md` is the methods section; `DECISIONS.md` is the full running record, including the findings that did not make the report and the questions still open.

## Layout

| Folder | What is in it |
|---|---|
| `scripts/` | every script that was run, in step order |
| `figures/` | every figure; `fig_paper_main.png` is the report's |
| `tables/` | every result table and machine-readable summary |
| `predictions/` | held-out predictions, distances, fingerprints |
| `logs/` | the full run log of every step |

`DRAFT_report.md` is the report; it is the deliverable, and no typeset PDF is included.

**The log paths were normalised.** The logs are the original run output with one edit: the absolute path prefix of the machine the analysis ran on was replaced by `<project>` throughout. That is 645 occurrences, in the 16 files under `logs/` and in three under `tables/` (`step03_structure_model__audit_stereo_scaffold.txt`, `step03b_composition_baserate__step03b_summary.json`, `step04_cell_data__step04_build_cell_matrix_summary.json`). Nothing else in those files was changed, no script reads the paths, and `MANIFEST.json` records the sizes after the rewrite. `scripts/make_release.py` applies the rewrite as it copies, so a rebuild reproduces this folder rather than undoing it; the project tree it is built from keeps the original absolute paths.

## Requirements

[`uv`](https://docs.astral.sh/uv/) is the only prerequisite beyond Python itself. `METHODS.md` section 12 records the environment these results came from, Python 3.12.3 with the versions pinned in `requirements.txt`, and `uv venv` on its own takes whichever interpreter it finds first, so pin it:

```bash
uv venv --python 3.12
uv pip install -r requirements.txt
```

Every command in these pages is written for Linux and macOS. On Windows the interpreter is `.venv\Scripts\python.exe` wherever a page writes `.venv/bin/python`.

## Which scripts run here, and which need the raw data

Two of the 19 scripts run against the shipped files alone:

| Script | What it reads | Raw data |
|---|---|---|
| `scripts/verify_report.py` | the stored predictions and summaries in `predictions/` and `tables/` | not needed |
| `scripts/coverage_pass.py` | `DRAFT_report.md`, and nothing else | not needed |

`verify_report.py` resolves every input in either layout: the project tree, where a file sits at `<step>/<name>`, or this folder, where the same file is gathered flat into `predictions/`, `tables/`, `logs/` or `figures/` as `<step>__<name>`.

The other 17 do not. They look only for `<step>/<name>`, a directory that exists once the pipeline has run and that a clone of this folder does not have, so running one here raises `FileNotFoundError` on a path that was never shipped. They are here as the record of what was run; reproducing them means the whole chain from the raw data, in the order `METHODS.md` section 12 gives, starting with a 1.1 GB download.

**Redrawing the main figure is one of those.** `scripts/step04d_paper_figure.py` builds `figures/fig_paper_main.png` from `step04_cell_data/predictions.csv.gz`, which is in this folder as `predictions/step04_cell_data__predictions.csv.gz`, under a name the script does not look for. The numbers behind the figure need no script at all: `tables/step04d_paper_figure__paper_figure_curves.csv` holds the four curves, `tables/step04d_paper_figure__fusion_weight_sweep.csv` the weight sweep drawn in panel B, and `tables/step04d_paper_figure__per_band_counts.csv` the counts under each band.

## Reading order

1. `DRAFT_report.md` - the findings.
2. `METHODS.md` - how every number was produced.
3. `tables/verification__claim_table.csv` - all 75 claims in the report, each with its stated value, the independently recomputed value, and whether they match. The run log is `logs/verification__verification.log`.
4. `tables/verification__coverage_table.csv` - the report walked one sentence at a time, each marked checked (with the claim ids that test it), not-a-claim, or unchecked. Of its 64 sentences, 49 are checked - 19 of those with an untested clause named in the table - and 14 are unchecked. Read it before the claim table's clean result: 75 of 75 says the claims are right, not that the claims cover the report.
5. `DECISIONS.md` - the record of what was decided and why, in order.
6. `PLAN.md` - the design, written before the analysis.

## Verification

`scripts/verify_report.py` recomputes every headline quantity from the stored predictions. It imports nothing from the analysis scripts - not a constant, not an estimator, not a helper - and solves the within-assay fit as a full dummy-variable least squares problem rather than by the demeaning the analysis uses, so agreement is evidence about the report rather than a function agreeing with itself. Run it with:

```bash
uv venv --python 3.12
uv pip install -r requirements.txt
.venv/bin/python scripts/verify_report.py
```

It needs nothing but this folder, and writes its output to a `verification/` directory it creates. At the last run 75 of 75 claims matched. Two of the 75 - the minority-class floor and the 3:1 cap - read the raw released assay table, which is not in this folder; they are reported as unchecked rather than skipped silently. Refetch that file to check them too.

## Coverage

The claim table says the 75 checked claims are right. It does not say they cover the report, because the claim list was built by reading the report - the step at which a sentence can be missed. `tables/verification__coverage_table.csv` is the report walked sentence by sentence so the gap is visible rather than asserted: 14 of 64 sentences are marked unchecked, and 19 more are checked but carry an untested clause. None of the unchecked ones is a number: they are claims about the literature, generalisations beyond this dataset, interpretations, a procedural assurance and source metadata - the kind of sentence no numerical check reaches, and which a reader should weigh as argument rather than as measurement. The first pass did find four sentences whose numbers existed in the outputs but were never recomputed; closing those four took five claims, R1j, R2m, R2n, R5s and L5, two of them for the one sentence that makes two separate claims, each re-derived from the stored predictions rather than read back from the step summary that produced it. Rebuild this table with `scripts/coverage_pass.py`.

## Data

The 1.1 GB of raw data and the 56 MB derived feature matrix are not here. `DATA.md` records where they came from, their checksums, how to rebuild them, the upstream licence, and exactly which upstream-derived material this folder does carry.

## Licence

Two kinds of material, two licences. `COPYRIGHT.md` says which applies to which file.

| What | Licence | File |
|---|---|---|
| Code, everything under `scripts/` | Apache License 2.0 | `LICENSE` |
| Data, figures, tables and prose | CC BY 4.0 | `LICENSE-CC-BY-4.0.txt` |

The second is not a free choice. The upstream deposit (Seal et al., Zenodo 10.5281/zenodo.7589312) is **CC-BY-4.0**, and this folder redistributes material derived from it, so that material stays CC-BY-4.0 and carries its attribution. `NOTICE` and `DATA.md` both record it, and `DATA.md` lists exactly what is derived.

---

Built by `scripts/make_release.py` on 2026-12-17: 127 files, 19.4 MB.
