# Methods

Everything below was fixed before the quantity it governs was computed. Where
a choice was made after seeing a result, this document says so.

Each step is a separate script that writes into a folder named after itself and
stops for review before the next runs. Every script re-derives its inputs'
counts and refuses to write if they disagree with what the previous step
recorded, so the chain is checked rather than assumed. Running order:

```
step00_fetch.py            step04_build_cell_matrix.py   step04d_paper_figure.py
step01_standardise_audit.py  step04a_dose_validation.py   step04e_strict_pairing.py
step02_splits.py           step04_cell_data.py           step04f_all88_sensitivity.py
step03_structure_model.py  step04b_morphology_and_fusion.py  step04g_model_separability.py
step03b_composition_baserate.py  step04c_cytotoxicity_vs_distance.py  verify_report.py
```

---

## 1. Data source and provenance

One public deposit: Zenodo record **7589312**, concept DOI
`10.5281/zenodo.7589312`, record version 2, deposited alongside Seal et al.
(2023) *J. Cheminformatics*, `10.1186/s13321-023-00723-x`. Two files were used:

| File | Bytes | MD5 | SHA-256 (first 16) |
|---|---|---|---|
| `Public_assay_data_filtered_88_inchi.csv` | 2,757,482 | `a52895a6a8480d25343d7e7b6fdbcc24` | `664ba2cbbb24b58d` |
| `Cell_Painting_Median_Features_Median_doses.csv` | 1,104,076,881 | `635daafefd295b1a48aeb19fc7674d55` | `64c6a7a85d53c29c` |

Zenodo publishes MD5 only. The expected MD5 and size were pinned in
`step00_fetch.py` from the record as read on 2026-12-15, re-read from the API
at run time, and both had to agree with the downloaded bytes before the file
was accepted. SHA-256 was computed locally so later steps could pin something
stronger. Both files were then set to mode `0444`, read-only to every later
step. Full manifest: `step00_fetch/manifest.json`.

**Two released files were deliberately not used**:
`Public_CP_filtered_9876.csv` and `Public_Mfp_filtered_9876.csv`. Both were
feature-selected across the whole dataset before release, which would leak
test-set information into the morphology arm. The full
`Cell_Painting_Median_Features_Median_doses.csv` was used instead, and every
preprocessing step below is fitted inside the training fold.

---

## 2. Standardisation, joining and the stereoisomer drop

Structures arrive as InChI in both tables. Each was parsed with RDKit, reduced
to its **largest fragment** (`rdMolStandardize.LargestFragmentChooser`), and
re-keyed. 30,404 unique InChI were seen and all 30,404 standardised; 114 inputs
had more than one fragment.

**Join key: the 14-character InChIKey connectivity block.** This ignores
stereochemistry and protonation, which is what makes the stereoisomer problem
below visible rather than silent.

- Assay table: 9,876 released rows → 9,701 unique blocks (175 rows merged into
  a shared block).
- Cell Painting table: 30,404 rows → 15,409 unique blocks.
- Intersection: **9,301 blocks**. No assay block was missing from Cell
  Painting; 5,708 Cell Painting blocks had no assay label.

**Multiple profiles per block.** 400 of the 9,701 assay blocks carried more
than one Cell Painting profile (up to 16). None were genuine replicates of an
identical parent structure: every case was a set of **stereoisomers** sharing
one connectivity block. The assay table carries one label per block, so the
label cannot be attributed to a particular isomer. The pre-specified rule was:
identical parent structure including stereochemistry → aggregate by median;
parent structures differing in stereochemistry → **drop**. All 400 blocks fell
into the second case and were dropped (2,427 distinct structures, 575 assay
rows). 20 of the 400 had conflicting assay labels within the block, confirming
the ambiguity was real. **9,301 compounds carried forward.**

**Fingerprints**: Morgan, radius 2, 1,024 bits, computed from the standardised
parent **after** fragment selection, not taken from the released fingerprint
file. They are stereo-blind, so 358 of the 9,301 joined compounds that carry
at least one defined stereocentre are indistinguishable from their mirror
images. This is a known limitation, not a correction applied.

**Cell Painting matrix**: 1,783 released feature columns, of which two
(`Cytoplasm_Number_Object_Number`, `Nuclei_Number_Object_Number`) are bit-identical
to a third and were dropped as aliases, leaving **1,781 features** over all
9,301 joined compounds. No missing and no infinite values. 13 features are
constant across the whole set; these are dropped per fold by a zero-range
check, not globally.

**The cell-count proxy.** The released table holds per-object features
aggregated by median and carries no image-level object count: there is no
`Count_Cells` column. `Cells_Number_Object_Number`, the median object index
within an image, rises monotonically with the number of objects segmented and
is used as a **plate-normalised monotone proxy for cell count**, not a raw
count. The evidence for this identification is in
`step04_cell_data/cell_count_column_evidence.txt`. Step 04a attempted to
validate it against the recorded concentration and **could not**: 90.5% of
recorded concentrations fall within 2% of a single nominal 5 mmol/L value, so
the file has no usable dose range. The verdict recorded was NOT_VALIDATED, and
the proxy is used as a cheap control with that caveat attached.

---

## 3. Assay selection

The 88 assays were screened on **class balance only**, with no model fitted and
no outcome consulted. The pre-specified floor was *at least 20 actives and 20
inactives in a test fold*. Read per test fold at five folds, that is 100 per
class overall. **55 assays passed and were locked** before any model ran; the
locked list is `step01_standardise_audit/LOCKED_assay_list.json`.

The remaining **33 were retained as a pre-specified sensitivity analysis**,
recorded at the same time, and splits were built for all 88. The sensitivity
analysis was run in Step 04f and is reported beside the primary curves, never
in place of them.

**Three compound counts, which are not interchangeable.** A compound is
usually tested in several assays, so these are counts of distinct compounds,
not sums over assays:

| Count | What it is | Where it is the right number |
|---:|---|---|
| **9,301** | the joined set: compounds with both an assay label and a Cell Painting profile, across **all 88** assays | standardisation, the join, the stereoisomer drop, the fingerprint and cell-feature matrices, clustering |
| **9,112** | distinct compounds appearing in the **55 locked** assays | anything described as the primary analysis; this is the number the report's results rest on |
| **9,103** | of those, the ones falling inside the **six reported bands** (distance ≥ 0.50) | the four curves, every band estimate, every paired comparison |

The 33 held-back assays contain 3,968 distinct compounds, of which 189 appear
in no locked assay; those 189 are the only compounds that enter the Step 04f
sensitivity analysis without also being in the primary one.

Counting compound-by-assay pairs instead gives **42,710 held-out test
predictions** on the primary split, which is the figure quoted under the main
figure. It is larger than 9,112 because most compounds are tested more than
once.

Had the floor been read on the overall counts rather than per fold, 86 assays
would have passed. The per-fold reading is the stricter one and was the one
written down first.

**A discrepancy with the source, recorded not corrected**: the released table
does not match the published description of its own filtering. Seal et al.
describe removing assays with fewer than 100 minority-class compounds; the
released table contains minority classes as small as 25. Prevalence in the
release was manufactured by downsampling the majority class to a **3:1 cap**
(50 of 88 assays sit exactly at 3.00). Consequently **no prevalence-dependent
metric is reported anywhere**: no raw accuracy, no precision-recall AUC.

---

## 4. Splitting

Splits are built **within each assay**, not once globally, because the question
is about each assay's own applicability domain.

**Cluster-held-out 5-fold (primary).** Compounds are joined into clusters by
the connected components of a graph with an edge wherever either holds:

1. Tanimoto similarity on the 1,024-bit Morgan fingerprints is **≥ 0.60**, or
2. the two compounds share a **Bemis–Murcko scaffold**. Compounds with no ring
   system (36 of 9,301) are *not* grouped together on that basis.

Whole clusters are assigned to folds, so a cluster is never split. Over the
9,301 compounds this gives 6,353 clusters, the largest holding 295 compounds
(3.17% of the set) and 5,146 singletons. Cutoff sensitivity was checked at 0.50
and 0.55 and recorded; 0.60 was the pre-specified value and was kept.

**The guarantee this buys**: every test compound is below 0.60 Tanimoto
similarity to *every* training compound of its own assay (at least 0.40
distance) by construction. Verified: the worst train-to-test similarity
observed is **0.5974**. Also verified: each compound appears in exactly one
fold, no cluster and no scaffold is split across folds, and all 55 locked
assays meet the per-fold floor under the realised split.

**Stratified random 5-fold (comparison only).** Built with the same seed and
used only to show what the contaminated comparison looks like in one figure. No
result in the report rests on it.

Seed `20261215` throughout.

---

## 5. The distance axis

Each test compound carries its Tanimoto distance to the training compounds **of
its own assay and fold**:

- `d_nearest`: distance to the single nearest training compound;
- **`d_mean3`: the mean distance to the three nearest.** This is the axis used
  everywhere in the report.

`d_mean3` is **raw Tanimoto distance, not standardised**. A z-scored variant
(`d_mean3_z_vs_train`, standardised against that fold's training distance
distribution) is computed and stored alongside it, and a companion figure uses
it, but every band edge, every curve and every number in the report is cut on
the raw column.

The axis is kept **continuous and banded**, never thresholded into "in domain"
and "out of domain". Band edges, fixed in advance:

```
0.00 0.40 0.45 0.50 0.55 0.60 0.65 0.70 0.75 1.01
```

**Six bands are reported**: `0.50-0.55`, `0.55-0.60`, `0.60-0.65`,
`0.65-0.70`, `0.70-0.75`, `0.75+`. The bands below 0.50 are omitted from every
estimate because the cluster split leaves almost nothing there (19 compounds
below 0.45, 243 in 0.45–0.50) and what is there comes from a handful of assays,
so there is nothing to hold constant. This omission was decided when the
distribution was first seen, before any model was scored, and is stated here
because it is a post-hoc look at the data even though it is not a look at an
outcome.

---

## 6. Models

One random forest per (assay, split, fold, model). All four models are trained
on **identical splits** and scored on **exactly the same test compounds**: no
compound is dropped for a missing cell feature because there are none, so the
test sets are identical by construction rather than by intersection.

| | Features | n |
|---|---|---|
| **A** structure alone | Morgan r2, 1,024 bits | 1,024 |
| **B** concatenation *(not in the report's figure)* | fingerprint ⧺ all cell features | 2,805 |
| **C** structure + cell count | fingerprint ⧺ the one count proxy | 1,025 |
| **D** morphology alone | cell features only, no structure | ≤1,781 |
| **E** late fusion | *derived*, see below | n/a |

**Hyperparameters, identical for every model and never tuned:**

```
n_estimators      500
max_features      sqrt
min_samples_leaf  1
class_weight      balanced
criterion         gini (scikit-learn default)
random_state      20261215
decision threshold 0.5   (fixed in advance, never chosen on test data)
```

**Per-fold preprocessing, fitted on the training fold only** and applied
unchanged to the test fold:

1. missing cell values → training-fold median (there are none, so this is a
   no-op kept for safety);
2. features with zero range in the training fold → dropped;
3. remaining cell features → standardised by training-fold mean and SD.

Fingerprint bits are used raw. The count proxy enters model C **standardised
the same way**, so C differs from A by exactly one continuous column.

**Model E, late fusion.** The structure forest (A) and the morphology forest
(D) are trained separately and their predicted probabilities averaged:

```
prob_E = (1 - w) * prob_A + w * prob_D ,  w = 0.5 fixed in advance
class call: prob_E >= 0.5
```

Seal et al. (2023) merge by a rule that reads the distance to the training set
and weights accordingly. That rule was **deliberately not used**: distance is
this project's x-axis, so a merge that reads the distance and then changes the
prediction writes the answer into the method. The weight here is a constant
chosen before the fusion was computed; the sweep over `w` in panel B of the
main figure is reported as a sensitivity, not as a fitted value.

**Why B is not in the report's figure.** Concatenating 1,024 binary columns
with 1,781 continuous ones and splitting on `sqrt(2805) ≈ 53` features at a
time lets the continuous features crowd structure out: model B tracked model D
to within 0.008 balanced accuracy in every band and agreed with it on 95.3% of
class calls, while agreeing with A on only 76.2%. It is a morphology model
wearing a fingerprint's label. It is kept in `DECISIONS.md` as that finding and
late fusion replaces it as the fair test of adding morphology.

---

## 7. Metrics

**Balanced accuracy**, the mean of sensitivity and specificity, is the
headline metric, and **MCC** is reported alongside it in the per-assay tables.
AUC is used only where a ranking is the quantity of interest (the cytotoxicity
analysis in Step 04c).

**Raw accuracy and precision-recall AUC are deliberately not reported**:
prevalence in this dataset was manufactured by the 3:1 downsampling cap, so any
prevalence-dependent metric would describe the release's resampling rather than
the models.

---

## 8. The within-assay estimator

Assay size and distance are nearly the same axis: the Pearson correlation
between log10 assay size and median test distance is **−0.94**, because a
larger assay packs its chemical space more densely and its test compounds sit
closer to their own training set. Pooling compounds across assays therefore
mixes a composition change into every band comparison: the nearest bands are a
few large assays seen close up, the furthest draw on all of them. Pooling gives
a decay of −0.031; the within-assay estimate is −0.105.

**Every number in the report is estimated within assay.** The estimator is
weighted least squares of per-compound correctness on band indicators with
**assay fixed effects absorbed**:

- response `y_i` = 1 if the model's class call for compound *i* is correct;
- regressors: one indicator per reported band, plus one indicator per assay;
- weights `w_i = 1 / (2 * n_{a(i), c(i)})`, where `n_{a,c}` is the number of
  compounds of *i*'s own class `c` within *i*'s own assay `a`.

Those weights make each assay contribute equally and, inside each assay, the
actives and the inactives contribute equally. Under that weighting the fitted
band levels are **on the balanced-accuracy scale**: a value of 0.5 is chance.

The six fitted levels are identified only up to a constant (the assay effects
absorb the rest), so they are shifted once, at the end, so that their
weight-weighted average equals the weight-weighted mean of `y`. This fixes the
level without touching any difference between bands, which is what the report
quotes.

The fit is implemented by weighted within-assay demeaning (Frisch–Waugh–Lovell)
so that 400 bootstrap refits are cheap, and is checked on every call path
against a straightforward `pandas` implementation of the same definition; the
worst disagreement observed across five models was 1.5 × 10⁻¹⁴. It was checked
again, independently, in `verify_report.py`, which solves the full dummy-variable
problem with `lstsq` and imports nothing from the analysis code.

**Compounds are never pooled across assays** at any point.

---

## 9. Intervals: the bootstrap

All intervals are **95% percentile intervals from resampling whole assays with
replacement**, never resampling compounds. Resampling compounds would treat
assay-level variation as if it were compound-level noise and give intervals far
too narrow; the assay is the unit that generalises.

```
resamples        400
seed             20261218
unit             the assay, sampled with replacement to the original count
duplicate assays each copy is treated as a distinct assay with its own
                 fixed effect, as a genuine redraw would be
interval         the 2.5th and 97.5th percentiles of the resampled statistic
```

A resample that leaves a band empty contributes nothing to that band; where
this matters (the thinnest bands of the cytotoxicity analysis), the number of
usable resamples is reported and an interval is withheld below 20.

Where the report states a **direction** rather than an interval, such as
"declining in 99.5% of resamples", that is the share of resamples in which the
statistic has the stated sign.

---

## 10. Paired tests and the multiple-testing correction

Curve-level intervals are not a test of whether two models differ, in either
direction. The models are scored on the **same compounds in the same assays**,
so the paired difference is far better determined than either curve alone: two
heavily overlapping curves can still differ reliably, and two separated ones
need not. Wherever the report compares models, it reports the paired quantity.

Two paired procedures are used, and where they disagree the report says so:

1. **Paired difference under the same fixed-effects estimator.** The response
   becomes `correct_model2 − correct_model1` per compound; everything else is
   unchanged. The interval comes from the same whole-assay bootstrap, using the
   same resample draws for every model so the pairing survives resampling.
2. **Per-assay balanced accuracy, differenced within assay**, aggregated by
   **Wilcoxon signed-rank** over assays. For this test only, a cell is used
   only if it holds at least 20 actives and 20 inactives, which is why its
   assay counts are smaller than the curves' (4 to 55 assays per band rather
   than 45 to 55). Zero differences are dropped before the test.

**Correction.** Within each band the three model pairs (A vs C, A vs E, C vs E)
are corrected together by **Holm–Bonferroni**. Holm rather than Bonferroni
because it is uniformly more powerful at the same family-wise error rate, and
family-wise rather than FDR because the question is whether *any* pair
separates. The families are the three pairs within a band; bands are not
corrected across, and the report says which band each surviving comparison
belongs to.

Elsewhere, single pre-specified comparisons are reported uncorrected and
labelled as such: the near-versus-far half test, the cytotoxicity trend, and
the strict-pairing checks in Step 04e.

**Strict pairing (Step 04e).** Where a band-to-band comparison rests on
different sets of assays, the comparison is repeated on assays present in both
sides. This is a robustness check, not a replacement estimator: restricting to
assays present in both halves is itself a selection, and whether an assay
qualifies correlates with distance. Where the strict test and the full-panel
estimate disagree, the report states that the quantity is not well determined
rather than picking one.

---

## 11. Seeds and determinism

```
20261215   fingerprints, clustering, splits, every random forest
20261218   every bootstrap
```

Each script fixes its seeds at the top and no result depends on run order. The
analysis scripts share one module of constants so the steps cannot drift apart;
`verify_report.py` deliberately does not import it, and restates every constant
from this document instead.

---

## 12. Reproducing

Python 3.12.3, with the versions pinned in `requirements.txt`: numpy 2.5.5,
pandas 3.1.2, scipy 1.18.1, scikit-learn 1.10.0, rdkit 2026.9.3,
matplotlib 3.11.2.

```bash
uv venv && uv pip install -r requirements.txt
.venv/bin/python scripts/step00_fetch.py          # ~1.1 GB download, checksums enforced
.venv/bin/python scripts/step01_standardise_audit.py
.venv/bin/python scripts/step02_splits.py
.venv/bin/python scripts/step03_structure_model.py
.venv/bin/python scripts/step03b_composition_baserate.py
.venv/bin/python scripts/step04_build_cell_matrix.py   # rebuilds the 58 MB feature matrix
.venv/bin/python scripts/step04a_dose_validation.py
.venv/bin/python scripts/step04_cell_data.py
.venv/bin/python scripts/step04b_morphology_and_fusion.py
.venv/bin/python scripts/step04c_cytotoxicity_vs_distance.py
.venv/bin/python scripts/step04d_paper_figure.py
.venv/bin/python scripts/step04e_strict_pairing.py
.venv/bin/python scripts/step04f_all88_sensitivity.py
.venv/bin/python scripts/step04g_model_separability.py
.venv/bin/python scripts/verify_report.py
```

The two raw files and the derived feature matrix are **not** in the release
folder: 1.1 GB and 58 MB respectively. `step00_fetch.py` refetches the raw
files and enforces the checksums in section 1; `step04_build_cell_matrix.py`
rebuilds the matrix in about a minute and refuses to write if its join does not
reproduce Step 01's counts exactly.

Fitting cost on 22 cores: Step 04 (models A, B, C over 55 assays) about 105
minutes, Step 04b (model D) about 37 minutes, Step 04f (33 held-back assays)
about 50 minutes. Everything else runs in minutes.
