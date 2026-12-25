# Decisions and findings

Running record of what each step found and what was decided as a result.
PLAN.md holds the design; this file holds everything the data turned up and
every choice made in response to it.

One entry per step, appended as the step completes. Each entry records the
date, what was found, what was decided, and who decided it.

"Claude" below means a choice made by the agent during implementation and
reported to Jaro afterwards. "Jaro" means a choice Jaro made, whether in
conversation or by writing it into PLAN.md. Where a finding is still awaiting
a decision, it says so.

---

## Step 00 — Fetch

**2026-12-15**

### Found

- Zenodo record 7589312 is at **version 2**, and `10.5281/zenodo.7589312` is
  the *concept* DOI, which always resolves to the newest version. A future
  re-versioning would silently change what the analysis ran on.
- Zenodo publishes **MD5 only** for this record. Adequate to detect a
  truncated or corrupted transfer; not tamper-evidence.
- Both files named in PLAN.md section 3 are present with the sizes it claims.

| File | Size (bytes) | MD5 | SHA-256 (computed locally) |
|---|---|---|---|
| `Public_assay_data_filtered_88_inchi.csv` | 2,757,482 | `a52895a6a8480d25343d7e7b6fdbcc24` | `664ba2cbbb24b58d27f07edc3d392deddacf4b7ebf3a99529b0353f2044df950` |
| `Cell_Painting_Median_Features_Median_doses.csv` | 1,104,076,881 | `635daafefd295b1a48aeb19fc7674d55` | `64c6a7a85d53c29c3d690d76bdb39fa2e4eda99cbe4c0fb6ea9a2b53c72d4471` |

### Decided

- **Expected MD5 and size are pinned in the script and also re-read from the
  Zenodo API at run time; both must agree with the downloaded bytes.** A
  silently re-versioned record then fails loudly instead of passing. — Claude
- **SHA-256 computed locally and recorded in the manifest**, so later steps
  can pin something stronger than MD5. — Claude
- **Raw data set to mode 0444** in `data/zenodo_7589312/`, enforcing section
  3's "read-only to every later step" rather than only documenting it. — Claude
- **The two excluded files are named in the manifest with the reason**, so the
  exclusion is traceable and not mistaken later for an oversight. — Claude

### Outputs

`step00_fetch/manifest.json`, `manifest.tsv`, `step00_fetch.log`

---

## Step 01 — Standardise and audit

**2026-12-15**

### Found

**Compound counts through the pipeline**

| Stage | Compounds |
|---|---|
| Released rows in the assay table | 9,876 |
| Failed parsing or standardisation | 0 |
| Distinct compounds after the 14-character InChIKey join | 9,701 |
| Dropped for having no Cell Painting profile | 0 |
| Dropped as stereochemically ambiguous | 400 |
| **Final modelling set** | **9,301** |

- 114 inputs were multi-fragment; the parent fragment was kept in each case.
- The Cell Painting table holds 30,404 rows covering 15,409 distinct
  compounds. 5,708 have profiles but no assay labels and go unused.
- Every assay compound has a Cell Painting profile. Nothing is lost to
  non-overlap between the two tables.

**The 400 multi-profile compounds are entirely stereoisomers**

PLAN.md anticipated two cases. They split 400 / 0:

| Case | Blocks | Action |
|---|---|---|
| Identical parent structure (genuine replicates) | **0** | median aggregation — *no cases arose* |
| Parents differ in stereochemistry | **400** (2,427 structures, up to 16 per block) | dropped |

Verified independently of the main script: the Cell Painting table contains no
duplicate InChI at all, and a worked example shows four stereoisomers of one
compound sharing a connectivity block. **The median-aggregation branch is a
no-op on this data** — no averaging across distinct molecules happens anywhere
in the pipeline.

Separately, 20 blocks carried assay labels that contradict each other across
collapsed rows (28 cells). All 20 are inside the dropped 400, so none reaches
the modelling set.

**The released table is AFTER Seal's majority-class resampling**

Assessed on the released table as published — all 9,876 rows, before the join
and before any drop:

| | |
|---|---|
| majority:minority ratio, min / median / **max** | 1.05 / 3.00 / **3.00** |
| Assays sitting exactly on 3.00 | 50 of 88 |
| Active fraction, min / median / max | 0.250 / 0.250 / 0.750 |
| Smallest assay, total compounds | exactly 100 |

Not one assay in 88 exceeds 3.00 — the maximum *is* the cap, to two decimals,
and active fractions land on exactly 0.250 or 0.750. Public bioactivity hit
rates span under 1% to over 50% and do not behave this way. Assays below 3:1
are those whose natural balance was already under the cap, which is
consistent: capping lowers a ratio and never raises one.

**Consequence: the apparent hit rates are artificial.** Report ROC-AUC,
balanced accuracy and MCC, not PR-AUC — as PLAN.md section 3 anticipated. It
also means Step 05's net-benefit curves inherit a prevalence that was
manufactured rather than observed, which must be stated when they are read.

**Discrepancy with PLAN.md on Seal's own filter**

PLAN.md states Seal "removed assays with under 100 minority-class compounds".
The released data does not show that: the minority class falls as low as
**25**, and 32 assays sit under 100 minority. What *is* honoured exactly is a
floor of **100 compounds in total** — the smallest assay has precisely 100 and
none has fewer. The filter was on assay size, not on the minority class.

The conclusion PLAN.md draws from it still holds, but for a different reason:
the overall reading of the floor is vacuous because a 100-total floor plus a
3:1 cap means the minority class cannot fall below ~25, already above 20.

**The floor keeps 55 assays, not the 56 PLAN.md anticipates**

On the released table the same floor does give exactly 56. It gives 55 on the
final set because the floor is applied *after* the stereoisomer drop. One
assay lost enough stereoisomers to fall below 100 in a class.

### Decided

- **Floor read per test fold**, not overall: ≥20 actives and ≥20 inactives in
  each of 5 test folds, i.e. ≥100 of each overall. — Jaro, via PLAN.md
- **Stereochemically ambiguous blocks dropped; identical parents aggregated by
  median.** — Jaro, via PLAN.md (the second branch turned out empty)
- **The floor is applied after the stereoisomer drop, and the resulting count
  is reported as computed rather than forced to the anticipated 56.** The
  floor exists to guarantee enough compounds per test fold, and dropped
  compounds will not be in any fold, so it has to be applied to the final set.
  — Claude
- **Resampling assessed on the released table, not on the filtered subset.** A
  first attempt computed it post-drop and returned "ambiguous" with a 4.68 max
  ratio and a 27-compound assay; those numbers were artefacts of our own
  filtering. The script now computes two per-assay tables on deliberately
  different bases. — Claude
- **Assay list LOCKED**: 55 primary, 33 excluded, and all 88 pre-specified as
  a sensitivity analysis before any modelling. No assay was selected or
  rejected using any model outcome. — Jaro's criterion, applied by Claude
- **Environment**: user-local `uv` (verified against its published SHA-256),
  project venv at `.venv`. No system packages, no root. — Jaro, from offered
  options

### Open — awaiting decision

- The PLAN.md sentence attributing the vacuous overall reading to a
  "100 minority-class" floor is factually wrong, though its conclusion holds.
  Needs correcting before it reaches the writeup. — awaiting Jaro
- Step 02 must group scaffold clusters above the connectivity block. The block
  is already the grouping unit (one row per block), so the no-leakage
  requirement holds by construction at that level, but not above it.

### Outputs

`step01_standardise_audit/LOCKED_assay_list.json`, `LOCKED_assay_list.csv`,
`per_assay_class_balance.csv`, `standardised_structures.csv`,
`fingerprints_morgan_r2_1024.npz` (9,301 × 1024, mean 43.9 bits set),
`fig_step01_class_balance_per_assay.png`, `step01_summary.json`,
`step01_standardise_audit.log`

---

## Step 02 — Splits

**2026-12-15**

### Found

**The split works on the near tail, not on the bulk**

Pooled over the 55 locked assays and 5 folds — 42,710 test predictions,
9,112 distinct compounds:

| Distance to training set | Random split | Cluster split |
|---|---|---|
| Median, mean-of-3 nearest | 0.681 | 0.688 |
| Median, single nearest | 0.648 | 0.658 |
| 5th percentile, mean-of-3 | 0.521 | 0.566 |
| 1st percentile, single nearest | 0.216 | 0.429 |

The medians move by 0.007. That is the correct result, not a failure: this
compound set is diverse, so under either split most test compounds are already
far from training. What the cluster split is for is the near tail.

| Test compounds having a training neighbour at similarity ≥ | Random | Cluster |
|---|---|---|
| 0.5 | 13.44% | 6.67% |
| **0.6** | **5.85%** | **0.00%** |
| 0.7 | 2.35% | 0.00% |
| 0.9 | 0.09% | 0.00% |

Under a random split roughly one test compound in seventeen has a close
analogue sitting in its own training set and could be scored by recognising
it. The cluster split removes every one of them, down to the guaranteed floor.
**The figure shows both panels for this reason** — the whole distribution
alone would suggest the split did nothing.

**Single-linkage chaining decides the cutoff, and the locked floor decides it
again**

Clusters are connected components of the "Tanimoto ≥ cutoff, or shares a Murcko
scaffold" graph. Below 0.50 the set collapses into one giant component:

| Cutoff | Clusters | Largest cluster | Locked assays failing the per-fold floor |
|---|---|---|---|
| 0.30 | 169 | 97.9% of the set | — |
| 0.50 | 4,605 | 18.0% | 3 of 55 |
| 0.55 | 5,755 | 5.4% | 2 of 55 |
| **0.60** | **6,353** | **3.2%** | **0 of 55** |

**Step 01's locked floor does not survive a cluster split automatically.** The
lock guarantees ≥100 of each class overall, which averages 20 per fold; but
clusters are lumpy, so at cutoffs 0.50 and 0.55 two or three assays drop to
15–19 actives in their worst fold. Only at 0.60 does every locked assay still
meet the floor as written.

The assignment heuristic matters as much as the cutoff. Ordering clusters by
size and balancing total fold size alone left 7 of 55 assays short; balancing
the two classes separately — each cluster to the fold whose worst class load
would grow least — brought that to 0 at the same cutoff.

**Labels were rebuilt and verified, not assumed**

Step 01 did not persist the collapsed label matrix. Step 02 rebuilds it under
Step 01's rule and checks it against `per_assay_class_balance.csv`: all 88
assays reproduce exactly. The script aborts if they do not.

**Every structural check passes**: no compound in two folds, no cluster split
across folds, no Murcko scaffold split across folds, and the worst observed
train-to-test similarity in any cluster split is 0.5974, below the 0.60 cutoff.

### Decided

- **Clusters are connected components of the similarity-and-scaffold graph**,
  not Butina or k-means clusters. The property wanted is a *minimum* train/test
  distance; connected components make it true by construction — compounds in
  different components have no edge, so they are below the cutoff — rather than
  a number to measure afterwards and hope about. — Claude
- **Cutoff 0.60**, as the strictest value at which all 55 locked assays still
  meet the per-fold floor. The lock is Jaro's criterion and was set before any
  modelling, so it is not something to quietly relax in exchange for wider
  separation. 0.50 and 0.55 are recorded above and in `step02_summary.json` so
  the choice can be overruled. — Claude
- **Acyclic compounds (36) are not grouped together.** They share "no
  scaffold", which is not a shared scaffold; grouping them would be an artefact.
  — Claude
- **Splits built for all 88 assays**, flagged `in_primary`, so Step 01's
  pre-specified all-88 sensitivity analysis can run without rebuilding splits.
  — Claude
- **A stratified random split is built and stored alongside**, for the Step 02
  figure only. It is not used for modelling. — Jaro, via PLAN.md

### Open — awaiting decision

- **The cluster split removes the near-distance end of the Step 03 axis, by
  construction.** Step 03's go/no-go asks whether balanced accuracy falls as
  distance rises. Under the cluster split no test compound is nearer than 0.40
  to its training set, so the "familiar chemistry" end of that curve does not
  exist in the modelling split — the axis spans roughly 0.43 to 0.9. The
  gradient within that range is still testable and the question is still
  answerable, but it is a narrower test than the plain reading of Step 03
  suggests, and a flat curve could mean either "no degradation" or "not enough
  range left to see it". Both splits are stored, so Step 03 could draw the
  curve on each — the random split supplying the near bands, the cluster split
  the far ones — at the cost of the near bands being leakage-contaminated,
  which is precisely what they would be measuring. Needs Jaro before Step 03.
- The Step 01 open item about PLAN.md's "100 minority-class compounds" sentence
  is now moot: the 15 December rewrite removed the section containing it. The
  finding itself stands as recorded under Step 01.

### Outputs

`step02_splits/splits.csv.gz` (97,494 assignments), `test_distances.csv.gz`,
`per_assay_split_summary.csv`, `clusters.csv`,
`fig_step02_split_distance.png`, `step02_summary.json`, `step02_splits.log`

---

## Step 03 — Structure model and distance

**2026-12-16**

### Found

**The go/no-go passes, but the gradient is not where the project needs it**

Structure-only random forest, 55 locked assays x 2 splits x 5 folds = 550
fits, 85,420 test predictions. Cluster split, balanced accuracy by distance
band:

| Mean Tanimoto distance to 3 nearest training compounds | n | Bal. acc | MCC |
|---|---|---|---|
| 0.40–0.45 | 19 | *too few to say* | — |
| 0.45–0.50 | 243 | 0.702 | 0.415 |
| 0.50–0.55 | 1,187 | 0.647 | 0.309 |
| 0.55–0.60 | 3,316 | 0.618 | 0.251 |
| 0.60–0.65 | 7,468 | 0.626 | 0.268 |
| 0.65–0.70 | 12,435 | 0.642 | 0.298 |
| 0.70–0.75 | 12,357 | 0.625 | 0.264 |
| 0.75+ | 5,685 | 0.616 | 0.249 |

Balanced accuracy falls 0.702 → 0.616 from the nearest reportable band to the
furthest, and MCC 0.415 → 0.249. **So performance does decay with distance and
Step 03 does not stop the project.**

But the decay is **not monotonic and is almost entirely confined to the near
end**. All of it happens between 0.45 and 0.55, which holds **1,449 of 42,710
cluster test compounds (3.4%)**. From 0.55 outward — **96.6% of the modelling
data** — the curve is flat: balanced accuracy spans only 0.616 to 0.642 across
five bands, and moves *up* between 0.55–0.60 and 0.65–0.70 before falling
again. The span across that flat region, 0.025, is smaller than the drop
between the two smallest bands.

This is the Step 02 open item resolving on its difficult side. The cluster
split guarantees the separation it promised, and the price is that the
informative part of the distance axis is the part it nearly empties.

**The two curves agree where they overlap**

Seven bands are reportable on both splits, 0.45 through 0.75+:

| Band | n cluster | n random | BA cluster | BA random | diff |
|---|---|---|---|---|---|
| 0.45–0.50 | 243 | 852 | 0.702 | 0.714 | −0.011 |
| 0.50–0.55 | 1,187 | 1,772 | 0.647 | 0.663 | −0.016 |
| 0.55–0.60 | 3,316 | 3,889 | 0.618 | 0.637 | −0.019 |
| 0.60–0.65 | 7,468 | 7,252 | 0.626 | 0.637 | −0.010 |
| 0.65–0.70 | 12,435 | 11,703 | 0.642 | 0.642 | −0.001 |
| 0.70–0.75 | 12,357 | 11,458 | 0.625 | 0.633 | −0.008 |
| 0.75+ | 5,685 | 5,148 | 0.616 | 0.629 | −0.012 |

Mean absolute difference 0.011, maximum 0.019. **Past its contaminated near
end the random split does not distort the shape of the curve**, which is what
justifies drawing both lines on one figure.

**Within a band, the cluster split still scores lower — in every band**

The difference is negative in all seven bands and never positive. Paired on
(assay, band) where both splits are reportable, 183 pairs: median difference
−0.0068, IQR [−0.032, +0.020], cluster higher in 42.6% of pairs, Wilcoxon
signed-rank p = 0.031.

Small, but one-directional. **Distance to the training set does not capture
everything the cluster split removes.** Holding out a whole scaffold series is
a harder test than holding out compounds that merely sit at the same measured
distance. Step 04 must not treat the distance band as a sufficient summary of
how hard a test compound is.

**The contaminated end behaves exactly as predicted**

The random split's 0.00–0.40 band is its highest point, balanced accuracy
0.764 and MCC 0.533, against a cluster split that has 19 compounds there and
is reported as "too few to say". That is the leakage Step 02 measured,
showing up as apparent skill.

**Audit of three standing questions** (read-only, nothing changed)

*Fingerprints carry no stereochemistry.* Step 01 calls `GetMorganGenerator`
without `includeChirality`, whose RDKit default is `False`; verified by
L- and D-alanine coming out bit-for-bit identical under that generator and
differing with chirality on. Of the 9,301 modelling compounds, 7,211 have no
chiral centre, **358 have at least one defined centre** whose stereochemistry
the fingerprint discards, and 1,732 have centres that are all undefined.

*All 400 dropped groups survive a full-structure join.* Keyed on the full
parent InChIKey instead of the 14-character skeleton, **400 of 400 groups**
contain at least one structure carrying both an assay label and a Cell
Painting profile. **575 compounds** would be recovered, none needing median
aggregation, none on more than one assay row, none with contradicting labels.
The modelling set would go 9,301 → **9,876**, exactly the released row count;
the arithmetic closes, since the 400 blocks hold 575 assay rows and
9,876 − 575 = 9,301. The stereoisomer drop was not resolving an ambiguity in
the data — the ambiguity was created by the 14-character key and is wholly
removed by the full key. Note that recovering them would help the structure
model little while the fingerprints stay stereo-blind: restored isomers would
share identical feature vectors and carry different labels.

*Scaffold grouping is covered as stated.* Step 02 makes Murcko-scaffold
identity a union-find edge before the similarity edges, so scaffold-sharing
compounds are in one connected component by construction. Verified: of
**7,079 distinct Murcko scaffolds, 0 span more than one cluster**. Residual
exposure, weaker than the original concern: generic frameworks (atom types and
bond orders erased) are not grouped — 815 of 4,220 span more than one cluster,
covering 5,525 compounds, worst case 45 clusters on one framework — exact
Murcko is an identity test that separates ring-size and heteroatom variants,
and 36 acyclic compounds are deliberately ungrouped. The 0.60 Tanimoto floor
still holds across all of these.

### Decided

- **Both splits plotted on one figure, on identical bands, cluster primary and
  random labelled as contaminated below 0.40.** This resolves the Step 02 open
  item, which had asked exactly this question. — Jaro
- **Bands are on raw Tanimoto distance, not the standardised distance.** The
  two splits must share one axis for the comparison to mean anything, and the
  question is posed in Tanimoto units. PLAN.md's standardised distance is still
  computed per compound, stored in `predictions.csv.gz`, and plotted as a
  supplementary figure, so nothing in PLAN.md is quietly dropped. — Claude
- **Band edges fixed before fitting**, from the Step 02 distance distribution
  and no accuracy result. Random forest fixed at 500 trees,
  `max_features=sqrt`, `class_weight=balanced`, decision threshold 0.5, seed
  20261215. Nothing was tuned on any test fold. — Claude
- **A band is plotted only with ≥20 actives and ≥20 inactives**, mirroring
  Step 01's per-fold floor, and is otherwise marked "too few to say" with no
  point drawn. — Jaro's criterion, applied by Claude
- **Pooled metrics for the figure, paired per-(assay, band) for the agreement
  question.** Pooled bands mix assays differently between the two splits, so
  the pooled comparison alone would confound composition with performance. —
  Claude
- **`scikit-learn` 1.10.0 added to the project venv** via user-local `uv`,
  as Step 03 requires a random forest. — Claude
- **Distances recomputed in Step 03 and checked against Step 02's stored
  values**, as Step 02 checks Step 01's labels. Maximum absolute difference
  0.00e+00 across all 85,420 predictions; the script aborts above 1e-4. —
  Claude
- **Predictions are written before any analysis runs**, and `--from-predictions`
  reruns the analysis without refitting. The first full run fitted all 550
  forests and then died in the overlap comparison, losing everything because
  the write came last. Its stdout survives as
  `step03_structure_model/run1_stdout_preserved.txt`; the final run reproduces
  its band table line for line. — Claude

### Open — awaiting decision

- **The flat region is the whole modelling set, and the gradient is 3.4% of
  it.** Step 04 asks whether cell data rescues performance as distance rises.
  If structure-only performance is already flat from 0.55 outward, there is
  little decay left there for the cell data to reverse, and the gain — if any
  — will have to show as a level shift rather than a change in slope. Whether
  that still answers the question PLAN.md asks is Jaro's call, and it is worth
  making before Step 04 rather than after. — awaiting Jaro
- **Distance band is not a sufficient difficulty summary.** The cluster split
  scores lower than the random split in all seven overlapping bands. Step 04
  compares three models on the same splits, so this does not bias that
  comparison, but it does mean a distance band cannot be read as "compounds of
  equal difficulty" across splits. — awaiting Jaro, for how to state it
- **358 compounds carry stereochemistry the fingerprints discard, and 575
  compounds could be recovered by a full-structure join.** Both are recorded as
  numbers only; neither was acted on. Acting on either would reopen Step 01 and
  invalidate the locked assay list and the splits. — awaiting Jaro

### Outputs

`step03_structure_model/fig_step03_accuracy_vs_distance.png` (the go/no-go
figure), `fig_step03_accuracy_vs_distance_zscore.png`, `predictions.csv.gz`
(85,420 rows), `per_band_metrics.csv`, `per_band_metrics_zscore.csv`,
`per_assay_band_metrics.csv`, `agreement_overlapping_bands.csv`,
`audit_stereo_scaffold.txt`, `step03_summary.json`,
`step03_structure_model.log`, `run1_stdout_preserved.txt`

---

## Step 03b — Assay composition and base rate

**2026-12-16**

Two checks on the Step 03 curve, run before Step 04 at Jaro's request. No
refitting and no new model: both run off
`step03_structure_model/predictions.csv.gz`.

### Found

**The assay mix is completely different at the two ends of the distance axis**

Cluster split, per band, "effective assays" being 1/Herfindahl — the number of
equally-sized assays that would give the same concentration:

| Band | n | Effective assays | Largest assay's share | Share from the 3 largest |
|---|---|---|---|---|
| 0.40–0.45 | 19 | 2.0 | 68.4% | 73.7% |
| 0.45–0.50 | 243 | 3.6 | 50.2% | 67.5% |
| 0.50–0.55 | 1,187 | 5.0 | 40.4% | 64.0% |
| 0.55–0.60 | 3,316 | 8.9 | 24.9% | 52.9% |
| 0.60–0.65 | 7,468 | 18.4 | 12.4% | 33.2% |
| 0.65–0.70 | 12,435 | 34.9 | 6.6% | 18.2% |
| 0.70–0.75 | 12,357 | 50.0 | 3.2% | 8.7% |
| 0.75+ | 5,685 | 52.9 | 2.7% | 4.2% |

The near end is effectively three or four assays; the far end is effectively
all 55. Assays 777, 504834 and 504832 are 20.5% of all test predictions but
**67.5% of the 0.45–0.50 band and 4.2% of 0.75+**.

**The cause is assay size, and it is nearly deterministic**

Across the 55 assays, Spearman(assay size, median distance) = **−0.880**, and
Pearson(log₁₀ assay size, median distance) = **−0.943**. A larger assay packs
its chemical space more densely, so its test compounds sit nearer their
training set. **The distance axis is substantially an assay-size axis**, and
the near bands are a few large assays seen close up.

**Holding assay constant, the decay is monotonic and about three times larger**

Per-compound correctness regressed on band with assay fixed effects absorbed,
weighted so every assay contributes equally and, within an assay, its actives
and inactives contribute equally — which puts the fitted band effects on the
balanced-accuracy scale:

| Band | Pooled (Step 03) | Within assay | 95% CI |
|---|---|---|---|
| 0.50–0.55 | 0.647 | 0.649 | [0.573, 0.712] |
| 0.55–0.60 | 0.618 | 0.605 | [0.563, 0.648] |
| 0.60–0.65 | 0.626 | 0.580 | [0.549, 0.607] |
| 0.65–0.70 | 0.642 | 0.575 | [0.554, 0.598] |
| 0.70–0.75 | 0.625 | 0.556 | [0.535, 0.580] |
| 0.75+ | 0.616 | 0.544 | [0.523, 0.565] |

Change from 0.50–0.55 to 0.75+: pooled **−0.031 and not monotonic**, within
assay **−0.105**, 95% CI [−0.177, −0.025], with **99.5% of 400 whole-assay
bootstrap resamples showing a decline**.

Confirmed by the simplest route available, which needs no model at all: split
each assay at *its own* median distance. Mean balanced accuracy is 0.584 in
the near half and 0.542 in the far half, a change of **−0.042**; the far half
is worse in **40 of 55 assays (73%)**, Wilcoxon p = **1.9 × 10⁻⁵**.

**So Step 03's "flat region" was an artefact of assay mix.** The decay does
not stop at 0.55. It continues across the whole axis, and the pooled curve
hid it because the far bands draw on many assays while the near bands draw on
a few large ones.

**The two curves sit at different levels for a separate reason**

Pooled balanced accuracy over all 42,710 compounds is 0.630; the macro average
across the 55 assays is 0.567. This is micro- versus macro-averaging, not an
error. Pooled sensitivity weights each assay by its **active** count and
pooled specificity by its **inactive** count — two different weightings — and
each correlates positively with its own count (Spearman +0.276 and +0.401).
**The pooled figure is therefore not a weighted average of per-assay balanced
accuracy under any single weighting.** That is an argument against the pooled
presentation independent of the composition problem.

**Base rate is flat, so the curve is not a prevalence artefact**

Cluster split, across all reportable bands, the active fraction spans only
**0.325 to 0.339** against an overall 0.336. Nothing in the distance curve is
explained by a moving class balance. The random split's near bands run a
little higher (0.377, 0.385, 0.366) before settling, which is a further small
mark against reading its near end.

Raw accuracy sits **+0.059** above balanced accuracy in every band, tracking
the 2:1 class ratio rather than any skill. PLAN.md's refusal to use raw
accuracy is vindicated on the data.

### Decided

- **The within-assay estimate is the one to believe, and Step 04 must be
  analysed within assay rather than pooled.** The pooled curve is confounded
  by assay size and additionally is not a coherent average. — Jaro
- **The fixed-effects estimator assumes a band effect common across assays**,
  so it estimates a weighted average of per-assay band effects, not a separate
  curve for each. Stated in the script's docstring so it is not read as more
  than it is. — Claude
- **Bootstrap resamples whole assays, not compounds.** Compounds within an
  assay are not independent — they share a model, a training set and a label
  source — so a compound-level bootstrap would understate the interval.
  — Claude
- **A balanced-panel macro average was tried first and rejected as the primary
  estimator.** It requires assays to clear a per-class floor in every band, and
  clearing that floor is itself correlated with distance: a floor of 10 over
  bands 0.60+ gave 41 assays and −0.057, a floor of 20 gave 21 assays and
  −0.005. Selecting on qualification selects on the thing being measured. The
  fixed-effects estimator uses all 42,710 compounds and needs no floor.
  — Claude

### Open — awaiting decision

- **Step 03's first open item is superseded.** It asked whether a Step 04 gain
  could show as anything but a level shift, given a flat curve from 0.55
  outward. The curve is not flat once assay is held constant, so there is
  decay to rescue across the whole range. The item about distance bands not
  being a sufficient difficulty summary stands unchanged.
- **Whether Step 03's figure should be reissued** with the within-assay curve
  alongside the pooled one, or left as the record of what pooling showed with
  Step 03b as the correction. — awaiting Jaro

### Outputs

`step03b_composition_baserate/fig_step03b_composition_and_baserate.png`,
`band_composition.csv`, `pooled_vs_within_assay_curve.csv`,
`within_assay_near_vs_far_half.csv`, `base_rate_per_band.csv`,
`assay_by_band_counts.csv`, `per_assay_sensitivity_specificity.csv`,
`step03b_summary.json`, `step03b_composition_baserate.log`

---

## Step 04a — Dose validation of the cell-count proxy

Run before Step 04, to test `Cells_Number_Object_Number` against something
outside the Cell Painting table's own internal structure.

### Found

- **The released file has no usable concentration range.** `Metadata_mmoles_per_liter`
  has an interquartile range of 5.000 to 5.023 mmol/l — a 0.45% spread — and
  90.5% of the 30,404 compounds sit within 2% of the nominal 5 mmol/l. Only
  359 compounds fall below 4 mmol/l and 260 above 6. The features are medians
  over doses and this column is the median of the doses that went into them.
  It is not a dose series.
- **The proxy peaks at the nominal concentration and falls on both sides.** A
  cytotoxic dose effect cannot produce that shape.
- **Absolute deviation from nominal beats signed dose, decisively.** Spearman
  of the proxy on signed log dose is −0.058; on absolute log deviation from
  5 mmol/l, which carries no dose meaning at all, it is −0.152. The difference
  in absolute correlation has a bootstrap 95% CI of [+0.080, +0.106] over
  2,000 resamples, so it is not noise. Four of the five quantities tested move
  the **same** way in both tails. That is the signature of off-nominal wells
  being bad wells, not of concentration killing cells.
- **The high tail alone is coherent.** Above 6 mmol/l the proxy falls
  (Cliff's δ −0.49 against the core) and all four signature features follow
  the direction the cell-count reading predicts: crowding down on three,
  cell area up. That is worth something, but it rests on 260 compounds that
  were not dosed high at random, and the low tail, which should move the
  opposite way, moves the same way.
- On the 9,301 compounds Step 04 actually models the picture is the same:
  95.5% within 2% of nominal, signed −0.031 against absolute −0.132.

### Decided

- **Verdict: NOT VALIDATED, and this does not block Step 04.** — Claude,
  for Jaro to overrule
  The dose column cannot test this proxy, so the test returns nothing rather
  than returning a failure. Nothing here offers a rival reading of the column:
  the mechanism argument (CellProfiler numbers objects 1..N, the stored value
  is the median of 1..N, per-plate normalisation is affine) and the
  cross-sectional crowding signature both stand untouched. What is lost is the
  only **external** check that was available.
- **Step 05 must say the proxy was never confirmed against an external
  measurement, because this file carries none.** — Claude
  This is stronger than the wording PLAN.md already carries. PLAN.md requires
  "normalised proxy, not a raw count"; this adds that the identification rests
  on internal evidence alone.

### Open — awaiting decision

- **Whether an external cell count is worth fetching.** A true per-well count
  would have to come from another source — the CDRP image metadata rather than
  this aggregated release. That would reopen Step 00. — awaiting Jaro

### Outputs

`step04_cell_data/fig_step04a_dose_validation.png`, `dose_bin_medians.csv`,
`dose_tail_tests.csv`, `dose_correlations.csv`,
`step04a_dose_validation_summary.json`, `step04a_dose_validation.log`

---

## Step 04 — Add the cell data

Three models on the same splits, folds and compounds: **A** structure only,
**B** structure plus all 1,781 Cell Painting features, **C** structure plus the
single cell-count proxy. 1,650 random forests. Everything estimated within
assay, per PLAN.md as amended after Step 03b.

### Found

- **Nothing was dropped.** Every one of the 9,301 modelled compounds has a
  complete Cell Painting profile: 0 missing values in 16,565,081 cells, 0
  compounds without a profile. PLAN.md's same-test-compounds rule therefore
  binds on nothing — the three test sets are identical by construction and the
  per-assay and per-band drop counts are all zero. The pairing in the
  comparison is exact.
- **The join was rebuilt and reproduces Step 01 exactly.** Step 01 did not save
  the CP-row-to-InChIKey-block mapping, so it was rebuilt with the same
  standardiser: 30,404 standardised, 15,409 unique blocks, 9,301 joined, one CP
  row per kept compound, 0 with more than one. All four figures match Step 01's
  recorded values, and the script stops rather than proceed if they do not.
- **Model A reproduces Step 03 bit for bit.** All 85,420 rows compared, maximum
  absolute probability difference 0.000e+00, zero class calls differing, zero
  labels differing. Its within-assay curve is Step 03b's published curve to
  three decimals (0.649, 0.605, 0.580, 0.575, 0.556, 0.544).
- **Within-assay balanced accuracy by band** (cluster split, 55 assays,
  42,710 test predictions):

  | Band | A structure | B full profile | C cell count |
  |---|---|---|---|
  | 0.50–0.55 | 0.649 | 0.503 | 0.638 |
  | 0.55–0.60 | 0.605 | 0.504 | 0.606 |
  | 0.60–0.65 | 0.580 | 0.551 | 0.587 |
  | 0.65–0.70 | 0.575 | 0.559 | 0.570 |
  | 0.70–0.75 | 0.556 | 0.558 | 0.567 |
  | 0.75+ | 0.544 | 0.563 | 0.558 |
  | change | **−0.105** | **+0.060** | **−0.080** |

- **There is a crossover, and it is not a level shift.** The full profile's
  gain over structure runs from −0.146 at 0.50–0.55 to +0.019 at 0.75+, a
  change of **+0.164**, 95% CI [+0.074, +0.262], positive in 100% of 400
  whole-assay bootstrap resamples. Cell count alone runs −0.010 to +0.015, a
  change of **+0.025**, 95% CI [+0.007, +0.045], positive in 99.8%.
- **But the cell data does not actually rescue; it stops losing.** Model B is
  never clearly above model A anywhere: its best band is 0.75+ at +0.019 with
  CI [−0.005, +0.047]. Model C is above A in two far bands with intervals
  excluding zero (+0.012 at 0.70–0.75, +0.015 at 0.75+). Both are small against
  a structure-only decay of −0.105.
- **The random split independently shows the same shape.** B − A runs −0.129
  near to +0.005 far, C − A runs +0.000 to +0.007. The crossover is not an
  artefact of the cluster split.
- **A confound in the B-versus-A comparison.** With `max_features='sqrt'`, a
  forest given 2,805 features draws 53 per split, of which about 19 are
  fingerprint bits, against 32 of 32 for model A — roughly 60% as much
  structure per split. Dilution alone would push B down where structure
  matters, the near bands, and cost nothing where it does not. A crossover is
  what dilution alone would produce. **Model C is immune**, adding one column,
  and C crosses over too, so the crossover is not purely an artefact — but the
  size of B's crossover cannot be read as morphology until B is compared with a
  structure-only forest handicapped the same way.
- **The cheap control is not beaten by the full profile.** Paired on
  (assay, band) over 193 cells clearing the 20/20 floor across all 55 assays:
  B − C median −0.0032, Wilcoxon p = 0.060; C − A median +0.0029, p = 0.014;
  B − A median −0.0018, p = 0.335. On this evidence the single cell-count
  proxy does at least as well as 1,781 morphology features.

### Decided

- **The within-assay fixed-effects estimator was reimplemented in numpy and
  checked against Step 03b's pandas version on every model**, agreeing to
  3.4e-15 or better. The prepared form was needed because the whole-assay
  bootstrap calls it 2,000 times. — Claude
- **Cell-feature preprocessing is fitted on training rows only**: drop features
  constant in the training fold (mean 20.4, max 26 of 1,781), impute at the
  training median, scale to training mean and standard deviation. Fingerprints
  are binary and pass through untouched, which is what lets model A reproduce
  Step 03 exactly. Scaling is a strictly monotone per-feature map and cannot
  change a forest's splits; it is applied for faithfulness to PLAN.md and to
  leave the pipeline correct for a later model that is not a tree. — Claude
- **Two exact duplicate columns were removed before any model ran.**
  `Cytoplasm_Number_Object_Number` and `Nuclei_Number_Object_Number` are
  bit-for-bit identical to `Cells_Number_Object_Number` across all 30,404 rows
  (re-checked at build time, not taken on trust). Keeping three copies of one
  quantity would let `max_features='sqrt'` draw the cell count three times as
  often as any other feature, flattering model B in exactly the comparison this
  step exists to make. Removing an exact duplicate uses no labels and no split,
  so it is not leakage. — Claude
- **The 33 assays outside the locked primary list are excluded**, as in
  Step 03. A first run included all 88; it was stopped and discarded. The
  script now asserts that the assay count matches Step 01's locked count and
  refuses to run if it does not. — Claude
- **The confound in B versus A is reported, not fixed.** PLAN.md fixes the
  forest and provides no handicapped control; changing the model specification
  after seeing the result is Jaro's decision, not the script's. — Claude

### Open — awaiting decision

- **Whether to run model A handicapped to model B's feature count**, so that
  B's crossover can be read as morphology rather than as dilution. The cheapest
  form is structure plus 1,781 columns of noise, or model A with
  `max_features=19`. Either changes PLAN.md's fixed forest. — awaiting Jaro
- **Whether a gain this small is worth reporting as a rescue.** The decay to be
  rescued is −0.105 balanced accuracy; the best far-band gain is +0.019 for the
  full profile with an interval touching zero, and +0.015 for cell count alone.
  The honest reading is that the cell data flattens the decay rather than
  reversing it. — awaiting Jaro
- **Whether the result answers question 3 in PLAN.md already.** Cell count
  alone matches the full profile on every paired test. That is the cytotoxicity
  answer the control was built to give, and it arrives before Step 05 is
  written. — awaiting Jaro

### Outputs

`step04_cell_data/fig_step04_three_models.png`, `predictions.csv.gz`,
`within_assay_band_curves.csv`, `per_assay_band_metrics.csv`,
`per_band_counts.csv`, `pooled_band_metrics.csv`, `step04_summary.json`,
`step04_cell_data.log`, `cell_features_9301.npz`,
`step04_build_cell_matrix.log`, `step04_build_cell_matrix_summary.json`

---

## Step 04b — Morphology alone, and late fusion

A diagnostic, run at Jaro's direction after Step 04. Two new models on the
same splits, folds, assays and compounds: **D** the 1,781 morphology features
with no fingerprint, and **E** late fusion — the structure forest and the
morphology forest trained separately, their probabilities averaged. 550 new
forests; A, B and C are Step 04's and were not refitted.

### Found

- **Step 04's model B was a morphology model wearing a fingerprint.** Against
  model D, which has no fingerprint at all, B's within-assay band curve never
  departs by more than **0.008** balanced accuracy; it agrees with D on
  **95.3%** of class calls and its probabilities correlate **0.971** with D's.
  Against model A the same three numbers are 0.146, 76.2% and 0.439. The
  fingerprint was crowded out of model B almost entirely.
- **Morphology alone is at chance on familiar chemistry.** Model D scores
  0.498 (95% CI [0.450, 0.543]) at 0.50–0.55 and 0.500 [0.460, 0.544] at
  0.55–0.60 — both intervals contain 0.5 — then 0.550, 0.551, 0.556 and
  **0.564** [0.546, 0.583] at 0.75+. It carries no usable signal near the
  training set and a weak one far from it.
- **Within-assay balanced accuracy, all five models:**

  | Band | A structure | B concat | C count | D morph only | E fusion |
  |---|---|---|---|---|---|
  | 0.50–0.55 | 0.649 | 0.503 | 0.638 | 0.498 | 0.620 |
  | 0.55–0.60 | 0.605 | 0.504 | 0.606 | 0.500 | 0.567 |
  | 0.60–0.65 | 0.580 | 0.551 | 0.587 | 0.550 | 0.569 |
  | 0.65–0.70 | 0.575 | 0.559 | 0.570 | 0.551 | 0.573 |
  | 0.70–0.75 | 0.556 | 0.558 | 0.567 | 0.556 | 0.558 |
  | 0.75+ | 0.544 | 0.563 | 0.558 | 0.564 | 0.559 |
  | change | **−0.105** | **+0.060** | **−0.080** | **+0.066** | **−0.061** |

- **Late fusion shrinks the crossover to about a quarter of what
  concatenation showed.** E − A runs −0.029 near to +0.015 far, a change of
  **+0.044**, 95% CI **[−0.003, +0.091]**, positive in 96.8% of 400
  whole-assay resamples — an interval that touches zero. B − A was +0.164.
  The contrast E − B is **−0.120**, CI [−0.192, −0.057], negative in 100% of
  resamples: most of Step 04's crossover was the artefact, not morphology.
- **Late fusion does not beat the cheap control.** E − C far minus near is
  **+0.019**, CI [−0.020, +0.058], positive in only 83.0% of resamples. Paired
  on (assay, band) over 193 cells across all 55 assays, E − C has a median of
  **−0.0056** and E is better in 44.6% of cells (Wilcoxon p = 0.081); over the
  far half alone, median −0.0074, better in 41.9% (p = 0.100). The single
  cell-count proxy is not beaten by 1,781 morphology features under fair
  fusion either.
- **The crossover is largely arithmetic.** Sweeping the fusion weight from 0
  to 1 moves the change across bands monotonically from −0.105 to +0.066:
  0.00 → −0.105, 0.25 → −0.099, 0.40 → −0.088, 0.50 → −0.061, 0.60 → −0.016,
  0.75 → +0.014, 1.00 → +0.066. Blending a flat weak model into a decaying
  strong one always flattens the curve. The flattening is a property of the
  blend, not evidence that morphology knows something about distant chemistry.
- **Model E agrees with model A on 87.1% of class calls** and with D on 88.3%.

### Decided

- **The fusion weight is 0.5, fixed before the run and never chosen on test
  data.** The sweep is reported for honesty, not as a selection. — Claude
- **Seal 2023's distance-weighted merge is deliberately NOT used.** That paper
  merges the two models using similarity to training data. Similarity to
  training data is this project's x axis, so a merge rule that reads the
  distance and then changes the prediction would write the answer into the
  method. An equal, distance-blind average is Seal's late fusion with the
  question-begging part removed. — Claude
- **Model D uses exactly model B's preprocessing, row order, folds and seed**,
  so it differs from B in one thing only: it is not given the fingerprint.
  — Claude
- **The estimator, the metrics and every constant are imported from
  `step04_cell_data.py` rather than copied**, so the two steps cannot drift
  apart. The import is checked against Step 03b's pandas implementation on all
  five models at run time; worst gap 1.5e-14. — Claude
- **Step 04's figure stands as the paper's figure.** This one is labelled a
  diagnostic. Whether the paper's figure should become this one is Jaro's
  call. — Claude

### Open — awaiting decision

- **Which figure the paper rests on.** Step 04's three-model figure is now
  known to contain a model, B, that is not what its label says. Either it is
  reissued with D and E in place of B, or B stays with the confound stated.
  — awaiting Jaro
- **Whether the project's answer has changed.** On the fair comparison the
  cell data does not rescue prediction on unfamiliar chemistry: it flattens
  the decay, the flattening is mostly the arithmetic of blending, and a single
  cell-count proxy does as well as the full profile. That is a real result and
  a negative one. — awaiting Jaro
- **Why morphology alone improves with distance at all** (+0.066, CI [+0.022,
  +0.115], rising in 100% of resamples). Nothing here explains it. One reading
  is that distant compounds are more often flagrantly cytotoxic, which
  morphology detects; that would be consistent with cell count alone matching
  the full profile. It is untested. — awaiting Jaro

### Outputs

`step04b_morphology_fusion/fig_step04b_morphology_and_fusion.png`,
`predictions_D.csv.gz`, `within_assay_band_curves.csv`,
`per_assay_band_metrics.csv`, `per_band_counts.csv`,
`fusion_weight_sensitivity.csv`, `step04b_summary.json`,
`step04b_morphology_fusion.log`

---

## Step 04c — Does cytotoxicity rise with structural distance?

Tests the hypothesis Step 04b left open: that structurally unusual compounds
are more often flagrantly cytotoxic, which would explain both morphology's
rise with distance and why one cell-count column matches 1,781 features. No
model is fitted.

### Found

- **Yes to the first half. Distant compounds do have fewer cells.** Within
  assay, the cell-count proxy sits **−1.869** lower at 0.75+ than at
  0.50–0.55, 95% CI **[−2.746, −1.180]**, falling in **100%** of 400
  whole-assay bootstrap resamples. Levels by band: +0.306, −0.727, −0.600,
  −0.733, −0.920, **−1.563**.
- **The cytotoxic tail grows with distance.** Share of compounds in the
  bottom decile of the proxy, within assay: 8.0%, 10.6%, 10.1%, 10.1%, 11.1%,
  **13.4%** — change **+5.4%**, 95% CI [+0.026, +0.084], rising in 100% of
  resamples. The threshold was fixed in advance at the 10th percentile over
  all 9,301 modelled compounds.
- **Model-free, it holds inside assays.** One Spearman per assay between
  distance and the proxy: **39 of 55 negative** (70.9%), median −0.036,
  Wilcoxon signed-rank **p = 0.00022**.
- **No to the second half, and this is the important one.** Cytotoxicity does
  **not** become a better marker of activity as distance rises. AUC of
  "fewer cells" for the activity label, per (assay, band), averaged over
  assays: 0.505, 0.524, 0.514, 0.503, 0.531, 0.527. Those band means look
  like a rise, but they rest on **different sets of assays** — 4 clear the
  floor in the nearest band, 43 in the furthest — which is exactly the
  confound Step 03b found. **Paired within assay** over the 29 assays present
  in both halves, the change is **−0.0002**, higher far in 48.3%, Wilcoxon
  **p = 0.594**. There is no change.
- So the hypothesis is **half right and does not do the work asked of it**.
  Distant compounds are more cytotoxic, but cytotoxicity is no more
  informative about activity out there than it is nearby. Morphology's rise
  with distance stays unexplained.

### Decided

- **The AUC is scored on minus the proxy**, so that fewer cells counts as a
  vote for "active" — the direction the hypothesis predicts, fixed before
  looking. A first run scored the raw proxy, which put the signal below 0.5
  and made "does it rise?" the wrong question; corrected before anything was
  recorded. — Claude
- **The paired within-assay test decides, not the band means.** Step 03b's
  lesson applied to this step's own output. — Claude
- **"Plate baseline" is the stored value itself.** The released table is
  already plate-normalised and carries no plate identifier, so no per-plate
  baseline can be recomputed; the value IS the deviation from the plate's
  typical cell. — Claude

### Open — awaiting decision

- **Plate and batch cannot be ruled out.** With no plate identifier in the
  release, none of this separates a compound killing cells from a plate that
  behaved differently. If distant compounds came disproportionately from
  particular plates, every test here would look the same. — awaiting Jaro
- **Morphology's rise with distance is still unexplained.** Cytotoxicity was
  the obvious candidate and it does not account for it. — awaiting Jaro

### Outputs

`step04c_cytotoxicity/fig_step04c_cytotoxicity_vs_distance.png`,
`proxy_and_cytotoxic_share_by_band.csv`, `per_assay_distance_vs_proxy.csv`,
`per_assay_band_proxy_auc.csv`, `proxy_auc_by_band.csv`,
`step04c_summary.json`, `step04c_cytotoxicity.log`

---

## Step 04d — The paper figure, rebuilt

Replaces `step04_cell_data/fig_step04_three_models.png` as the figure the
paper rests on. Fits nothing: it reads Step 04's and Step 04b's predictions,
recomputes every number with the shared estimator and checks the result
against `step04b_summary.json` before drawing. Agreement: **0.000e+00** on
all four models.

### Found

- **Four lines, within assay, all on exactly the same test compounds:**

  | Band | A structure | C + cell count | E late fusion | D morphology alone |
  |---|---|---|---|---|
  | 0.50–0.55 | 0.649 | 0.638 | 0.620 | 0.498 |
  | 0.55–0.60 | 0.605 | 0.606 | 0.567 | 0.500 |
  | 0.60–0.65 | 0.580 | 0.587 | 0.569 | 0.550 |
  | 0.65–0.70 | 0.575 | 0.570 | 0.573 | 0.551 |
  | 0.70–0.75 | 0.556 | 0.567 | 0.558 | 0.556 |
  | 0.75+ | 0.544 | 0.558 | 0.559 | 0.564 |
  | change | **−0.105** | **−0.080** | **−0.061** | **+0.066** |

- **The fusion-weight sweep is the clearest thing this project found.** The
  same two forests throughout; only the weight on morphology changes, by
  hand, never fitted. The change across distance bands moves smoothly and
  monotonically from −0.105 at weight 0 to +0.066 at weight 1, and **crosses
  zero only at a weight of about 0.68** — the blend keeps decaying with
  distance until morphology is weighted more than twice as heavily as
  structure. Blending a flat weak model into a decaying strong one flattens
  the curve whatever the flat model knows. **The crossover is a dial, not a
  discovery.**
- Full sweep, change from nearest band to furthest, with 95% whole-assay
  intervals: 0.00 → −0.105 [−0.187, −0.032]; 0.25 → −0.099 [−0.163, −0.044];
  0.50 → −0.061 [−0.123, −0.007]; 0.68 → zero; 0.75 → +0.014 [−0.038,
  +0.063]; 1.00 → +0.066 [+0.022, +0.115].

### Decided

- **Model B is dropped from the figure and kept in DECISIONS.md.** Step 04b
  showed it tracks morphology alone to within 0.008 balanced accuracy, agrees
  with it on 95.3% of class calls and correlates 0.971 with it against 0.439
  with structure. A line labelled "structure + cell profile" that is really a
  morphology model cannot sit in the figure the paper rests on. Dropping it
  from the figure is not hiding it: it is the subject of its own entry above,
  and the figure's legend says why it is absent. — Jaro's instruction,
  implemented by Claude
- **The figure checks itself against the step it is drawn from** and refuses
  to render if the curves disagree by more than 1e-9. — Claude
- **Step 04's figure is superseded, not deleted.** It stays on disk and in
  git history as the record of what the concatenated comparison showed.
  — Claude

### Open — awaiting decision

- **Nothing blocking.** Step 05 is Jaro's to write.

### Outputs

`step04d_paper_figure/fig_paper_main.png`, `paper_figure_curves.csv`,
`fusion_weight_sweep.csv`, `per_band_counts.csv`, `step04d_summary.json`,
`step04d_paper_figure.log`

---

## Step 04e — Strict pairing applied to the four model curves

Step 04c's discipline turned on Step 04's own output: are the four lines'
changes with distance artefacts of which assays sit in which band? Fits
nothing.

### Found

- **The premise needed correcting first.** Step 04c's "4 assays" was the
  number clearing the 20-per-class floor per *(assay, band) cell*, which that
  AUC calculation needs. The fixed-effects curves carry no such floor: the
  nearest band rests on **45 assays and 1,187 compounds**, not 4. The
  imbalance is real — 45 assays against 55 in every other band — but far
  smaller than it looked. Only 6 assays clear even a 10-per-class floor in
  the nearest band.
- **Model D's +0.066 rise is NOT robust.** Two tests disagree:

  | Test | A structure | C + count | E fusion | D morphology |
  |---|---|---|---|---|
  | paired half vs half, floor 20, 38 assays | −0.034, p=0.0012 | −0.035, p=0.00053 | −0.023, p=0.00011 | **−0.003, p=0.29** |
  | balanced-panel FE, 45 assays, all 6 bands | −0.093 [−0.180, −0.015] | −0.069 [−0.156, +0.001] | −0.049 [−0.111, +0.001] | **+0.076 [+0.033, +0.129]** |
  | full-panel FE, as the figure reports | −0.105 | −0.080 | −0.061 | **+0.066** |

- Under **paired half-against-half**, D is **flat, not rising**: median
  −0.003, rising in only 47.4% of assays, and the sign stays negative at
  every floor from 1 to 20 (−0.007, −0.006, −0.004, −0.003; p = 0.11, 0.17,
  0.25, 0.29).
- Under the **balanced panel** — the test measuring the same contrast the
  figure reports — D's rise holds and strengthens slightly, +0.076 with the
  interval clear of zero, rising in 100% of resamples.
- The two measure different contrasts, so they are not obliged to agree: the
  fixed-effects change is the furthest band minus the nearest, while the half
  split collapses six bands into two bins and lets each assay's "near" sit at
  a different distance. **The size and sign of D's change are not well
  determined.**
- **Pairing on the extreme bands is not testable.** Only 10 assays clear a
  5-per-class floor in 0.50–0.55 and 2 clear 20. At floor 1, D is +0.006,
  p = 0.36. That is the absence of a test, not evidence against the rise.
- **What survives every test at every floor: D does not DECLINE, while A, C
  and E all do.** Structure alone falls in all four paired tests
  (p = 0.0008 to 0.0037) and on the balanced panel. "Flat where the others
  decay" is supported; "rises" is not.

### Decided

- **D is to be read as level, not improving.** The paper figure's legend was
  amended to say so and to point at this step; the drawn curve is unchanged
  because the numbers in it are unchanged. — Claude
- **"Not testable" is reported as no information, not as a failure.** An
  earlier draft of the verdict counted the untestable extreme-band
  comparison as a strike against D, which would have overstated the case.
  — Claude
- **The paper's conclusion is unaffected**, and should be stated as resting
  on two things that survive: structure's decay, which holds in every test
  here, and the fusion-weight sweep, which is arithmetic on the two forests
  and does not depend on this contrast. A flat morphology curve blended into
  a decaying structure curve flattens it exactly as a rising one would. The
  weaker reading of D if anything sharpens the point: the dial works even
  when the thing being dialled in knows less than it appeared to. — Claude
- **The full-panel fixed-effects curves stay as the figure's numbers.**
  Restricting to assays present in both halves is itself a selection, and
  Step 03b found qualification correlates with distance. These are
  robustness checks, not replacements. — Claude

### Open — awaiting decision

- **How Step 05 should phrase morphology's behaviour.** The defensible
  sentence is that morphology alone is flat across the distance range while
  structure decays, with its apparent rise not robust to how the contrast is
  taken. — awaiting Jaro

### Outputs

`step04e_strict_pairing/per_assay_half_vs_half.csv`,
`per_assay_extreme_bands.csv`, `step04e_summary.json`,
`step04e_strict_pairing.log`

---

## Step 04f — The pre-specified sensitivity analysis on all 88 assays

Step 01 locked 55 assays as primary by a floor of 20 actives and 20
inactives per test fold, and recorded all 88 as a pre-specified sensitivity
analysis before any model was fitted. Step 02 built splits for all 88. Every
model since had been fitted on `in_primary` only, so the analysis had never
been run. Models A, C and D were fitted on the 33 held-back assays, E
derived as before.

### Found

- **The primary curves are untouched.** Recomputed from the same stored
  predictions and checked against `step04d_summary.json`: max |difference|
  **0.000e+00** across all four models and six bands.
- 990 forests, 0 folds skipped for a single-class training set, 12,074
  held-back predictions, all joining Step 02's distances. The primary split
  grows from 42,710 to 48,747 test predictions.
- **The conclusions hold.**

  | Model | 55 assays | 95% CI | All 88 | 95% CI |
  |---|---|---|---|---|
  | A structure | −0.105 | [−0.187, −0.032] | **−0.092** | [−0.173, −0.023] |
  | C + count | −0.080 | [−0.155, −0.010] | −0.072 | [−0.144, +0.001] |
  | E fusion | −0.061 | [−0.123, −0.007] | −0.050 | [−0.107, +0.006] |
  | D morphology | +0.066 | [+0.022, +0.115] | +0.060 | [+0.006, +0.115] |

- Structure alone still decays and its interval still excludes zero. All
  four signs are kept. The ordering **A < C < E < D** is unchanged. Every
  88-assay interval overlaps its 55-assay counterpart.
- Every curve sits **a little lower** on all 88 — A by 0.010 to 0.025 per
  band — which is what adding small, thinly-labelled assays should do.
- **The held-back assays land almost entirely in the far bands**: they add
  0.8% of the nearest band but **33.6% of 0.75+** and 14.4% of 0.70–0.75.
  Small assays carry unusual chemistry, as Step 03b's Simpson finding would
  predict.

### Decided

- **The 55 stay primary; this is reported beside them, not in place of
  them.** The fixed-effects estimator applies no floor and weights every
  assay equally, so each of the 33 now counts as much as the largest primary
  assay. Right for a sensitivity analysis, wrong for a headline. — Claude
- **Two intervals that excluded zero on 55 now just include it**: C
  (+0.001) and E (+0.006). Their point estimates and signs are unchanged, so
  this is a loss of precision from noisier assays, not a reversal — but
  Step 05 should not call C's or E's decay individually significant on all
  88. Only A's survives that test on both sets. — Claude
- **D's +0.060 here is not independent support for D's rise.** Step 04e
  already showed the rise is estimator-dependent; running the same
  fixed-effects estimator on more assays does not test it again. — Claude

### Outputs

`step04f_all88_sensitivity/fig_step04f_all88_sensitivity.png`,
`predictions_heldback.csv.gz`, `curves_55_vs_88.csv`,
`per_band_counts_55_vs_88.csv`, `step04f_summary.json`,
`step04f_all88_sensitivity.log`

---

## Step 04g — Are A, C and E distinguishable in the three furthest bands?

The paper figure's confidence bands overlap heavily at the far end. Overlap
is not a test, and neither is separation: the models are scored on the same
compounds, so the paired difference is far better determined than either
curve alone. Two tests — the paired difference under the paper's own
estimator with a whole-assay bootstrap, and per-assay balanced accuracy
differenced within assay by Wilcoxon signed-rank with a Holm correction
across the three pairs.

### Found

- **Late fusion (E) is NOT distinguishable from structure alone (A)** in any
  of the three furthest bands, by either test: 0 of 3 paired intervals
  exclude zero, 0 of 4 Wilcoxon tests survive Holm.
- **E is not distinguishable from the cell-count control (C) either**: 0 of
  3 and 0 of 4.
- **The one pair that separates is C against A.** The single cell-count
  column beats structure alone by **+0.012 in 0.70–0.75** (Holm p = 0.0008,
  better in 70.9% of 55 assays) and the paired interval also excludes zero
  at **0.75+ (+0.015)**, where Wilcoxon after Holm is 0.055 and falls just
  short.
- In the nearer bands the fusion is measurably *worse* than both: E − A is
  −0.038 [−0.067, −0.009] at 0.55–0.60 and E − C is −0.039 [−0.069, −0.010].

### Decided

- **Step 05 must not claim that late fusion helps in unfamiliar chemistry.**
  The only separation the far bands support is the cheap one-column control
  over structure alone, worth about a hundredth of balanced accuracy. The
  1,781-feature fusion is indistinguishable from both. — Claude
- **Where the paired test is silent, write "not distinguishable", not
  "equal".** Absence of a detectable difference over 43 to 55 assays is not
  evidence of no difference. — Claude
- **Nothing is to be claimed from the overlap of the bands themselves**, in
  either direction, now that the paired quantity has been computed. — Claude

### Outputs

`step04g_model_separability/per_assay_band_balanced_accuracy.csv`,
`step04g_summary.json`, `step04g_model_separability.log`

---

## Step 04d revision — the caption cut to four lines

### Decided

- **The paper figure's caption is cut from ~40 lines to four**: what each
  panel shows, what the shading is, and the sample. Methods, the models'
  settings, what each change is worth, the dropped concatenated model and
  every caveat move to the text. The figure is unchanged apart from the
  caption and the layout that made room for it. — Jaro's instruction,
  applied by Claude
- The earlier long caption is recoverable from git history at `6ab9809` if
  any of its wording is wanted for Step 05's prose.

### Outputs

`step04d_paper_figure/fig_paper_main.png` (re-rendered; the numbers behind
it are unchanged)

---

## Verification — every number in DRAFT_report.md, recomputed independently

`scripts/verify_report.py` imports nothing from the analysis code: not a
constant, not an estimator, not a helper. It restates the constants from
PLAN.md, solves the within-assay fit as a full dummy-variable weighted least
squares with `lstsq` rather than by the demeaning the analysis uses, and
checks the two routes against each other (max difference **0.0e+00**) before
any bootstrap runs. 60 claims checked, **55 match, 5 do not.**

### Found — the five mismatches

1. **"9,301 compounds across 55 public assays" is wrong.** 9,301 is the
   joined set across **all 88** assays. The 55 primary assays contain
   **9,112** distinct compounds, 9,103 of them inside the six reported bands.
2. **"the sweep moves smoothly and monotonically" — it is not monotonic.**
   3 of 20 steps go the wrong way: 0.05→0.10 (−0.1028 to −0.1030), 0.15→0.20
   (−0.1001 to −0.1041), and 0.90→0.95 (+0.0632 to +0.0540). The net move is
   −0.1047 to +0.0662. "Smoothly" is fair; "monotonically" is not.
3. **"all four models sit between 0.54 and 0.56" — the range is 0.544 to
   0.575.** Four of twelve values exceed 0.56, all in the 0.65–0.70 band:
   A 0.575, E 0.573, C 0.570, and C at 0.70–0.75 is 0.567.
4. **"two thirds of the compounds" past 0.65 — it is 71.4%.** Closer to
   seven tenths.
5. **"a distance ... standardised against the training distribution" is
   wrong.** Every band edge, curve and figure axis is cut on the **raw** mean
   Tanimoto distance `d_mean3_tanimoto`. A z-scored column
   `d_mean3_z_vs_train` exists in the prediction files and a companion figure
   uses it, but no number in the report rests on it.

### Found — two near-misses worth recording, both of which pass

- **"declining in 99.5% of resamples"** is Step 03b's bootstrap and matches it
  exactly. An independent redraw here gives 99.75% (399 of 400). The gap is
  Monte Carlo noise, not a disagreement — but the sentence pairs Step 04's
  −0.105 with Step 03b's 99.5%, which is a provenance seam, not an error.
- **The cytotoxic-decile threshold** is the bottom decile of the 9,301
  **modelled compounds**, not of the 42,448 prediction rows. Computing it the
  second way gives 8.3% → 13.5% instead of 8.0% → 13.4%. The report is right;
  the first draft of the verification script was wrong, and was corrected.

### Everything else checks out

The four curves, all six bands, each model's change across bands, the 21-point
fusion sweep and its zero crossing at 0.68, the paired far-band comparisons
and their Holm corrections, the 88-assay sensitivity numbers, the
cytotoxicity figures, the concatenated model's 0.008 and 95.3%, the model-free
near/far test (40 of 55, p = 1.93e-05), the pooled −0.031 and its
non-monotonicity, the −0.94 size-distance correlation, the 358 stereocentres
recounted with RDKit, the minority floor of 25, the 3:1 cap, and every count.

### Decided

- **The report is not edited here.** Verification reports; the author
  decides. All five are recorded above and in
  `verification/claim_table.csv`. — Claude
- **Four of the five are fixable by rewording, not by rerunning anything.**
  Only (1) needs a number changed. None touches a result. — Claude
- **(5) is the one worth care**: it misdescribes the method rather than a
  number. METHODS.md §5 states the raw definition explicitly and notes that
  the z-scored variant exists and is not used. — Claude

### Outputs

`verification/claim_table.csv`, `verification_summary.json`,
`verification.log`

---

## METHODS.md and the release folder

### Decided

- **METHODS.md** covers provenance with checksums, standardisation and the
  join, the stereoisomer drop, assay selection, the splitting scheme, the
  distance axis, every model and hyperparameter, the within-assay estimator,
  the whole-assay bootstrap, and the Holm correction — enough to reproduce
  without reading the code. It records the two files deliberately not used
  (both feature-selected before release) and why model B is absent from the
  figure. — Claude
- **`requirements.txt` pins the versions these results came from**: Python
  3.12.3, numpy 2.5.5, pandas 3.1.2, scipy 1.18.1, scikit-learn 1.10.0,
  rdkit 2026.9.3, matplotlib 3.11.2. — Claude
- **The release is built by a script**, `scripts/make_release.py`, so it can
  be rebuilt rather than curated by hand: 115 files, 19.2 MB.
- **The 1.1 GB of raw data and the 56 MB feature matrix are left out**, with
  sizes, MD5 and SHA-256 recorded in `release/DATA.md` along with the two
  commands that rebuild them and verify themselves while doing it.
- **The release is self-sufficient for verification.** The held-out
  predictions and the fingerprint matrix are included, and the one cell-count
  column is extracted from the excluded matrix into a 37 KB file, so
  `verify_report.py` re-runs inside the release and reproduces the same
  55-of-60. It was run there to confirm this, not assumed. — Claude
- **Two of the sixty claims cannot be rechecked in the release** — the
  minority-class floor and the 3:1 cap both read the raw assay table. The
  script reports them as unchecked rather than skipping them silently, and
  `README.md` says so. — Claude
- **The paper figure's panel C legend** moved from the bottom left, where it
  sat on the bars, to the top left; the bar ceiling and the assay axis were
  raised to make room. Numbers unchanged. — Jaro's instruction, applied by
  Claude

### Open — awaiting decision

- **The five mismatches above.** Four are rewordings; one, the compound
  count, needs 9,301 changed to 9,112 or the sentence changed to say "across
  88 assays". — awaiting Jaro

---

## Verification of DRAFT_report.md v3

v3 applies all five mismatches found against v2, plus the provenance fix.
`verify_report.py` was updated to v3's wording — the claims it checks are
read from the draft, so checking v3 against v2's claim list would have proved
nothing — and now records which version it was written for and compares that
against the version line in the draft on disk, refusing to be quietly stale.

**68 claims checked, 67 match, 1 does not.**

### Found — all six v2 fixes land

| | v3 says | Recomputed |
|---|---|---|
| compounds | 9,112 across 55 assays; 9,301 across all 88 | 9,112 / 9,301 |
| sweep | "three of the twenty steps reverse" | 3 of 20 |
| far bands | "between 0.54 and 0.58" | 0.544 to 0.575 |
| share past 0.65 | "71% of the compounds" | 71.4% |
| distance | "the raw mean Tanimoto distance" | raw; bands cut on `d_mean3_tanimoto` |
| provenance | "both figures come from the same within-assay fit" | Step 03b gives both: change −0.1047, declining 99.5% |

The standardised variant's claim was tested rather than taken on trust: the
same within-assay estimator refitted on z-score bands declines too
(−0.074 over eight bands, Spearman −0.81 against band order, versus −0.94 on
the raw axis). **"Gives the same shape" holds.** The endpoint changes are not
comparable in size because the z axis spreads the near end over more bands.

### Found — one NEW error, introduced by the fix

- **"Three of the twenty steps reverse, by between 0.0002 and 0.004."** The
  three reversals are **0.0002, 0.0039 and 0.0093**. The largest is the
  0.90→0.95 step, which v2's mismatch note recorded as +0.0632 → +0.0540.
  The upper bound should read **0.009**, not 0.004.
- The argument is unaffected: 0.009 against a range of 0.1709 is about 5%,
  which still supports "smoothly".

### Decided

- **The draft is not edited here**, as before. — Claude
- **`verify_report.py` now pins the draft version it was written against**
  and says so in its own output, because the v2→v3 rewrite is exactly the
  situation in which a verification script silently checks the wrong text.
  — Claude
- **A fix is a change, and changes need checking.** Five of the six edits
  were right; one introduced a new wrong number. Re-verifying the corrections
  was the point. — Claude

### Open — awaiting decision

- **"by between 0.0002 and 0.004" → "0.009"** in Results 2. — awaiting Jaro
- **The PDF is not in the project folder.** The request said it was, but
  there is no `.pdf` anywhere under the project, nor inside `release.zip` or
  `outputs.zip`; a stray `DRAFT_report(1).md:Zone.Identifier` suggests the
  markdown came across from Downloads and the PDF did not.
  `make_release.py` now copies any `*.pdf` at the project root into the
  release and says in `README.md` whether one was found, so dropping the file
  in and re-running the script is all that is needed. — awaiting Jaro

### Outputs

`verification/claim_table.csv`, `verification_summary.json`,
`verification.log`; release rebuilt on v3 (115 files, 19.3 MB)

---

## Verification of DRAFT_report.md v4 — clean

v4 changes one sentence: the sweep reversals now read "by 0.0002, 0.0039 and
0.0093" in place of v3's "by between 0.0002 and 0.004". The claim was
rewritten to match and each of the three values checked to four decimals.

**68 claims checked, 68 match, 0 do not.**

| Reversal | Recomputed |
|---|---|
| 0.05 → 0.10 | 0.0002 |
| 0.15 → 0.20 | 0.0039 |
| 0.90 → 0.95 | 0.0093 |

Coverage, by section of the report: Results 2 — 14 claims; Results 3 — 12;
Data — 10; Results 1 — 10; Results 5 — 6; Summary — 4; Limitations — 4;
Data and design — 4; Results 4 — 2; What this means — 2.

Two of the 68 are reported as *unchecked here* rather than silently skipped:
the minority-class floor and the 3:1 cap both read the raw released assay
table, which is excluded from the release. They were verified against it in
the project tree.

### Decided

- **The draft now verifies clean against an independent recomputation**,
  across three rounds: v2 found five errors, v3 fixed them and introduced
  one, v4 fixed that. Nothing was edited by the verifier at any point. —
  Claude

### Open — awaiting decision

- **The PDF is still not in the project folder.** Second time of asking.
  There is no `.pdf` anywhere under the project, nor in `release.zip` or
  `outputs.zip`. Two Windows download markers now sit at the root —
  `DRAFT_report(1).md:Zone.Identifier` and `DRAFT_report(2).md:Zone.Identifier`
  — one per markdown copy, and no corresponding marker for a PDF, so the
  markdown is crossing from Windows and the PDF is not. `make_release.py`
  copies any root-level `*.pdf` into the release and `README.md` states
  whether one was found, so once the file is actually there, re-running that
  one script is the whole job. — awaiting Jaro

### Outputs

`verification/claim_table.csv`, `verification_summary.json`,
`verification.log`; release rebuilt on v4 (115 files, 19.3 MB, no PDF)

---

# Project closed — 17 December 2026

## The deliverables

1. **`DRAFT_report.md`** (v4) — the report. 68 of 68 claims verified against
   an independent recomputation.
2. **`release/`** — the self-contained release, built by
   `scripts/make_release.py`: 115 files, 19.3 MB.
3. **`METHODS.md`** — the methods section, complete enough to reproduce the
   work without reading the code.

`DECISIONS.md` and `PLAN.md` travel with them as the record and the design.

## The PDF open item is dropped

**Reason: a typeset PDF is not a deliverable.** The markdown report is, and
it verifies clean. The PDF never reached the project folder across two
attempts — the markdown crossed from Windows both times, the PDF did not —
and chasing it further would spend effort on a convenience copy rather than
on anything the work rests on. `make_release.py` already copies any
root-level `*.pdf` into the release, and `release/README.md` now describes a
PDF as optional rather than missing, so building one later costs a single
command and changes nothing else. — Jaro's instruction, applied by Claude

## Open items resolved by the finished work

- The five v2 mismatches, and the one v3 introduced — applied in v3 and v4,
  re-verified each time, clean at v4.
- Which figure the paper rests on — Step 04d's, with the four honest lines
  and the fusion-weight sweep.
- How to phrase morphology's behaviour — *level*, not rising, per Step 04e.
- Whether Step 03's figure should be reissued — superseded by Step 04d.
- Whether model A should be handicapped to model B's feature count — no;
  late fusion replaced the concatenation instead.

## Open items left open, deliberately

These are recorded limitations, not unfinished tasks. Each is stated in the
report or in METHODS.md:

- **358 compounds carry stereochemistry the fingerprints discard, and 575
  assay rows could be recovered.** Acting on either would reopen Step 01 and
  rerun everything downstream. Recorded in the report's limitations.
- **Plate and batch effects cannot be ruled out**: the release carries no
  plate identifier, so a compound killing cells cannot be separated from a
  plate that behaved differently.
- **Why morphology is level rather than declining is unexplained.**
  Cytotoxicity was tested as the explanation and does not account for it
  (Step 04c). Step 04e then showed the apparent *rise* is not robust, which
  narrows the question without answering it.
- **Whether a true per-well cell count is worth fetching** from an external
  source. Out of scope here; it would strengthen the cheap control.

## State at close

Working tree clean, everything committed. `outputs.zip` and `release.zip`
are gitignored: both are archives of material already tracked, and neither
is an input to anything.

---

## Preparing the release for a public GitHub repo

### Found — three stale claims in the generated README

- The layout table named a **`verification/` folder that does not exist**.
  Verification output is flattened into `tables/verification__*` and
  `logs/verification__*` like every other step's. The row is removed, and
  the Verification section now says the folder is *created* when you run the
  script in place.
- **"sixty claims"** — the count had been 60 at v2 and is **68** at v4.
- **"115 files"** — that was the number of files *copied in*; the README,
  `DATA.md` and `MANIFEST.json` are generated afterwards, and `.gitignore`
  now too, so the real count is **119**.

### Decided

- **The counts are computed, not written down.** `make_release.py` reads the
  claim count and the match count out of the verification summary, and
  counts the files on disk *after* everything is written, patching the
  README last. A count in that file can no longer drift from the folder it
  describes. — Claude
- **The upstream licence is recorded: CC-BY-4.0, access open**, read from
  the Zenodo API record for 7589312 on 2026-12-17. It had been nowhere in
  the project; PLAN.md said only "openly licensed". `DATA.md` now carries it
  with the full creator attribution CC-BY requires, and tells the reader to
  confirm it against the record rather than trusting a date-stamped copy.
  — Claude
- **`DATA.md` now states plainly what upstream-derived material the release
  does carry**, because "no raw data included" was too comfortable a
  summary. The binary assay outcomes, the parent SMILES, one Cell Painting
  feature column and everything computed from them are all in there. They
  are redistributable under CC-BY-4.0 with attribution, which is why
  recording the licence mattered. — Claude
- **A `.gitignore` is generated into the release**, covering `.venv/`,
  `__pycache__`, a refetched `data/`, a rebuilt feature matrix, the
  `verification/` directory the script writes in place, and OS and WSL
  transfer cruft. — Claude
- **No LICENSE file was added.** The choice is Jaro's, and a repo published
  with the wrong one is worse than one published a day later. `README.md`
  states that no licence has been chosen and that default copyright
  therefore applies, and `make_release.py` copies a `LICENSE` from the
  project root into the release as soon as one exists. — Jaro's instruction

### Checked

- No file over 100 MB. Largest is 3.38 MB; whole folder 19.3 MB.
- None of the five Seal release files is present, and there is no `data/`
  directory.
- No API keys, tokens, private keys, `.env` or credential files; no e-mail
  address or other personal identifier anywhere in the folder.
- `DATA.md` gives record id, DOI, version, per-file size, MD5 and SHA-256,
  the refetch command that re-verifies them, the destination path, the
  derived matrix's SHA-256 and its rebuild command.

### Open — awaiting decision

- **Which licence.** Recommendation recorded in the reply, not acted on.
  — awaiting Jaro

---

## Claim 69, and a note on how the gap was found

### Found

- **The release already carried v4**, byte-identical to the project copy,
  and all five documents with a counterpart there — `DRAFT_report.md`,
  `METHODS.md`, `DECISIONS.md`, `PLAN.md`, `requirements.txt` — were
  identical. `DATA.md`, `README.md`, `MANIFEST.json` and the release's
  `.gitignore` are generated into the release only and have no counterpart
  to drift from.
- **A string screen for v2 text gave two benign hits**, both correct text:
  `9,301` is v4's corrected "across all 88 assays", and `monotonically` is
  the Summary's claim about *structure's* decay, not the fusion-sweep
  sentence v2 got wrong. A screen for a stale number cannot tell a number
  that moved from one that stayed put for a reason.
- **That second hit exposed a real gap**: the Summary's "decays
  monotonically" had never been an explicit claim. It was true, but true by
  luck of coverage rather than by test.

### Decided

- **Added as claim S4**, the 69th: an explicit strictly-decreasing test over
  model A's six within-assay band means, every step required to be below the
  one before. **69 of 69 match.**
  Model A: 0.6486, 0.6051, 0.5797, 0.5749, 0.5557, 0.5439; steps −0.0435,
  −0.0254, −0.0048, −0.0192, −0.0118. The claim's note says explicitly that
  this concerns structure's own curve and not the fusion sweep, which the
  report does not call monotonic — the two were conflated once already and
  should not be again. — Jaro's instruction, applied by Claude
- **A verification is only as good as its claim list.** The list was built by
  reading the report, which is exactly the step where a sentence can be
  missed. Three rounds of number-checking did not surface this; a sceptical
  grep did. — Claude

### Housekeeping

- `release/verification/` was left behind by running the verification inside
  the release to confirm it works there. Removed; `make_release.py` wipes and
  rebuilds the folder anyway, so it could not have survived a rebuild.
- README counts regenerated and checked against the folder: **119 files, 69
  claims, 69 of 69 matched** — each read off the folder and the verification
  summary rather than written down.

---

## The coverage pass: what 69 of 69 does not say

### The problem

`verify_report.py` checks 69 claims and all 69 match. That says the claims
are right. It does **not** say the claims cover the report, because the claim
list was built by reading the report — exactly the step at which a sentence
can be missed. One miss was already found by hand (claim S4). A clean result
on an incomplete list reads as a stronger guarantee than it is.

### Decided

- **`scripts/coverage_pass.py` walks the report one sentence at a time** and
  records a verdict per sentence: *checked* with the claim ids that test it,
  *not-a-claim*, or *unchecked*. The mapping is hand-written and fingerprinted
  against the sentence text, so a changed report makes the run fail rather
  than mislabel. The script tests nothing; it is a map of what was tested.
  — Jaro's instruction, applied by Claude
- **A sentence can be checked and still carry an untested clause**, and
  collapsing that to "checked" would be the same overstatement in miniature.
  Those clauses are named in an `untested_part` column and counted
  separately. — Claude

### Result, draft v4: 60 sentences

- **44 checked**, citing 67 of the 69 claims — but **16 of those carry an
  untested clause**, named individually.
- **1 not-a-claim** (a rhetorical bridge).
- **15 unchecked.**

Of the 15, **eleven are not numbers at all**: claims about the literature
(6, 7, 51), generalisations beyond the dataset (35, 42, 48, 50),
interpretations (43, 60), a procedural assurance (19), source metadata (78).
These are argument, and a reader should weigh them as argument. Sentence 50
is the paper's central methodological point and is **reasoned, not
measured**.

**Four are numbers that exist in the outputs but are never recomputed:**

| | Sentence | Where the number lives |
|---|---|---|
| 38 | morphology's rise "is not robust" | `step04e_strict_pairing__step04e_summary.json` |
| 64 | "only structure's decay is individually significant on both sets" | `step04f_all88_sensitivity__step04f_summary.json` |
| 73 | the cell-count column is a plate-normalised proxy | `step04_cell_data__cell_count_column_evidence.txt` |
| 34 | nearest bands are a few large assays | `step04d_paper_figure__per_band_counts.csv` |

**Sentence 38 is the one that matters.** It licenses the word *level* in the
Summary — the claim that morphology is flat rather than rising. Every
number in the report that depends on morphology being level rests on a Step
04e result the verifier never re-derives. The finding was recorded
(DECISIONS, Step 04e) and is not in doubt; it is unverified by the
independent route, which is a different thing and should be visible.

### Not acted on

No claim was added and no sentence of the report was changed. The pass is a
map, and the decision about what to do with the four numeric gaps is Jaro's.
— Jaro's instruction

### In the release

`tables/verification__coverage_table.csv` sits beside the claim table, with
the log and the summary JSON. The README's reading order puts it directly
after the claim table and says plainly: *69 of 69 says the claims are right,
not that the claims cover the report.*

---

## Closing the four numeric gaps

Each of the four was re-derived from the stored predictions, not read back
from the step summary JSON that produced it. **74 claims, 74 match.**

### [38] morphology's rise — the gap that mattered

This sentence licenses the word *level* in the Summary, so it was closed
first. Both halves reproduce Step 04e by an independent route:

- **R2m, holds on a balanced panel.** The 45 assays spanning all six bands,
  refitted: D **+0.0759, CI [+0.0327, +0.1293]**, excludes zero.
  Step 04e recorded +0.076 [+0.033, +0.129].
- **R2n, fails when paired.** Each assay split at its own median distance,
  floor 20 per class in each half: D **−0.0027, Wilcoxon p = 0.651**, does
  not reject. Step 04e reached the same verdict on a differently restricted
  set of 38 assays (p = 0.29). **The sign and the conclusion agree; the
  p-value differs because the assay set does**, and that is recorded in the
  claim's note rather than smoothed over.

### [64] the 88-assay intervals — right as written, but narrowly

Bootstrapped here from the pooled predictions, 400 whole-assay draws:

| | 55 assays | all 88 | significant on both |
|---|---|---|---|
| A | [−0.187, −0.032] | [−0.173, −0.023] | **yes** |
| C | [−0.155, −0.010] | [−0.144, **+0.001**] | no |
| E | [−0.123, −0.007] | [−0.107, **+0.006**] | no |
| D | [+0.022, +0.115] | [+0.006, +0.115] | **yes** |

Of the three *declining* models only A survives on both sets, so **"only
structure's decay is individually significant on both sets" is correct as
written** — D's change is a rise, not a decay.

But **D's rise also excludes zero on both sets**, so a reader who takes
"only" to mean "nothing else" would be misled. The claim's note says so, and
points at R2n as the separate reason not to lean on that rise. The sentence
was left alone; the ambiguity is recorded instead of edited away.

### [73] the cell-count column — half closed, half not

**R5/L5 settles "not a raw count" from the stored values themselves**:
4,008 of 9,301 are negative and 9,220 are non-integer, which a raw count
cannot be. Source column `Cells_Number_Object_Number`.

**"No per-plate baseline is recoverable from the release" is left
unchecked.** It is a claim about absence, and no test on these outputs can
reach it. Marked as such rather than passed off as covered. — Claude

### [34] band composition

**R1j**: the nearest band draws on **45 assays, median size 703**; the
furthest on **all 55, median 584** — fewer assays, larger ones. Noted in the
claim that *"a few"* describes the compounds, not the assays: 45 of 55
assays reach the nearest band, but contribute **2.8% of the rows**.

### A correction to the previous entry

The last entry, and `coverage_pass.py`'s own docstring, said the mapping was
"fingerprinted against the sentence text". **It was not** — verdicts were
keyed by position only, so an edit would have silently relabelled a
sentence. The fingerprint is now real: a sha1 prefix per sentence, checked
at run time, printing the sentence and exiting non-zero on a mismatch.
Tested by editing a sentence: it fires, names it, and refuses. — Claude

### Editorial

"This generalises beyond this dataset" → **"This argument generalises beyond
this dataset."** The reasoning that follows is sound, but the sentence
stated it as a measured result. It remains unchecked in the coverage table,
now honestly labelled as reasoning rather than measurement.
— Jaro's instruction

### Coverage now

**48 of 60 sentences checked** (18 carrying a named untested clause), 1
not-a-claim, **11 unchecked** — down from 15. All eleven remaining are
claims about the literature, generalisations, interpretations, a procedural
assurance, or source metadata. **None of them is a number.**

---

## The licence: Apache-2.0 for the code, CC-BY-4.0 for everything else

### Decided — Jaro's instruction

- **`LICENSE`** is the canonical Apache-2.0 text, **byte-identical to
  apache.org's**, so automated licence detection reads the repository
  correctly. It governs `scripts/` only.
- **`LICENSE-CC-BY-4.0.txt`** is the canonical CC BY 4.0 legal code, also
  unmodified. It governs the data, figures, tables and prose.
- **`COPYRIGHT.md`** says which licence applies to which file, and why.
- **`NOTICE`** carries the attribution Apache-2.0 asks distributors to
  preserve, and repeats the CC-BY attribution.

### The reasoning, recorded because it will be asked

**Apache-2.0 for the code, rather than MIT.** This work is a methodological
critique of published results. Apache grants patent rights explicitly and
requires modified files to be marked as changed — both worth having when
someone reuses the estimator and reports a different number from it. MIT was
the shorter alternative; the patent grant and the change-marking decided it.

**CC-BY-4.0 for the rest is not a preference.** The upstream deposit is
CC-BY-4.0 and this repository redistributes material derived from it — the
binary assay outcomes, the parent SMILES, one Cell Painting feature column,
and the fingerprints and distances computed from those structures. CC-BY
permits that and requires attribution. Keeping the derived material under
the same licence discharges the obligation and keeps downstream reuse
compatible. **Only the code licence was ever a free choice.**

### Note

`COPYRIGHT.md` asks anyone reusing the analysis to note that **the findings
here differ from the upstream paper's**. The upstream authors' data made
this critique possible; the critique should not be mistaken for their work.
— Claude

### Also fixed

Two counts in the generated README had gone stale as the claim list grew:
the prose "69 of 69 says the claims are right", which is now read from the
verification summary like every other count, and the coverage section's
claim that some unchecked sentences were numbers `verify_report.py` does not
recompute — true when written, false once the four gaps were closed.

---

## Meeting the objection in its own paragraph

### The change

Result 5's closing sentence said *"Precision falls slightly, so only
structure's decay is individually significant on both sets."* True as
written — D's change is a rise, not a decay — but it leaned on the reader
supplying that qualifier, and the fact that cut against it sat two sections
away. It now reads:

> Precision falls slightly: of the three declining models, only structure's
> decline keeps an interval clear of zero on both sets. Morphology's rise
> clears zero on both as well, but it is the same rise that fails the paired
> half-against-half test in result 2, so it does not stand as a second
> finding.

The finding is unchanged. What changed is that **the paragraph now states
the strongest objection to itself and answers it**, instead of leaving it to
a reader who happens to remember result 2. — Jaro's instruction

### Claims

- **R5s** reworded to match, and its note no longer has to carry the
  caveat — the report carries it now.
- **R5t added**: morphology's rise clears zero on both sets. The new
  sentence makes a positive numeric assertion, so it gets its own claim
  rather than leaning on a note inside another one. **75 claims, 75 match.**

### The fingerprint guard earned its place

Splitting one sentence into two shifted every index after it. The guard
**caught all fourteen affected sentences** — eleven as changed fingerprints,
three as unmapped — named each one, and exited non-zero. Without it the map
would have silently relabelled the whole Limitations section. The verdicts
were then re-derived deliberately, not patched to make the error go away.
— Claude

### Coverage now

**61 sentences: 49 checked, 1 not-a-claim, 11 unchecked.** Every one of the
73 claim ids cited by the map is a real claim. Two claims are cited by no
sentence — **R2g and R2h**, the sweep's endpoint checks, which verify that
weight 0 reproduces A and weight 1 reproduces D. They are internal
consistency checks on the sweep rather than assertions in the report, so
nothing cites them, and that is correct.

---

## Citations, and the em dashes

### Citations

Three references sat in the list and were cited nowhere. Each is now cited
at the place the report already relies on it, with no new reference added
and no new claim made:

- **Hosni et al. (2026)** at the distance measure and the continuous
  applicability-domain framing, since nUNC is their method.
- **Camilleri et al. (2024)** where published demonstrations of morphology
  beating structure on novel chemistry are discussed.
- **Seal et al. (2026)** at the cell-count result, that being the
  cell-count-alone paper.

All four references are now cited exactly once. The reference list itself is
untouched. — Jaro's instruction

**The citations are themselves untested claims**, and the coverage table now
says so: sentences 21 and 55 gained an entry in `untested_part` recording
that the attribution is bibliographic and nothing here checks it. Sentence
51 stays unchecked, with its note updated to say that it now names a
specific paper rather than gesturing at a literature, which makes it
checkable in principle and still unchecked in fact. — Claude

### Em dashes

Removed from `DRAFT_report.md` (11), `METHODS.md` (16) and `COPYRIGHT.md`
(5). `README.md` and `DATA.md` had none: they are generated by
`make_release.py` and were written with ASCII hyphens. `DECISIONS.md` is
left alone, being a log.

Each was rewritten rather than substituted: parenthetical asides became
parentheses, appositions became commas, and a few became colons or a full
stop. No double hyphen was introduced anywhere.

**The counts that had to survive, and did:**

| file | em (U+2014) | en (U+2013) | minus (U+2212) | `--` |
|---|---|---|---|---|
| DRAFT_report.md | 11 → **0** | 4 → **4** | 15 → **15** | 6 → 6 |
| METHODS.md | 16 → **0** | 5 → **5** | 4 → **4** | 22 → 22 |
| COPYRIGHT.md | 5 → **0** | 0 → 0 | 0 → 0 | 3 → 3 |

Numeric ranges such as `0.70–0.75` and `4722–4743` and negative numbers such
as `−0.105` are untouched, which was the risk worth guarding: a careless
substitution across the file would have silently corrupted every result in
the report.

### The guard fired, as expected

The coverage fingerprints caught **exactly the eight sentences** the edits
touched, and no others. Each was re-read and its verdict re-derived before
the fingerprint was regenerated; three changed, five were confirmed
unchanged. The sentence count stayed at 61, so nothing shifted underneath.

**75 claims, 75 match. Coverage: 61 sentences, 49 checked, 11 unchecked.**

---

## Subtitle, attribution, and reference titles

### Subtitle

> The apparent rescue is a blending weight, not new information

became

> The apparent improvement depends on how the two models are averaged

The old wording could be read as saying the analysis contains nothing new,
which is the opposite of what it meant. The new one says what the sweep
actually shows. — Jaro's instruction

### The Seal et al. (2026) citation moved out of the finding

The sentence read that the cell count *"does what the entire 1,781-feature
profile does (Seal et al. 2026)"*, which made this report's own result look
like a restatement of theirs. The citation now stands in its own sentence:

> Seal et al. (2026) report the same for cell count alone on a different
> compound panel.

The finding stays the author's; the corroboration is attributed separately
and claims no more than it should. **Nothing in the report depends on it**,
and the coverage table says so: sentence 56 is **unchecked**, with the note
recording that checking it would mean reading their paper, not rerunning
anything here. — Jaro's instruction

### Reference titles

Added to all four, **looked up in Crossref rather than written from
memory**, and each confirmed against the volume, issue and page numbers
already in the list:

| | Title | Matched on |
|---|---|---|
| Seal 2023 | Merging bioactivity predictions from cell morphology and chemical fingerprint models using similarity to training data | `10.1186/s13321-023-00723-x`, J. Cheminform. 15 |
| Seal 2026 | Counting cells can accurately predict small-molecule bioactivity benchmarks | DOI in the reference, Nat. Commun. 17 |
| Camilleri 2024 | Cell Painting and Chemical Structure Read-Across Can Complement Each Other for Rat Acute Oral Toxicity Prediction in Chemical Early Derisking | vol 37, issue 11, pp. 1851–1866 |
| Hosni 2026 | Explicit Applicability Domain Calculations Can Help Determine When Uncertainty Estimates Are Less Reliable | vol 11, issue 3, pp. 4722–4743 |

Authors, journals and page details are unchanged. Each reference is kept on
**one line**, because `coverage_pass.py` recognises a reference by the line's
opening author and a wrapped continuation would be parsed as prose.

**Worth a second look**: the Camilleri title is about read-across and Cell
Painting *complementing each other* for rat acute oral toxicity. The report
cites it for *"published demonstrations of phenotypic profiling outperforming
structure on novel chemistry"*. Now that the title is visible, a reader can
judge that fit for themselves, which is the argument for showing titles at
all. Flagged, not changed. — Claude

### The guard, again

Adding one sentence shifted every index after it. The pass asserted that
**no sentence before the insertion point moved**, then the shifted verdicts
were carried across and the two genuinely affected ones re-derived.

**75 claims, 75 match. Coverage: 62 sentences, 49 checked, 12 unchecked.**

---

## Characterising Seal et al. (2026) correctly, and scoping result 3

### What the earlier sentence got wrong

It read *"Seal et al. (2026) report the same for cell count alone on a
different compound panel."* That was a paraphrase of a paper nobody on this
side had read, and it was wrong in a way that happened to flatter this
report: it made their work sound like corroboration when **the relevant part
of it is a counter-example**.

Jaro read the paper and supplied the correct characterisation. I checked it
against the abstract in the Crossref record for
`10.1038/s41467-026-68725-5`, which states it plainly: many assays in widely
used benchmarks relate to cell health and cytotoxicity, counting cells
therefore achieves unexpectedly high performance on them, and **on a
24-protein-target benchmark built to exclude such assays, Cell Painting
models outperformed the cell-count baseline**. The two sentences now in
result 3 say exactly that.

### The limitation this forces

One sentence added to Limitations:

> The panel used here is an existing benchmark of the kind Seal et al.
> (2026) identify as viability-biased, which is the most likely reason a
> cell count does so much of the work, so result 3 should not be read as a
> general claim about morphological profiling.

**Result 3 is the one finding in this report with a published
counter-example, and the report now says so in its own voice.** The sentence
scopes result 3 and nothing else; results 1, 2 and 4 do not rest on it, and
the diff confirms those sections are byte-identical. — Jaro's instruction

### Coverage

Three new sentences, all three **unchecked**, which is the honest verdict:
two are statements about another group's paper and the third is an
interpretive scoping claim resting on a classification of this panel that
**was never tested here** (no assay of the 55 was examined for viability
bias in this work). Sentence 57's note records that it is the strongest
published counter-evidence to result 3 and is reported for that reason.

### How the remap was done

The index shift was **derived, not assumed**: every old sentence was located
in the new report by its own fingerprint, and the correspondence came out as
+0 up to 55, +1 through the cytotoxicity and Results 5 material, +2 after
the Limitations insertion. Exactly one old entry had no match (the sentence
replaced) and exactly three new indices had no predecessor (56, 57, 78).
Verdicts were carried across by that matching rather than by arithmetic, and
the script asserts the map and the report agree on the sentence set.

**75 claims, 75 match. Coverage: 64 sentences, 49 checked, 14 unchecked.**

---

## A pointer from result 3 to its own limitation

### The problem

The limitation added in the previous entry is load-bearing: a reader who
stops at result 3 takes away something the Limitations section later
retracts. Burying a caveat two sections from the claim it qualifies is the
same failure this report criticises elsewhere, only applied to itself.

### The change

Half a sentence, clause-attached at the end of the paragraph that cites Seal
et al. (2026), so the finding is stated and then placed in one breath:

> ... the full profiles did beat a cell-count baseline; **the panel used
> here is one of the existing kind, and Limitations scopes result 3
> accordingly.**

The limitation is **not restated**, only pointed at, and the finding is not
hedged: result 3 still says a cell count does what the full profile does.
What changed is that a reader now learns, at the claim, that its scope is
qualified. — Jaro's instruction

### Coverage

Sentence 57 now carries three assertions and its note separates them,
because they are not equally trustworthy:

1. that the full profiles beat a cell-count baseline on their 24-assay
   benchmark: **their result**, and the strongest published counter-evidence
   to result 3;
2. that this panel is one of the existing viability-biased kind: **a
   classification nobody checked in this work** - no assay of the 55 was
   examined for viability bias;
3. the cross-reference to Limitations: true by inspection.

Verdict **unchecked**, on the strength of the second.

### The guard

One clause added, no sentence boundary crossed. The pass confirmed **only
sentence 57 moved** and the count held at 64, which is what a semicolon
should do and worth verifying rather than assuming.

**75 claims, 75 match. Coverage: 64 sentences, 49 checked, 14 unchecked.**

---

## The report is finished

### The byline

> **J.-J. Roukens** · Draft v4, 17 December 2026

became

> **J.-J. Roukens** · 17 December 2026

The document is finished and no longer a draft. — Jaro's instruction

### What that quietly broke, and how it was kept

Both scripts pinned themselves to the report with `re.search(r"Draft
(v\d+)")`. **Removing the marker would have made that match nothing**:
`verify_report.py` would have printed "no version line" and shouted its
warning on every clean run, and `coverage_pass.py` would have recorded the
report as "unknown". The guard would not have failed loudly; it would have
stopped guarding and kept running, which is worse.

A shared `report_version()` now pins on the **byline date** instead, and
still reports a draft marker if one ever reappears. `REPORT_VERSION` is
`"final, 17 December 2026"`.

**Tested rather than assumed**, on copies:

| byline on disk | read as | guard fires |
|---|---|---|
| `· 17 December 2026` | `final, 17 December 2026` | no, correct |
| `· 18 December 2026` | `final, 18 December 2026` | **yes** |
| `· Draft v5, 17 December 2026` | `v5` | **yes** |
| no byline | `no byline` | **yes** |

— Claude

### Note on the filename

`DRAFT_report.md` keeps its name. Renaming it would touch the release
layout, `make_release.py`, both scripts and every reference in METHODS.md
and DECISIONS.md, and nothing was asked for beyond the byline. Recorded
because the name now disagrees with the document's own status, and somebody
will notice.

**75 claims, 75 match. Coverage: 64 sentences, 49 checked, 14 unchecked.**
