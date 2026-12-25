# Cell Painting does not rescue bioactivity prediction on unfamiliar chemistry

### The apparent improvement depends on how the two models are averaged

**J.-J. Roukens** · 17 December 2026

---

## Summary

Models that predict compound bioactivity from chemical structure degrade as
test compounds become structurally unlike the training set. Phenotypic
profiling is widely proposed as the remedy, on the reasoning that cells respond
to what a molecule does rather than to what it looks like. Testing this on
9,112 compounds across 55 public assays, with whole structural clusters held
out, I find that it does not work, and that the published signature of it
working can be produced without any new information at all.

Structure-based prediction decays monotonically with distance from the training
set, and a conventional pooled analysis understates that decay threefold.
Morphology does not reverse the decay: it is level where structure declines,
and blending the two flattens the curve purely as arithmetic. Combining the two
models is not better than structure alone anywhere, and is measurably worse at
moderate distances. The only measurable improvement over structure alone comes
from a single cell-count number, and it is worth about one hundredth of
balanced accuracy.

---

## Data and design

Compounds, morphological profiles and assay outcomes come from one public
deposit (Seal et al. 2023, Zenodo 7589312): Cell Painting profiles in U2OS
cells with binary outcomes in 88 assays drawn from ChEMBL and PubChem.

Structures were standardised to the parent fragment and 1,024-bit radius-2
Morgan fingerprints recomputed from the released identifiers. Groups of
stereoisomers sharing a single assay label were removed, since the label cannot
be attributed to one isomer, leaving 9,301 compounds across all 88 assays.
Assays were kept where every cross-validation test fold held at least 20 actives
and 20 inactives, leaving 55 assays covering 9,112 compounds; all 88 were
retained as a pre-specified sensitivity analysis. No
assay was selected using any model outcome.

Within each assay, compounds were clustered by structure and whole clusters
held out across five folds, so a test compound is unfamiliar chemistry rather
than a near neighbour of its training set. Each test compound carries a
distance: the raw mean Tanimoto distance to its three nearest training
compounds, kept as a continuous axis rather than thresholded into in-domain and
out-of-domain (Hosni et al. 2026). A variant standardised against each
assay's training distribution was computed as a check and gives the same
shape; no number reported here rests on it.

Four models were trained on identical splits and scored on identical test
compounds: structure alone (A); structure plus one cell-count column (C);
morphology alone (D); and a late fusion averaging the predicted probabilities
of the structure and morphology forests at a weight fixed in advance (E). No
compound was dropped for a missing cell feature, because there were none, so
the four test sets are identical by construction. Every estimate is made within
assay and then averaged across assays; compounds are never pooled across
assays, and intervals come from resampling whole assays.

---

## Results

### 1. Structure-based prediction decays, and pooling hides most of it

Balanced accuracy for structure alone falls from 0.649 in the nearest
reportable band to 0.544 in the furthest. Estimated within assay that is a
change of −0.105, declining in 99.5% of 400 whole-assay bootstrap resamples;
both figures come from the same within-assay fit. A model-free check agrees: splitting
each assay at its own median distance, the far half is worse in 40 of 55
assays, Wilcoxon p = 0.00002.

The conventional analysis, pooling compounds across assays, gives −0.031 and is
not monotonic. Assay size and distance are nearly the same axis: the
correlation between log assay size and median distance is −0.94, because a
larger assay packs its chemical space more densely and its test compounds sit
closer to their training set. The nearest bands are therefore a few large
assays seen close up, while the furthest draw on all of them. **Any
applicability-domain analysis that pools across assays of differing size will
understate the decay it is trying to measure.**

### 2. Morphology does not rescue, and the crossover is a dial

Morphology alone is indistinguishable from chance on the two nearest bands
(0.498 and 0.500) and reaches 0.564 at the furthest. Its apparent rise is not
robust (it holds on a balanced panel and fails a paired half-against-half
test), so the defensible statement is the weaker and sufficient one: morphology
is *level* across the distance range while structure, the cheap control and
late fusion all decline.

Late fusion flattens the structural decay, from −0.105 to −0.061. But sweeping
the fusion weight by hand from pure structure to pure morphology moves the
change smoothly from −0.105 to +0.066, crossing zero only near a weight of
0.68. Three of the twenty steps reverse, by 0.0002, 0.0039 and 0.0093 against a
range of 0.171. Blending a level model into a declining one flattens the
result whatever the level model knows. **The crossover is a property of the
blend, not evidence that morphology understands distant chemistry.**

Flattening is also not the same as helping. Paired on assay and Holm-corrected,
late fusion is not distinguishable from structure alone in any of the three
furthest bands, nor from the cheap control. At moderate distance it is
measurably worse than structure alone (−0.038, CI [−0.067, −0.009] at
0.55–0.60). Combining the two modalities buys nothing anywhere and costs
something where structure still works.

This argument generalises beyond this dataset. The horizontal axis is distance
from the *structural* training set. A structure-blind model has no reason to
degrade along it, so any such model will appear to rescue performance at high
distance whether or not it carries relevant information. Published
demonstrations of phenotypic profiling outperforming structure on "novel
chemistry" (Camilleri et al. 2024) have this shape and would benefit from the
same control.

### 3. One number is the only thing that measurably helps

Structure plus a single plate-normalised cell-count proxy decays −0.080,
against −0.105 for structure alone. It is the only pairwise comparison that
survives correction: C over A is +0.012 at 0.70–0.75 (Holm p = 0.0008, better
in 70.9% of assays) and +0.015 at 0.75+. The crudest thing a photograph of
cells reports (roughly how many survived) does what the entire 1,781-feature
profile does, and the entire profile adds nothing detectable on top. Seal et
al. (2026) report cell count matching full Cell Painting profiles on existing
benchmarks, and attribute that to those benchmarks being biased toward
viability-related endpoints. On a curated 24-assay protein-target benchmark of
their own, the full profiles did beat a cell-count baseline; the panel used
here is one of the existing kind, and Limitations scopes result 3
accordingly.

Distant compounds are indeed more cytotoxic: the count proxy sits 1.869 lower
in the furthest band than the nearest, and the cytotoxic decile grows from 8.0%
to 13.4%, both in 100% of resamples. But cytotoxicity does not become a better
*marker of activity* further out (paired within assay, −0.0002, p = 0.59), so
this does not explain morphology's behaviour.

### 4. Beyond moderate distance, nothing separates

Past roughly 0.65 Tanimoto distance (71% of the compounds), all four models sit
between 0.54 and 0.58 with heavily overlapping intervals, and only
one pairwise difference survives correction. Out there the choice of model is
close to immaterial and every model is weak.

### 5. The pre-specified sensitivity analysis holds

Refitting on all 88 assays, including the 33 excluded by the fold-level floor,
leaves the primary curves bit-identical and every conclusion standing. All four
signs are kept, the ordering is unchanged, and every interval overlaps its
55-assay counterpart (A −0.092, C −0.072, E −0.050, D +0.060). Precision falls
slightly: of the three declining models, only structure's decline keeps an
interval clear of zero on both sets. Morphology's rise clears zero on both as
well, but it is the same rise that fails the paired half-against-half test in
result 2, so it does not stand as a second finding.
The held-back assays land almost entirely at the far end (0.8% of the nearest
band against 33.6% of the furthest), which is the same size-distance coupling
as in result 1, seen from the other side.

---

## What this means

For practice: if a compound is structurally far from what a model was trained
on, a phenotypic profile will not restore the prediction. If a morphological
measurement is made anyway, a cell count captures what it offers for this
purpose.

For method: an applicability-domain curve estimated by pooling across assays is
biased toward understating decay; concatenating binary fingerprints with
thousands of continuous morphological features lets the continuous features
crowd structure out of the model entirely (a concatenated model here tracked
morphology alone to within 0.008 balanced accuracy and agreed with it on 95.3%
of class calls, despite its label); and a structure-blind comparator plotted
against a structural distance axis will flatter itself.

---

## Limitations

The cell-count column is a plate-normalised monotone proxy derived from the
median object index, not a raw count, and no per-plate baseline is recoverable
from the release, so a compound killing cells cannot be separated from a plate
that behaved differently. Concentration could not validate it: the released
profiles are medians across doses and 90% of recorded concentrations fall
within 2% of one nominal value. The panel used here is an existing benchmark
of the kind Seal et al. (2026) identify as viability-biased, which is the most
likely reason a cell count does so much of the work, so result 3 should not be
read as a general claim about morphological profiling.

Labels are binary hit calls of varying quality, and their prevalence was
manufactured by downsampling the majority class to a 3:1 cap, so no
prevalence-dependent metric is reported. The released table does not match the
published description of its own filtering: minority classes as low as 25 are
present where the source paper describes a floor of 100.

Fingerprints were computed without stereochemistry, so 358 compounds carrying
defined stereocentres are indistinguishable from their mirror images. Cells are
U2OS only; profiles are medians across doses.

---

### References

Seal S. et al. (2023) Merging bioactivity predictions from cell morphology and chemical fingerprint models using similarity to training data. *J. Cheminformatics* 15:56.
Seal S. et al. (2026) Counting cells can accurately predict small-molecule bioactivity benchmarks. *Nature Communications*, doi:10.1038/s41467-026-68725-5.
Camilleri F. et al. (2024) Cell Painting and Chemical Structure Read-Across Can Complement Each Other for Rat Acute Oral Toxicity Prediction in Chemical Early Derisking. *Chem. Res. Toxicol.* 37(11):1851–1866.
Hosni Z., Gillet V.J., Marchese Robinson R.L. (2026) Explicit Applicability Domain Calculations Can Help Determine When Uncertainty Estimates Are Less Reliable. *ACS Omega* 11(3):4722–4743.
