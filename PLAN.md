# Does the cell assay help when chemistry gets strange?

Project plan — 15 December 2026
Author: Jaap-Jan Roukens

---

## What this is

Desk work on two published, openly licensed datasets. No new compounds, no lab
work, nothing synthesised or tested.

Models that predict whether a compound is active from its chemical structure
work well on familiar chemistry and badly on unfamiliar chemistry. The question
is whether describing a compound by what it does to cells — a Cell Painting
assay — brings the prediction back when structure alone has failed.

A 2024 Bayer study saw exactly this crossover on 226 compounds, using a split
they assigned by hand. This does it on 9,301 compounds with a measured
distance, and adds the control they didn't run.

The whole thing comes down to one figure.

---

## The question

Three things, in order:

1. Does prediction get worse as a compound gets further from the training set?
2. Do the cell images bring it back?
3. Or is the gain just the compound killing cells, which a far cheaper
   measurement would also detect?

---

## Already done

Steps 00 and 01 are complete and stand unchanged.

Data fetched from Zenodo 7589312 and checksum-verified. Structures standardised
to the parent fragment, fingerprints computed, tables joined on the
14-character InChIKey block. 400 stereochemically ambiguous blocks dropped,
leaving 9,301 compounds. 55 assays locked, by a floor of 20 actives and 20
inactives per test fold, applied after the drop. All 88 kept as a sensitivity
analysis.

Findings and decisions live in DECISIONS.md. This file is the design only.

---

## Step 02 — Splits

Within each assay, 5-fold cross-validation where whole structural clusters are
held out, with a minimum Tanimoto distance between training and test clusters.
This forces the test compounds to be unfamiliar chemistry rather than near
neighbours of the training set.

Every row sharing a connectivity block stays on the same side of every split,
and scaffold grouping sits above the block level.

*Figure:* distance from each test compound to its training set, random split
against cluster split, to show the split did what it was meant to.

---

## Step 03 — Structure model and distance

Random forest on fingerprints alone. For every test compound, record its
distance to the training set: the mean Tanimoto distance to its three nearest
training neighbours, standardised against the training distribution.

Keep the distance as a sliding scale, not a yes-or-no. Band it for plotting.

Judge performance on balanced accuracy, with MCC alongside. Not raw accuracy —
the proportion of actives can differ between bands, and raw accuracy would move
for that reason alone.

Report how many actives and inactives fall in each band. A band with too few is
reported as "too few to say", not as a point with wide error bars.

*Figure:* balanced accuracy against distance band, with the number of compounds
per band shown. **This is the go/no-go.** If performance does not fall as
distance rises, there is nothing to rescue and the project stops here.

> **Note added after Step 03b — the pooled presentation above is superseded.**
> Step 03 reported this curve pooled across assays. Step 03b showed that pooling
> is confounded: assay size and distance are nearly the same axis, so the near
> bands are three or four large assays and the far bands are all 55. The design
> above stands and the go/no-go passes; only the averaging is wrong. Corrected
> within-assay balanced accuracy, assay held constant:
>
> | Band | Pooled, as Step 03 reported | Within assay, corrected |
> |---|---|---|
> | 0.50–0.55 | 0.647 | 0.649 |
> | 0.55–0.60 | 0.618 | 0.605 |
> | 0.60–0.65 | 0.626 | 0.580 |
> | 0.65–0.70 | 0.642 | 0.575 |
> | 0.70–0.75 | 0.625 | 0.556 |
> | 0.75+ | 0.616 | 0.544 |
>
> Change across that range: pooled −0.031 and not monotonic; within assay
> **−0.105**, 95% CI [−0.177, −0.025], declining in 99.5% of whole-assay
> bootstrap resamples. The decay is real, monotonic and about three times what
> pooling showed, and it does not stop at 0.55. Read Step 03's numbers through
> this note. Step 04 onward is analysed within assay.

---

## Step 04 — Add the cell data

Two further models, trained and evaluated on exactly the same splits:

- structure plus the full Cell Painting profile
- structure plus cell count alone

All cell-feature preprocessing — imputation, scaling, filtering — fitted inside
each training fold only.

Cell count is the cheap control. The crudest thing a photograph of cells tells
you is how many survived. If that single number does as well as the full
profile, then what looks like morphology predicting activity is mostly
cytotoxicity.

**The cell-count column is `Cells_Number_Object_Number`.** There is no column
in the Cell Painting table that literally counts cells: it holds per-object
features aggregated by median and carries no image-level count. The column
named above is the median per-object index. CellProfiler numbers objects 1..N
and the median of 1..N is (N+1)/2, so the value is strictly increasing in the
number of cells, and per-plate normalisation is affine and preserves that.
`Cytoplasm_Number_Object_Number` and `Nuclei_Number_Object_Number` are
bit-for-bit the same numbers and must not be added alongside it.
`Cells_Children_Cytoplasm_Count` is constant at zero and carries nothing.

The identification is evidence-based, not assumed: the column correlates
+0.53, +0.43 and +0.29 with the three crowding measures and −0.58 with cell
area. More cells, more crowding, less room each. Nothing else in the table has
that signature. `scripts/identify_cell_count_column.py` reproduces it and
writes the evidence to `step04_cell_data/cell_count_column_evidence.txt`.

State the limit plainly in Step 05: this is a **normalised proxy for cell
count, not a raw count**. An absolute number of cells is not recoverable from
this file. The control is still the right control — it is one cheap number
standing for "how many survived" — but it must not be written up as a cell
count when it is a monotone surrogate for one.

**Analysed within assay, not pooled.** Step 03b found the pooled Step 03 curve
is confounded. Assay size and distance are very nearly the same axis — Pearson
−0.94 between log assay size and median distance — so the near bands are three
or four large assays and the far bands are all 55. Pooling turned a real,
monotone decay of −0.105 balanced accuracy into −0.031 that was not monotonic.
Pooled balanced accuracy is also not a weighted average of per-assay balanced
accuracy under any single weighting, because its sensitivity term is weighted
by active counts and its specificity term by inactive counts.

So every comparison in this step is made within assay and then averaged across
assays. Never by pooling compounds across assays. Specifically:

- The band effect is estimated with assay fixed effects, weighting each assay
  equally and, inside an assay, its actives and inactives equally.
- All three models are evaluated on **exactly the same test compounds**. If a
  compound is dropped for a missing cell feature, it is dropped from all three,
  including the structure-only model, which does not need the cell data. Any
  other rule compares models on different compounds and the comparison means
  nothing. The count dropped is reported per assay and per band, and if the
  drop is large enough to move a band below its floor, that band is reported as
  "too few to say" for all three models alike.
- The comparison between the three models is paired on assay and band. The
  three models share the same splits, so each assay gives three numbers for
  the same compounds and the pairing is exact.
- Intervals come from resampling whole assays, not compounds. Compounds inside
  an assay share a model, a training set and a label source, so they are not
  independent.
- A pooled number may be shown for continuity with Step 03, but it is labelled
  as pooled and no claim rests on it.

*Figure — the one the paper rests on:* balanced accuracy against distance band,
three lines, one per model, estimated within assay. Legend defining each line.
Number of compounds per band shown, and the number of assays behind each band.

---

## Step 05 — Write up

Three paragraphs and the figure. What was found, what it means, what it does
not cover.

---

## Not doing, and why

These were in an earlier version of this plan and were removed deliberately.
They are not forgotten; they are a second piece of work if the first one
produces something.

- Calibrated probabilities (cross Venn-ABERS)
- Decision curve analysis and net benefit
- Cost ratios and break-even curves
- Corrections per 100 assays purchased
- Prevalence as a parameter
- External validation on the Bayer 226-compound set

They were cut because together they made a project that could not be checked by
the person running it, which is worse than a smaller result that can be.

---

## Known limitations, to state plainly

Labels are binary hit calls of varying quality from public databases, and their
apparent hit rate is manufactured — the majority class was downsampled to a 3:1
cap, so prevalence here is not a real screening rate. Compounds are drug-like
molecules from ChEMBL and PubChem, not agrochemicals. Cells are U2OS only.
Profiles are medians across doses.

---

## Working rules

Each step is its own script, writing into a folder named after that script, and
stops for review before the next one runs.

Every table has column headers stating the quantity and its units. Every figure
has a legend defining each colour, shape and line, and states how many
compounds are behind it.

Claude may propose edits to this file and shows the diff before applying them.

---

## What Jaro decides

- Whether each figure is biologically plausible — whether the distant compounds
  are distant for a sensible reason, or are all one odd class.
- Whether the result is worth the second piece of work listed above.

---

## References

Hosni Z., Gillet V.J., Marchese Robinson R.L. (2026) *ACS Omega* 11(3),
4722–4743. doi:10.1021/acsomega.5c11875

Seal S. et al. (2023) *J. Cheminformatics* 15:56.
doi:10.1186/s13321-023-00723-x

Seal S., Dee W., Shah A. et al. (2026) Counting cells can accurately predict
small-molecule bioactivity benchmarks. *Nature Communications*.
doi:10.1038/s41467-026-68725-5

Camilleri F., Wenda J.M., Pecoraro-Mercier C., Comet J.-P., Rouquié D. (2024)
*Chem. Res. Toxicol.* 37(11), 1851–1866. doi:10.1021/acs.chemrestox.4c00169
Data: github.com/Bayer-Group/cellPainting_acuteTox
