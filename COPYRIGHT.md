# Licensing

This repository holds two kinds of material, and one licence does not fit
both. The split is deliberate, and the second half of it is not a free
choice: the data here derive from a CC-BY-4.0 deposit, so they stay
CC-BY-4.0 and carry its attribution.

| What | Licence | File |
|---|---|---|
| **Code**, everything under `scripts/` | Apache License 2.0 | `LICENSE` |
| **Data, figures, tables and prose**: `predictions/`, `figures/`, `tables/`, `logs/`, and the Markdown documents | Creative Commons Attribution 4.0 International | `LICENSE-CC-BY-4.0.txt` |

`LICENSE` is the plain Apache-2.0 text so that automated licence detection
reads the repository correctly. It governs the code only. `NOTICE` carries
the attribution Apache-2.0 asks distributors to preserve.

## Why Apache-2.0 for the code

This work is a methodological critique of published results. Apache-2.0
grants patent rights explicitly and requires that modified files be marked
as changed. Both are worth having when someone reuses the estimator and
reports a different number from it. MIT would have been the shorter
alternative; the explicit patent grant and the change-marking requirement
decided it.

## Why CC-BY-4.0 for everything else

Not a preference. The upstream deposit (Zenodo 7589312) is licensed
CC-BY-4.0, and this repository redistributes material derived from it:

- the binary assay outcomes (`label_active`) in every file under
  `predictions/`;
- the parent structures as SMILES in
  `tables/step01_standardise_audit__standardised_structures.csv`;
- one Cell Painting feature column in
  `predictions/step04_cell_data__cell_count_proxy_9301.npz`;
- the fingerprints and distances computed from those structures.

CC-BY-4.0 permits that redistribution and requires attribution. Keeping the
derived material under the same licence discharges the obligation and keeps
downstream reuse compatible.

## Attribution required when you reuse the data

> Seal S., Yang H., Trapotsi M. A., Singh S., Carreras-Puigvert J.,
> Spjuth O., Bender A. (2023). *Merging Bioactivity Predictions from Cell
> Morphology and Chemical Fingerprint Models Using Similarity to Training
> Data.* Zenodo. https://doi.org/10.5281/zenodo.7589312 , licensed
> CC-BY-4.0. *J. Cheminformatics* 15:56,
> https://doi.org/10.1186/s13321-023-00723-x

The upstream licence was read from the Zenodo API record on 2026-12-17
(`metadata.license` = `cc-by-4.0`, `access_right` = `open`). A deposit can
be revised; confirm it against the record before relying on this.

If you reuse this repository's own analysis (the report, the figures, the
derived tables), please also cite it, and note that the findings here
differ from the upstream paper's.

## What is not licensed here

The 1.1 GB of raw data and the 56 MB derived feature matrix are **not in
this repository**. They come from the Zenodo deposit under its own terms.
`DATA.md` records their checksums and how to refetch them.
