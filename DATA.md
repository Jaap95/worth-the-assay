# Data not included in this release

Two raw files (1.1 GB) and one derived matrix (56 MB) are left out.
Both are reproducible, and both are pinned by checksum so that a
refetch or a rebuild can be verified rather than trusted.

## Raw data

Zenodo record **7589312**, concept DOI `10.5281/zenodo.7589312`, record version 2.  
Deposited with 10.1186/s13321-023-00723-x.

**Licence of the upstream data: CC-BY-4.0** (`metadata.license` is
`cc-by-4.0`; `access_right` is `open`), read from the Zenodo API
record on 2026-12-17. Redistribution and derivative works are
permitted with attribution. The attribution this release carries:

> Seal S., Yang H., Trapotsi M. A., Singh S., Carreras-Puigvert J.,
> Spjuth O., Bender A. (2023). *Merging Bioactivity Predictions from
> Cell Morphology and Chemical Fingerprint Models Using Similarity to
> Training Data.* Zenodo. https://doi.org/10.5281/zenodo.7589312 ,
> licensed CC-BY-4.0. *J. Cheminformatics* 15:56,
> https://doi.org/10.1186/s13321-023-00723-x

Confirm the licence against the record before relying on this: it is
recorded here as read on one date, and a deposit can be revised.

Refetch with `.venv/bin/python scripts/step00_fetch.py`, which
re-reads the expected MD5 and size from the Zenodo API, compares
both against the downloaded bytes, and refuses to proceed on any
mismatch. It then sets the files read-only (mode 0444).

| File | Bytes | MD5 | SHA-256 |
|---|---:|---|---|
| `Public_assay_data_filtered_88_inchi.csv` | 2,757,482 | `a52895a6a8480d25343d7e7b6fdbcc24` | `664ba2cbbb24b58d27f07edc3d392deddacf4b7ebf3a99529b0353f2044df950` |
| `Cell_Painting_Median_Features_Median_doses.csv` | 1,104,076,881 | `635daafefd295b1a48aeb19fc7674d55` | `64c6a7a85d53c29c3d690d76bdb39fa2e4eda99cbe4c0fb6ea9a2b53c72d4471` |

Destination: `data/zenodo_7589312/`.

Two further released files were **deliberately not used**: `Public_CP_filtered_9876.csv` and `Public_Mfp_filtered_9876.csv`. Both were feature-selected across the whole dataset before release, which would leak test-set information into the morphology arm.

## Derived feature matrix

`step04_cell_data/cell_features_9301.npz` - derived Cell Painting matrix, 9,301 x 1,781 float32.

- bytes: 57,852,763
- sha256: `ee4490328cc838e87ab9b1ec5b6365896a609658172acad9336fa6a66df87032`
- rebuild: .venv/bin/python scripts/step04_build_cell_matrix.py

The rebuild re-derives the Cell Painting row to InChIKey-block join from the raw table and asserts it matches `step01_summary.json`; it refuses to write if the counts disagree, so the rebuild is verified rather than assumed.

## What IS included

The prediction files under `predictions/` carry every model's held-out probability and class call for every test compound, with its distance. They are enough to re-run `scripts/verify_report.py` and reproduce every number in the report **without** the raw data and **without** refitting a single forest.

`step01_standardise_audit__fingerprints_morgan_r2_1024.npz` carries the 9,301 x 1,024 fingerprint matrix, so the splits and distances can be rebuilt too.

## What of the upstream data this release does contain

The bulk files are out, but the material below is derived from the Zenodo deposit and is redistributed here under its CC-BY-4.0 licence, with the attribution above:

- **the binary assay outcomes** (`label_active`), re-keyed to the 14-character InChIKey connectivity block, in every file under `predictions/`;
- **the parent structures** as SMILES, in `tables/step01_standardise_audit__standardised_structures.csv`, derived by largest-fragment standardisation of the released InChI;
- **one Cell Painting feature column** (`Cells_Number_Object_Number`, 9,301 values) in `predictions/step04_cell_data__cell_count_proxy_9301.npz`;
- fingerprints and distances computed from those structures.

No file here reproduces the 1,781-feature profile matrix or the released assay table as such.

`step04_cell_data__cell_count_proxy_9301.npz` carries the one cell-count column the report's cheap control and its cytotoxicity analysis use, extracted from the excluded matrix, so those numbers re-run here as well.

Two claims cannot be rechecked in this folder: the minority-class floor and the 3:1 downsampling cap, both of which read the raw released assay table. `verify_report.py` says so rather than skipping them silently. Refetch that file to check them.

