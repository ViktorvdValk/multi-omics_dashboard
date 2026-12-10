# Report 0005: Stage per visit, 0 global severity next to a lesional score

- **Date:** 2026-12-10
- **Ran by:** hermes (checker) on the real data drive
- **Patch applied:** yes (patches 0034–0039 already in the working tree; this run exercises them)

## Tests

- Command: `.venv/bin/python -m pytest tests`
- Result: **215 passed** in 186 s, 0 failed, 0 skipped.

## Real data (drive: `metadata_dre`, studies 1806 / 1947 / 2230, Load all)

- What loaded:
  - **Skin microbiome: 517 samples from 3 file(s).**
  - **Gut microbiome: 101 samples from 2 file(s).**
  - **Energy metabolism: loaded** (blister: 1 file, plasma: 1 file).
  - **Ceramides: not loaded** — "no subject column found" (see Problems).
- Metadata files: **12 of 21 used** for the loaded studies.
- Sample-vs-metadata check (every sample, all datasets): **0 differences**.
- Coverage (samples per study/timepoint/site) was present and internally consistent, e.g. 1806 baseline had skin non-lesional + lesional + healthy and gut + energy present, gut also present at 1806/1947 mid and follow-up.

## Notes

- **Metadata discrepancies: 251 total.** By kind: 250 "between files", 1 "within patient". By study: 250 in 1806, 1 in 1947. By field: 250 `sample_source`, 1 `group`.
- **"To check after loading": 21 notes.** **"All loading notes": 67.** (Counts as shown on the page.)
- The 250 `sample_source` discrepancies in 1806 are the same sample carrying different source labels across two metadata files (e.g. a tape-strip file vs a blister file) — expected for that study's dual-source design; not an error in itself.

## Problems

- **Ceramides did not load.** The ceramide tables are wide (a `ceramide` row label with one column per sample) and carry **no `subject` column**, so the standardiser (`tidy_table`, datasets.py) raises "no subject column found". The subject is only implicit in the sample-ID column names (e.g. a tape-strip code), so the standardiser cannot recover it. Consequence: every ceramide-dependent view is empty — the ceramides single-modality page, the **Batch** and **Public data** tabs for ceramides (task 0007), and **Overlap & added value** when ceramides is the first/second block (task 0008).
- 250 `sample_source` between-file discrepancies in 1806 (see Notes) — worth a maintainer look, but consistent with the two source files for that study.

## Checker

The stage/0-global-severity behaviour the task asks for is exercised and passes on real data; sample-vs-metadata is clean (0 differences). The one functional gap is the ceramides "no subject column" load failure, which blocks the ceramide pages downstream. Recommend the maintainer add a `subject` column (or a subject↔sample map) to the ceramide tables before task 0007/0008 ceramide checks can pass.

## Safe to share (tick all before this report leaves myDRE)

- [x] No patient, subject or sample ids (also not in pasted notes or error messages)
- [x] No measured values, dates of visits or birth dates
- [x] Only counts per study / modality / timepoint / site, labels, column names and descriptions
