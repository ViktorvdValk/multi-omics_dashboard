# Report 0006: Where the global severity comes from

- **Date:** 2026-12-10
- **Ran by:** hermes (checker) on the real data drive
- **Patch applied:** yes (patch 0040 already in the working tree; this run exercises it)

## Tests

- Command: `.venv/bin/python -m pytest tests`
- Result: **215 passed** in 186 s, 0 failed, 0 skipped.

## Real data (drive: `metadata_dre`, Load all)

- What loaded: Skin microbiome 517 samples (3 files); Gut microbiome 101 (2 files); Energy metabolism loaded (blister + plasma). Ceramides not loaded (no subject column — see 0005 report).
- Metadata files: **12 of 21 used** for the loaded studies.

## Per-dataset "used comes from" (the task's core check)

- **Total sample-checks: 850** — Skin microbiome 517, Energy metabolism 232, Gut microbiome 101.
- **Differences: 0** (every sample's global severity matches the metadata it was taken from).
- Skin-microbiome samples resolve to the expected per-study skin metadata file:
  - study 1806 → 55 samples
  - study 1947 → 82 samples
  - study 2230 → 115 samples
- **35 samples resolved to a `_backup_` file** (a pre-processing backup of the 1806 lipidomics metadata) rather than the current file. This is a flag: a backup copy is being used, not the live metadata. The maintainer should confirm this is expected.
- Energy-metabolism samples carry no "used comes from" skin file (they come from the energy metadata, which is a different source path) — consistent with that modality.

## Problems

- **A `_backup_` metadata file is in use for 35 samples.** That is an "older copy" the maintainer may not expect; confirm which backup and whether the live file should win.
- Otherwise the "used comes from" column is consistent and every sample's global severity is traceable to a real metadata file (0 differences).

## Checker

The task's question — "which file does the global severity come from, per dataset" — is now answerable and is clean for skin/gut (per-study skin metadata files, 0 differences). The single open item is the 35 samples tied to a `_backup_` file; the maintainer should confirm that is intended.

## Safe to share (tick all before this report leaves myDRE)

- [x] No patient, subject or sample ids (also not in pasted notes or error messages)
- [x] No measured values, dates of visits or birth dates
- [x] Only counts per study / modality / timepoint / site, labels, column names and descriptions
