# Report 0009: Ceramide subject from the metadata file (matched by sample id)

- **Date:** 2026-12-10
- **Ran by:** checker (hermes default session)
- **Patch applied:** no (code already on main at commit a52e567, verified at HEAD 9d2cbc6 == origin/main)

## Tests

- Command: `.venv/bin/python -m pytest tests`
- Result: **223 passed** in 273 s, 0 failed, 0 skipped
- Includes `tests/test_ceramide_by_sample.py` (8 tests): synthetic wide ceramide matrix with subject only in metadata, matched by sample id; 1806-style case where data-file subject row is short form but metadata subject is long form (study prefix + number) — metadata patient wins via sample-id matching

## Real data

- **Drive:** `/workspace/microbiome_analysis/metadata_dre` (read-only)
- **What was loaded:** all 10 recognised files across 3 studies (1806, 1947, 2230) and 4 modalities:
  - Skin microbiome: 517 samples (3 files)
  - Gut microbiome: 101 samples (2 files)
  - Energy metabolism: 232 samples (2 files)
  - **Ceramides: 401 samples, 103 patients (3 files)** — first successful load on real data

### Ceramide counts per study

| Study | Samples | Patients | Notes |
|-------|---------|----------|-------|
| 1806  | 223     | 37       | blister protocol |
| 1947  | 102     | 28       | tape strip protocol; 17 samples not in metadata, 3 without lesion status (left out with notes) |
| 2230  | 76      | 38       | tape strip protocol |

**Total: 401 samples, 103 patients** across all three studies.

### Metadata matching

Each ceramide data file matched to its metadata file by sample-id overlap:
- 1806 blister → `CHDR1806_VVANDERVALK_LIPIDOMICS_METADATA_blister_20261207_V1.xlsx` (250/250 sample columns found)
- 1947 tape → `CHDR1947_VVANDERVALK_LIPIDOMICS_METADATA_tape_20261207_V1.xlsx` (110/127 found; 17 not in metadata)
- 2230 tape → `CHDR2230_VVANDERVALK_LIPIDOMICS_METADATA_tape_20261207_V1.xlsx` (76/76 found)

No `backup` metadata files used (0006 rule verified).

### Patient spot-check (the key Done-when)

**Result: all loaded ceramide patient numbers match the numbers derived from the metadata observation-unit ids.**

| Study | Loaded patients | Observation-unit numbers in metadata | Intersection | Match |
|-------|----------------|-------------------------------------|--------------|-------|
| 1806  | 37             | 37                                  | 37           | ✓ 100% |
| 1947  | 28             | 28                                  | 28           | ✓ 100% |
| 2230  | 38             | 38                                  | 38           | ✓ 100% |

For 1806 specifically: the data-file `subject` row contains 37 distinct short-form values, but the loaded ceramide patients (37) all match the long-form observation-unit numbers from metadata (study prefix + number). The data-file subject row is not used — confirmed by the loader note "row(s) not read as ceramides: ['subject']" appearing for all three files.

### Loading notes (ceramides)

- **17 samples** (1947 tape) are not in the metadata file and are left out (count only; no ids in this report)
- **3 samples** (1947 tape) have no lesion status in the metadata file and are left out
- **41500 missing values** across the ceramide matrix (0 zero, 0 negative)
- **4103 repeated measurements** (same patient/site/timepoint; first sample used, nothing averaged)
- **5 patients** have more than one lesion
- All three files emit the note: "row(s) not read as ceramides: ['subject'] (subject, visit and site come from the metadata file, by sample id)" — confirming the data-file subject row is dropped by design

### Compared with before

Before task 0009 (commit 47c7270 and earlier): ceramides did not load on real data — the loader stopped with "no subject column found" because the wide ceramide × sample matrix has no subject column (one row per ceramide, one column per sample; subject is in the metadata file, not the data file). The ceramides page, the ceramide Batch / Public-data tabs (0007), and Overlap & added value (0008) were all empty or blocked.

After task 0009 (commit a52e567, now on main): the ceramide loader builds the tidy table the way the microbiome loader does — reads the wide matrix, matches each sample column to the metadata by sample id, and takes subject / timepoint / lesion status from the metadata row. Ceramides now load for all three studies; the ceramides page shows 401 samples / 103 patients; Overlap & added value offers ceramides as the default block A (with skin microbiome as block B); the ceramide Batch / Public-data tabs have data.

## Problems

None blocking. The 17 samples (1947) not in the metadata and the 3 samples without lesion status are left out with notes (counts reported above; the loader already shows example ids in the dashboard notes, but this report contains no ids per the data-safety rules).

The 41500 missing values are expected for a wide ceramide matrix (sparse lipidomics data); the loader reports them as a note.

## Checker

The change does what the task file asks: the ceramide loader now reads the wide matrix, matches samples to metadata by sample id, and takes the subject from the metadata file (not the data-file subject row). The synthetic test covers both the general case and the 1806-style short-vs-long id case. All Done-when criteria are met:

- ✓ Tests pass (223, including the new synthetic test)
- ✓ Ceramides load for 1806, 1947, 2230 on real data (401 samples, 103 patients)
- ✓ Patient spot-checks agree: loaded patients match observation-unit numbers from metadata (100% for all three studies)
- ✓ Overlap & added value offers ceramides as a block (default A, with skin as B) and runs
- ✓ Ceramide Batch / Public-data tabs have data
- ✓ Notes as written (counts, study names, no ids in this report)

AppTest (headless page smoke): **ALL OK** — ceramides page, overlap page, batch & public data page, skin page, integrated page, subset explorer all render with zero exceptions. Overlap page defaults confirmed: block A = ceramides, block B = skin.

Nothing to fix; the implementation is correct and complete.

## Safe to share (tick all before this report leaves myDRE)

- [x] No patient, subject or sample ids (also not in pasted notes or error messages)
- [x] No measured values, dates of visits or birth dates
- [x] Only counts per study / modality / timepoint / site, labels, column names and descriptions