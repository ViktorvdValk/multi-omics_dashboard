# Report 0001: Energy metabolism: only metabolite columns may become features

- **Date:** 2026-12-01
- **Ran by:** hermes (implementer)
- **Patch applied:** yes — already in the repository (part of the commit "TEST:Added_tests"); no `git apply` was needed.

## Tests

- Command: `hermes\python.cmd -m pytest tests`
- Result: 87 passed, 1 failed out of 88. The energy tests for this change
  (`tests/test_energy_features.py`, 5 tests) all pass. The single failure is
  unrelated to this change: `tests/test_demo_drive.py::test_scores_are_matched_without_conflicts`
  (AssertionError — an "averaged" note appears in the demo loading notes); it is a timepoint
  mapping issue documented in report 0002, not something this change can or should fix.

## Real data

- What was loaded: study 1806, energy metabolism only — one blister-fluid file and one plasma file,
  each with its own metadata file (drive mode, the path the dashboard uses).
- Counts: 232 energy samples — plasma 87, non-lesional blister 75, lesional blister 60,
  healthy (no site label) 10.
- Loading notes: sites came from the metadata sample-source, matched by sample id;
  no "columns not used as metabolites" note was produced, because the only numeric columns in
  these files besides the metabolites are the sample-id and timepoint columns, which the alias
  list already recognises. The filter therefore changed nothing for the current files and adds
  a guard for future ones (age, dilution, run order, ...).
- Compared with before: identical feature set for the current files (the four metabolites), no
  change in sample counts; the difference is that a non-metabolite numeric column can no longer
  silently become a feature.

## Problems

- None found with this change.

## Checker

- The change does what the task file asks and nothing else: one metabolite list (in the energy
  loader), passed as an optional filter into the wide- and long-table paths of the table
  standardiser (default off, so the ceramide path is unchanged), the drive scanner uses the same
  list, the README "Input files" section documents it, and regression tests cover the wide table,
  the long table, name variants, and the ceramide unchanged path.

## Safe to share (tick all before this report leaves myDRE)

- [x] No patient, subject or sample ids (also not in pasted notes or error messages)
- [x] No measured values, dates of visits or birth dates
- [x] Only counts per study / modality / timepoint / site, labels, column names and descriptions
