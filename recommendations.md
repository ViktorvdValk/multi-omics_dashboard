# Recommendations for the coding agent

Open tasks from a code review, for the agent that works in this repository. Follow `AGENTS.md` (run Python only
through `hermes\python.cmd`, synthetic test data only, small changes, explain in plain language).

## 1. Energy metabolism: only metabolite columns may become features

**Status:** done.

**Problem.** `datasets.tidy_table` turned a wide table (one column per feature) into a long one, and
every non-recognised numeric column (e.g. `Age`, `Weight`, `Dilution`, `Injection volume`, `Run order`)
became a feature.

**Resolution.** `datasets.tidy_table` now takes an optional `feature_filter` (default `None` keeps the
old behaviour, so the ceramide loader is unchanged). `energy_loader.energy_dataset` passes
`energy_loader.is_metabolite`, which matches the ONE metabolite list `energy_loader.METABOLITES`
(succinate, fumarate, malate, isocitrate, citrate) case-insensitively, ignoring spaces / `-` / `_` and a
unit in brackets. `discovery.py` uses the same list to recognise energy files on the drive. Numeric columns
that are not metabolites are dropped and the loading notes list them; long tables get the same treatment on
their feature values. To add a metabolite, add its name to `energy_loader.METABOLITES` (see README,
"Input files"). Tests: `tests/test_energy_features.py`.

## Decisions already taken (do not undo)

- Metadata comes only from the metadata files on the data drive: one metadata file per data file
  (`discovery.match_metadata`). No reference table, mapping table or other file is looked for or read, and data
  samples without a metadata row are reported, not filled in from elsewhere.
- Metadata is never written to disk by the code. The combined metadata stays in memory; an uploaded metadata file
  (manual loading) is deleted right after loading.
- A patient is study + number. Patient numbers are never compared across studies (27 in 2230 is not 27 in 1947);
  an id with two studies' numbers (`1393_22_1394_13`) is read by the own study's number
  (`datasets.study_numbers`, prefixes in `datasets.STUDY_ID_PREFIXES`). Such an id also links both study patients
  to one `person` (md column); permutation tests that pool studies move a person's samples together
  (`skin_engine.make_permuter`, `integration.make_unit_permuter`).
- BIOM input was removed: the microbiome is read from Biotaviz files (drive) or filtered Emu TSVs (manual).
- The study-specific rules (timepoint overrides, NGID id prefixes, the MF clean-up for 1806) stay until the
  metadata files carry this information themselves.
