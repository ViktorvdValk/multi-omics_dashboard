# 0001: Energy metabolism: only metabolite columns may become features

- **Status:** done
- **Owner:** hermes
- **Patch:** in the repository (commit "TEST:Added_tests")

## Why

`datasets.tidy_table` turned a wide table (one column per feature) into a long one, and every numeric column it did
not recognise (e.g. `Age`, `Weight`, `Dilution`, `Injection volume`, `Run order`) became a feature: it was
analysed as a metabolite, without a warning.

## What was done

- `datasets.tidy_table` takes an optional `feature_filter`. The default `None` keeps the old behaviour, so the
  ceramide loader is unchanged.
- `energy_loader.energy_dataset` passes `energy_loader.is_metabolite`, which matches the ONE metabolite list
  `energy_loader.METABOLITES` (succinate, fumarate, malate, isocitrate, citrate) case-insensitively, ignoring
  spaces, `-`, `_` and a unit in brackets. `discovery.py` uses the same list to recognise energy files on the drive.
- Numeric columns that are not metabolites are left out and listed in the loading notes; long tables get the same
  treatment on their feature values.
- To add a metabolite: add its name to `energy_loader.METABOLITES` (see README, "Input files").

## Done when

- [x] Tests: `tests/test_energy_features.py`.
- [x] All tests pass: `hermes\python.cmd -m pytest tests`.
