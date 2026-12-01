# Report NNNN: <short title>

- **Date:**
- **Ran by:** <implementer / checker>
- **Patch applied:** <yes / no; messages from git apply, e.g. "Falling back to direct application" (harmless) or
  errors>

## Tests

- Command: `hermes\python.cmd -m pytest tests`
- Result: <N passed, N failed; for a failure: the test name and the error type, without data values>

## Real data

- What was loaded: <studies, modalities, files by type, not by name if a name holds an id>
- Counts: <samples per study / modality / timepoint / site>
- Loading notes: <how many, by kind, in words; no example ids>
- Compared with before: <what changed in the counts or results, and whether that is expected>

## Problems

<Described in words, e.g. "a 1947 metadata file has a timepoint label that is not in the map", "12 skin samples of
2230 have no metadata row". No ids, no values.>

## Checker

<Does the change do what the task file asks, and nothing else? Anything to fix?>

## Safe to share (tick all before this report leaves myDRE)

- [ ] No patient, subject or sample ids (also not in pasted notes or error messages)
- [ ] No measured values, dates of visits or birth dates
- [ ] Only counts per study / modality / timepoint / site, labels, column names and descriptions
