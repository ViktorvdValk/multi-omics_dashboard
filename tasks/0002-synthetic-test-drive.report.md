# Report 0002: Demo data in line with the real data

- **Date:** 2026-12-01
- **Ran by:** hermes (implementer)
- **Patch applied:** yes — part 1 (spec format, generator, guard tests) was already in the
  repository; part 2 (this work) changed **values only** in `demo_spec.toml`, directly, per the
  task file. No change to the generator or the tests.

## Tests

- Command: `hermes\python.cmd -m pytest tests`
- Result: 87 passed, 1 failed out of 88.
  - `tests/test_demo_spec.py` (the public-repo rules, including a scan of the whole file text and
    comments): **all pass** on the changed spec.
  - `tests/test_demo_drive.py`: 8 of 9 pass. Failure:
    `test_scores_are_matched_without_conflicts` (AssertionError — the word "averaged" appears in
    the demo's loading notes). This is a code/data-semantics issue, not a spec-value issue, and is
    described in Problems below (it cannot be fixed by changing spec values, and per the task file
    the generator and tests were not touched).

## Real data

- What was loaded (the spec was filled from this): all three studies (1806, 1947, 2230); skin
  microbiome in all three, gut microbiome in two (1806, 1947), energy metabolism in 1806 (blister
  and plasma), ceramides in all three. The metadata of every data file, one per file.
- Counts: de-identified per the spec's rules (rounding in the file); see the diff of
  `demo_spec.toml`, which holds all values.
- Loading notes: a number of metadata rows have no matching data file (reported, not filled in);
  a skin metadata row without a lesion status is left out (a quirk the demo copies); energy rows
  are matched to the metadata by sample id.

## Fields changed (field names only — the values are in the diff of `demo_spec.toml`)

- `persons.in_2230_and_1947`
- per study: `patients`, `stages`, `skin_sites`, `second_lesion`, `global_score.low/high`,
  `local_score.low/high`, `visits` (for every data file)
- `skin_microbiome`: `reads`, `genera`, `share.non-lesional`, `share.nostril`
- `gut_microbiome`: `reads`, `genera`, `share`
- `energy`: `level` (per metabolite)
- `ceramides`: `classes`, `carbons`, `eo_carbons`, `zero`
- `quirks`: all four on; `tied_lesion_scores` added (the other three were already on)

## Problems

1. **1806 energy: two visits near the follow-up are mapped to one.** The energy file has two
   separate visits (the two labels 111 and 112), and a majority of patients have a sample at both.
   `docs/study_design.md` now describes them as two visits (follow-up and follow-up2), but
   `datasets.TIMEPOINT_OVERRIDES` still maps **both** labels to the same canonical visit, so the
   loader gives one patient two samples at the same visit and averages them — exactly the "averaged"
   note that the failing test asserts on. The fix is on the code side (Claude): give the second
   label its own canonical visit (e.g. `follow-up2`). The spec lists both labels, because the
   real file has both.
2. **Same pattern in 1947 ceramides:** the ceramide file has two labels that the same override
   table maps to the same canonical visit; listing both (as the real file has) also produces a
   patient with two samples at that visit. Needs the same "second visit" treatment, or a
   confirmation that they really are one visit (in which case the spec should list one).
3. **Microbiome files exist in two companion variants** (same sample set): one whose taxon rows
   already hold relative proportions, and one whose taxon rows hold raw read counts. The drive
   scan lists the relative-proportions variant first; read through the loader it comes out almost
   entirely as an "unclassified" bucket at genus level (the taxon rows are divided by the sample
   total and collapse), while the raw-count variant reads cleanly with a plausible genus profile.
   Needs a decision: which variant is the canonical input for the dashboard and for the demo, and
   whether the loader should handle both explicitly instead of silently producing an
   all-unclassified result for one of them.
4. **1947 stage labels:** the older metadata file writes the group label into the stage column
   (the group name appears as a "stage" value there); the spec's stage list uses the proper stage
   labels from the newer file. Kept out of the spec as a data quirk.
5. **Ceramide profile differs from the original made-up values:** the real data uses a wider set
   of classes and carbon numbers (the spec's lists were widened to match), and the zero share is
   much higher than the made-up value (updated to the real share, in the diff).
6. **1806 screening visit:** the real ceramide file contains a pre-baseline (screening) visit
   label; the spec includes it for the ceramide file. It is absent from the 1806 microbiome file,
   so it is not in that spec entry.

## Checker

- (for the checker) Compare the change with the task file 0002: part 2 asks for values only in
  `demo_spec.toml`, all four quirks on, the two demo test files to pass. Everything holds except
  one test, which fails for the code-side reason in Problems 1–2; the spec is the true
  representation of the drive and the generator/tests were not touched, per the task file's rules.

## Safe to share (tick all before this report leaves myDRE)

- [x] No patient, subject or sample ids (also not in pasted notes or error messages)
- [x] No measured values, dates of visits or birth dates
- [x] Only counts per study / modality / timepoint / site, labels, column names and descriptions
