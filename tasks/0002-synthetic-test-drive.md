# 0002: Demo data in line with the real data

- **Status:** done (part 1: patch 0021; part 2: hermes, report 0002; its problems: task 0003)
- **Owner:** Claude (part 1: spec format, generator, tests), hermes (part 2: fill `demo_spec.toml` from the real drive)
- **Patch:** 0021 (part 1)

## Why

Claude writes and tests code without the real data, so the tests are only as good as the synthetic data. Most bugs
found so far were "the real data does X": two studies' numbers in one id, the same patient number in two studies,
an empty header cell in a Biotaviz file, a skin row without a lesion status. The demo data should look like the real
drive (studies, groups, sites, timepoint labels, sizes, levels, quirks), so these cases are tested and stay fixed,
and the demo in the dashboard behaves like the real thing.

## How it works

- `demo_spec.toml` (repository root) says what the demo drive looks like: patients per group, stages, skin sites,
  the timepoint labels of every data file and the share of patients sampled at each, score names and ranges, read
  depths, typical levels, and the quirks of the real files. **Values only.**
- `make_demo_data.make_demo_drive` writes the drive from it:
  `hermes\python.cmd make_demo_data.py <folder> --drive`. Every id is made up at run time. The differences between
  groups, lesional and non-lesional skin and timepoints are **invented in the generator**, never taken from the data.
- `make_demo_data.check_spec_file` guards the rules in the header of `demo_spec.toml` (counts rounded to 5, shares
  with 2 decimals, levels with 2 significant digits, labels that are names, no id / date / file name / path anywhere,
  comments included). The generator refuses a spec that breaks one. A problem names the place, never the value.
- Tests: `tests/test_demo_spec.py` (the rules) and `tests/test_demo_drive.py` (generate, scan, match, load in drive
  mode; counts per study and group, nostril sites, persons in two studies, every file's timepoint labels, scores
  matched without conflicts, the quirks).

## Part 1: Claude (patch 0021)

- [x] `demo_spec.toml` with values from `docs/study_design.md` and made-up sizes.
- [x] Generator `make_demo_drive` (NGID workbooks, Biotaviz files, ceramide long table, energy blister / plasma
      files, one metadata file per data file) and `check_spec` / `check_spec_file`.
- [x] Guard test and end-to-end test; both pass on pandas 2.2 and 3.
- [x] Bugs the demo drive found, fixed in the same patch:
      - drive mode mixed the timepoint labels of all metadata files of a study, so the ceramide / energy codes
        shifted the microbiome labels (e.g. 1806 skin `d1` became `mid`); now every file is proposed on its own;
      - a Biotaviz file with an empty header cell failed when read from Excel with pandas 3;
      - a loading note printed the whole combined metadata table;
      - the same lesion in two metadata files (microbiome and ceramides) counted as "no local severity";
      - a second-lesion note counted samples that have their own local severity.
- [x] Patch 0022: equal local severity, L1 is the most severe lesion (quirk `tied_lesion_scores`).

## Part 2: hermes (inside myDRE)

1. Run the tests first: `hermes\python.cmd -m pytest tests`. All must pass before you change anything.
2. Change **only values** in `demo_spec.toml`, from the real drive. Do not add, remove or rename fields or tables
   (a missing field is a request to Claude, see Report back). Per study:
   - `patients`: patients per group, rounded to 5 (a group with fewer than 5: 5). `persons.in_2230_and_1947`: the
     same, for people in both studies.
   - `stages`, `skin_sites`: the labels in use. `second_lesion`: share of patients with a second lesion, 1 decimal.
   - `visits`: per data file, the file's own timepoint labels, earliest first; per label the share of patients
     with a sample then, 1 decimal. `healthy_visit`: the label of a healthy control's single sample, if not the first.
   - `global_score`, `local_score`: the score's name; `low` and `high` = the 10th and 90th percentile over all
     patients and visits, rounded to 2 significant digits. Never a minimum or maximum (that is one patient).
3. Per modality, over **all samples together** (never per group, lesional / non-lesional or timepoint):
   - microbiome: `reads` (10th and 90th percentile of the read depth), `genera` (the 10 skin / 14 gut genera with
     the highest median share), `share` (their median share in %, skin: non-lesional skin and nostril only).
   - energy: the median `level` per metabolite; `spread` and `missing` rounded as the file says.
   - ceramides: the classes and carbon numbers in use; `zero` and `missing`.
4. Run `hermes\python.cmd -m pytest tests/test_demo_spec.py tests/test_demo_drive.py`. If `test_demo_spec` fails,
   fix the value it names (it names the place, not the value). If `test_demo_drive` fails, do not change the
   generator or the tests: report the test and its message.
5. Optionally: write the drive to `output\<user>\demo_drive` and load it on Data setup with that folder as the drive.

## Done when

- [ ] All tests pass on the changed `demo_spec.toml`: `hermes\python.cmd -m pytest tests`.
- [ ] The maintainer has read the diff of `demo_spec.toml` before it is committed: every changed line leaves myDRE.
- [ ] Every quirk of the real drive is in `[quirks]` (Claude adds the code, hermes only switches it on).

## Do not

- Copy anything from the real data except the rounded values above: no ids, no dates, no file names, no
  per-patient values, no differences between groups, sites or timepoints, also not in comments.
- Change `make_demo_data.py` or the tests (Claude's part). Do not touch `uv.lock`.

## Report back (hermes)

- Which fields you changed (field names only; the values are in the diff of `demo_spec.toml`).
- The test results.
- Quirks of the real drive that the generator does not have yet, and fields the spec lacks, described in words
  (e.g. "1947 gut metadata has a second sheet with an older layout"), without ids or values.
