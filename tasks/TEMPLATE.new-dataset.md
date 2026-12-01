# NNNN: New dataset: <name> (<study>, <modality>)

- **Status:** open
- **Owner:** hermes (part 1: card), Claude (part 2: plan; part 3: code), maintainer (approves the plan)
- **Card:** `intake/<name>/card.toml`
- **Patch:** <patch file(s)>

## Part 1: hermes (inside myDRE)

0. The data and metadata files are on the drive, in the study folder (`CHDR<study>_...\metadata\`,
   `...\processed\<modality>\`), as for the existing studies. Nothing is copied.
1. Draft: `hermes\python.cmd intake.py --drive Z:\ --write` (a new study: a `studies.toml` block; files no modality
   recognises: `intake\<study>-<folder>\card.toml`). Other files: `cards.py draft ...` (see `intake/README.md`).
2. Complete it: name, modality, kind, sample type, description, column roles, quirks; `status = "complete"`.
3. A new study: add the block `intake.py` printed to `studies.toml` (name; diseases, id prefixes and timepoints
   checked); run `hermes\python.cmd study_config.py`.
4. Check: `hermes\python.cmd cards.py check intake\<name>\card.toml` reports no problems.
5. Optional, only when the maintainer asks: a FAIR (ISA-Tab) copy of this dataset (`intake/FAIR.md`): fill in
   `intake\<name>\isa.toml`, check it (`hermes\python.cmd fair_isa.py --check intake\<name>\isa.toml`), then run
   `fair_isa.py --mapping ... --study ... --data ... --metadata ...`; the copy goes to `output\<user>\isa\<name>\`.

Report: what `intake.py` printed, the card's path, the check result, and anything the card cannot express, in words (with a FAIR copy: the
counts it printed).

## Part 2: Claude: analysis plan (the maintainer approves it before any code)

`docs/analysis_plans/<name>.md`:
- questions and comparisons (lesional vs non-lesional, vs healthy, over time, with severity), per study;
- transform and statistics (by kind: shares -> CLR, concentrations -> ln, counts -> normalised, measurements as
  measured, scores -> ranks), minimum group sizes, multiplicity;
- integration: which modalities it pairs with, on which unit (patient, visit, site) and timepoints;
- pitfalls from the card's quirks.

## Part 3: Claude: code and documents (after approval)

- Literature: rows in `literature/findings.csv`, a section in `literature/overview.md`, references.
- A new modality: one file in `modalities/` (recogniser, parts, loader, its dataset and page; see
  `modalities/README.md`), tested on pseudo data generated from the card. A new file of an existing modality: its
  loader and recogniser in that modality's file.
- Demo data: a section in `demo_spec.toml` and the generator.
- Pages: concentration data gets the shared page from the registry; a modality-specific page or tab in `views/`.
  The navigation, the Data setup overview and the literature check follow the registry.
- `docs/study_design.md`, `docs/decisions.md`, README.

## Done when

- [ ] The card passes `cards.py check`; a new study passes `study_config.py`.
- [ ] The maintainer has approved the analysis plan.
- [ ] All tests pass: `hermes\python.cmd -m pytest tests`.
- [ ] On the real data (hermes): the dataset loads; counts per study / group / timepoint as in the card.

## Do not

- Put ids, dates, file names or measured values in the card, the report or `studies.toml`.
- Change, move or copy the raw data. A FAIR copy is made only on request, under `output\`.
