# Project instructions for the coding agent

This repository holds data loaders and a Streamlit dashboard for multiple combined
clinical studies (2230, 1947, 1806, more to come): skin microbiome, gut microbiome, energy
metabolism, ceramides and more modalities. It runs inside a myDRE workspace with patient data.

## Project documents

- `docs/study_design.md`: facts about the studies (study level). Read it before changing loaders or matching.
- `docs/decisions.md`: choices made on purpose. Do not undo one; if a task seems to need that, ask the maintainer.
- `tasks/`: one file per change. Work on the task you are given and write its report from
  `tasks/TEMPLATE.report.md`. A report may leave myDRE: no patient, subject or sample ids and no measured values
  in it (see `tasks/README.md`).

## Python environment

- Run Python only through `hermes\python.cmd` (for example
  `hermes\python.cmd load_studies.py`, tests: `hermes\python.cmd -m pytest`).
  It starts the current user's own project environment.
- Do not install packages with pip yourself, and do not edit `uv.lock`. If a
  package is missing, stop and say which one; the maintainer adds it to
  `pyproject.toml`.

## Shared repository

- This repository is on a shared drive and used by several people at once.
  Make small, focused changes. Do not rename, move or reformat files you were
  not asked to change, and do not create git branches or worktrees.
- Write output to `output\<Windows user name>\` (the `USERNAME` environment
  variable), so users do not overwrite each other's results.

## Data safety

- Raw data is read-only. Never modify, move, rename or delete files in the data
  folders.
- Users can ask you to fill (meta)data files based on a template, ask them to specify or provide a template file and the data files,
  create a new filled file and store it in a folder called output next to the multiomics_dashboard folder (out of the repo).
- If a user specifies a (meta)data file in the repo, ask to move the folder out of the repo first, before you do anything.
- Never copy patient data into the repository, into code, tests or comments.
  Tests use small synthetic example data in `tests\data\`.
- `literature/` holds published findings only (paraphrased, with references), never study data or results. Do not
  add PDFs or copied text. Literature search needs internet: report missing papers or wrong findings in words; Claude
  updates the tables.
- To make the demo data more like the real data, change only the values in `demo_spec.toml`, following the rules
  in its header (task 0002), and run `hermes\python.cmd -m pytest tests\test_demo_spec.py`. Never change
  `make_demo_data.py` or the tests for this.
- There is no internet access for the agent. Do not try to download anything.

## Data rules for loaders

- Every datafile is specific for a study with a CHDR study number (e.g. 2230, 1947, 1806 etc.) 
  and a modality (skin microbiome, ceramides, gut microbiome etc.).
- It contains 1 matching metadata file (to be matched on study nr, modality and version nr.).
- Studies with the same study number contain normally the same timepoints, some studies can have an extra timepoint.
- These timepoints should be matched, so that metadata can be carried over between the timepoint/patient/lesion combi.
- Some modalities contain local measurements (lesion 1, lesion 2, non-lesional site etc.) other contain global or systemic     measurements (blood measurements, gut microbiome etc.) 
- All sample metadata (group, stage, local_severity, global_severity, ...) comes
  only from the metadata files, never from ceramide, energy, microbiome or other plain data files.
- Match data to metadata by sample ID; otherwise by patient, site, timepoint
  (and lesion number).
- Lesional, non-lesional and nostril skin are separate levels. Never average them.
- Read the timepoint from each file's own column: `timepoint` (metadata),
  `Sampling_time` (energy metabolism), `timepoint_code` (ceramides).
- `Subj_ID` values in the energy files look like `<number>_<letters>` (e.g. `903_XY`); match on the number.
- Zero concentrations mean "absent": leave them out, do not impute by default.
- Global severity belongs to one timepoint; never carry it to another timepoint.

## Working style

- Make small changes and run the tests after each one.
- Explain what you changed and why, in plain language: the users are researchers,
  not programmers.
