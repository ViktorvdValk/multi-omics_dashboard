# Tasks

One file per change: `tasks/NNNN-short-title.md` (copy `TEMPLATE.md`), numbered in order. After running it, the
hermes agent writes `tasks/NNNN-short-title.report.md` (copy `TEMPLATE.report.md`).

## The loop

1. **The researcher decides** what is needed.
2. **Claude drafts** the task file, a patch and tests on synthetic data (outside myDRE, never with real data).
3. **The researcher applies** the patch in myDRE: `git apply --3way <patch>`.
4. **The implementer agent** (hermes) runs the tests, then the real data, and fills in the report.
5. **The checker** (a new hermes session, or Claude) compares the change with the task file and the report.
6. **The report goes back** to Claude, without ids or values, and the next step is decided.

## Status

Set in the task file's first lines: `open` -> `in progress` -> `done` (or `dropped`, with the reason). Owner: who
does the work (Claude, hermes, maintainer).

## Rules

- A task file says what to do and how to check it; it does not hold patient data.
- A report may go outside myDRE, so it holds no patient, subject or sample ids, no measured values and no
  dates of visits: only counts per study / modality / timepoint, labels, column names and problems described in
  words. Loading notes and error messages contain example ids: summarise them instead of copying them.
- Decisions a task makes go into `docs/decisions.md`; new facts about the studies into `docs/study_design.md`.
