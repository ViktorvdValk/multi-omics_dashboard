# Kanban task body template

<!-- Paste into the kanban task's body. One task = one focused change.
     This is the contract the reviewer checks against (see docs/kanban-workflow.md).
     No patient, subject or sample ids, visit dates or measured values in a card body. -->

## What (spec)
<one or two sentences: what changes and why>

## Where
- Files / modules: <...>
- Study / modality: <CHDR number + modality, if data-related>
- Card type: implementer (hermes writes the code) / checker (Claude's code is on `main`: do not rewrite it)

## Acceptance criteria (the reviewer checks each of these)
- [ ] <observable behavior / output>
- [ ] <focused test that must pass: `.venv/bin/python -m pytest tests/<...>` (production: `hermes\python.cmd -m pytest tests\<...>`)>
- [ ] no patient/subject/sample ids, visit dates, or measured values in code, tests,
      comments, the task file or the report

## Guardrails (do not skip — from AGENTS.md)
- Start with `git pull --rebase origin main`.
- Paths and Python: the table "Where you run, and where the data is" in `AGENTS.md` (container: `.venv/bin/python`,
  data drive `/workspace/microbiome_analysis/metadata_dre`; never write a data path into code).
- No internet / pip / uv.lock edits.
- Small, focused diff; no branches/worktrees; raw data read-only.
- Outputs to `output/<USERNAME>/`.

## Handoff
- Implementer / checker: do the work + run tests + write `tasks/NNNN-<title>.report.md`, then
  `kanban_complete` (the reviewer card is its child and starts then). Do not commit or push.
- Reviewer: verify (docs/kanban-workflow.md §Reviewer), then approve (`kanban_complete`) / request changes
  (`kanban_comment`) / escalate (`kanban_block`). Must not edit the implementation.
