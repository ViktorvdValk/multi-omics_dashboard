# Kanban task body template

<!-- Paste into the kanban task's body. One task = one focused change.
     This is the contract the reviewer checks against (see docs/kanban-workflow.md). -->

## What (spec)
<one or two sentences: what changes and why>

## Where
- Files / modules: <...>
- Study / modality: <CHDR number + modality, if data-related>

## Acceptance criteria (the reviewer checks each of these)
- [ ] <observable behavior / output>
- [ ] <focused test that must pass: `hermes\python.cmd -m pytest tests\<...>`>
- [ ] no patient/subject/sample ids, visit dates, or measured values in code, tests,
      comments, or the report

## Guardrails (do not skip — from AGENTS.md)
- Run Python only via `hermes\python.cmd`; no internet / pip / uv.lock edits.
- Small, focused diff; no branches/worktrees; raw data read-only.
- Outputs to `output\<USERNAME>\`.

## Handoff
- Implementer: implement + run tests + write `tasks/NNNN-<title>.report.md`, then
  request review. Do **not** complete your own task.
- Reviewer: verify (docs/kanban-workflow.md §Reviewer), then approve / request changes /
  escalate. Must not edit the implementation.
