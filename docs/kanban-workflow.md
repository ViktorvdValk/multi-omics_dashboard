# Kanban workflow for multiomics_dashboard

Two cards per change, in this repo, on this PC. Built on the `tasks/NNNN` loop in
`tasks/README.md`. The task is **specified in `tasks/NNNN-<title>.md`**; card 1 executes
it, card 2 (after) reviews the code and runs the tests. **You are the final gate** — you
commit and push.

## The two cards
- **Card 1 — implementer:** executes the task in `tasks/NNNN-<title>.md`, runs the tests,
  leaves the changes **uncommitted** + a report. Ends with `kanban_complete`.
- **Card 2 — reviewer:** a **child of card 1**, so it runs only after card 1 is done. Reviews
  the code / `git diff`, runs the tests, then verdicts: approve / request changes / escalate.
  It does **not** edit code and does **not** push.

"Request changes" loops back to card 1 (implementer fixes, re-completes, reviewer re-runs)
until the reviewer approves.

## Non-negotiables (from `AGENTS.md`)
- This repo holds **patient data** — safety > speed.
- **Python: use the repo venv** `.venv/bin/python` (tests: `.venv/bin/python -m pytest`).
  That is the docker-equivalent of `hermes\python.cmd`. No `pip install`, no `uv.lock` edits.
- **Workers see the docker filesystem**, not the host's. The repo is at
  `/workspace/microbiome_analysis/multiomics_dashboard_v2/multiomics_dashboard`; there is no
  `D:` drive in that view. (Host equivalent: `D:\HermesWorkspace\microbiome_analysis\...`.)
- Small focused diff; no git branches/worktrees; raw data read-only.
- Never put patient/subject/sample ids, visit dates, or measured values in code, tests,
  comments, or reports. Tests use the synthetic data in `tests\data\`.

## Setup (run once)
1. Two profiles, both with the `kanban` toolset: `implementer`, and `reviewer` (+ the
   `sdlc-review` skill installed on it).
2. Workspace for both cards (set once):
   `hermes config set kanban.default_workdir "/workspace/microbiome_analysis/multiomics_dashboard_v2/multiomics_dashboard"`
3. Gateway running: `hermes gateway start` (one-shot: `hermes kanban dispatch`).

## Create a change (two cards, PowerShell — one per line, no `\`)
```
hermes kanban create "Implement: <task>" --assignee implementer --body "Execute tasks/NNNN-<title>.md. Run .venv/bin/python -m pytest. Leave changes uncommitted + write tasks/NNNN-<title>.report.md. Do NOT commit/push."
hermes kanban create "Review: <task>" --assignee reviewer --parent <card1_id> --body "Review card 1's changes: git diff + .venv/bin/python -m pytest + acceptance criteria. Approve / request changes / escalate. Do not edit code, do not push."
hermes gateway start
```
(`--parent <card1_id>` makes the reviewer a child of the implementer, so it runs only after.)

## Implementer (card 1) brief
- Read `tasks/NNNN-<title>.md` (the task) and `tasks/README.md`.
- Implement in small steps; test after each (`.venv/bin/python -m pytest`).
- Run it; write `tasks/NNNN-<title>.report.md` — counts/labels/problems only, no ids/values.
- Log a deliberate decision in `docs/decisions.md`; new study facts in `docs/study_design.md`.
- Leave the changes **uncommitted** (the maintainer is the final gate).
- End with `kanban_complete(summary="implemented; see report")`.

## Reviewer (card 2) brief (uses the `sdlc-review` skill)
- `kanban_show` card 2 (and card 1) first; treat the work as a claim to verify, not as proof.
- Inspect `git diff`; map **every** acceptance criterion to evidence.
- Run the tests yourself (`.venv/bin/python -m pytest`) plus one control path.
- Safety audit: no patient ids/values; small focused diff; no forbidden files touched.
- Verdict — exactly one:
  - approve → `kanban_complete(summary="approved; <what was verified>")`
  - request changes → `kanban_comment` (specific, reproducible) + re-queue card 1 (or a "Fix:" card for the implementer)
  - escalate → `kanban_block` (human decision / external prerequisite)
- Change the lens each round: 1 = cold read, 2 = execute, 3+ = contract + confirm prior fixes landed.

## Managing this well
- **One change = one implementer card + one reviewer card (child).** Don't bundle work.
- The task lives in `tasks/NNNN-*.md`; the card body points to it.
- Watch the board (app or `hermes kanban list`). A `blocked` card is usually a spawn failure —
  `hermes kanban show <id>` shows `last_failure_error`.
- **Path/backend is the #1 gotcha:** workers use the docker path (`/workspace/...`), not `D:\...`.
- **You are the final gate:** after the reviewer approves, `git add <files>` · `git commit` ·
  `git push origin main`.
- **Escalate, don't guess:** if a task needs a deliberate rule undone, stop and ask (per `AGENTS.md`).
