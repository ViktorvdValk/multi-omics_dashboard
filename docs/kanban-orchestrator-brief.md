# Orchestrator card — multiomics_dashboard

You are the **orchestrator** for this board. Do **NOT** implement anything. One job:
index the open tasks in `tasks/` and create a **chained** card 1 → reviewer pipeline
so they run **one at a time** (they share one repo working tree — never in parallel).
The workflow and the card bodies are in `docs/kanban-workflow.md`.

## Repo path — IMPORTANT, read this first
- **Inside your container the repo is at:** `/workspace/microbiome_analysis/multiomics_dashboard_v2/multiomics_dashboard`
  and the data drive at `/workspace/microbiome_analysis/metadata_dre` (see the table in `AGENTS.md`).
- `cd` there and run `git pull --rebase origin main` before any file work; read/write under it; run tests with
  `.venv/bin/python -m pytest tests`.
- The dispatcher stores the **host** path `D:\HermesWorkspace\...` for bookkeeping. **Ignore it inside the container** — only the `/workspace/...` path actually exists for you. Do not `mkdir` or `cd` to any `D:\...` path.

## Index (re-read `tasks/` every run — never hardcode the list)
- Open task = a `tasks/NNNN-*.md` (not `TEMPLATE*`) with **no** `NNNN-*.report.md` next to it and a status other
  than `done` or `dropped`.
- For each open task read its first lines (`Status`, `Owner`, `Patch`, `Related`) and its `## Done when` and
  `## Do not` — that is what card 1 and the reviewer must satisfy.
- **Card 1 type:** `Status: code done (Claude ...)` or `Patch: none: the change is on main` → a **checker** card
  (pull, test, run the real data, report; no code changes). Otherwise → an **implementer** card.
- **Order:** by number, unless a task's `Related` / `Patch` line says it must run after another open task.

## Build this chain
For each open task `T` (in order), create two cards and link them:
- `card1<T>` — assignee **implementer**, title `impl <T>: <task title>` or `check <T>: <task title>`
- `rev<T>`  — assignee **reviewer**, title `review <T>`, **parent = card1<T>**

Gate the next task on the previous review: **parent(card1<T+1>) = rev<T>**.
Resulting chain (example with two open tasks): `card1_A → rev_A → card1_B → rev_B`

Use `kanban_create` (with `parent` set for `rev<T>` and for each next card 1), then
`kanban_link` where a link is not expressible at creation.

## Card bodies
- `card1<T>`: point at `tasks/<T>.md`; quote its `## Done when` and `## Do not`; start with
  `git pull --rebase origin main`; run tests with `.venv/bin/python -m pytest tests`; real data from
  `/workspace/microbiome_analysis/metadata_dre`; finish with `kanban_complete` (the reviewer is its child and
  starts then). A checker card says: "the code is on main: do not rewrite it".
- `rev<T>`: run `.venv/bin/python -m pytest tests`, read the diff (checker card: the task's commit on `main` and
  the report), check the Done-when checklist; approve with `kanban_complete`, request changes with
  `kanban_comment`, escalate with `kanban_block`. **Do NOT push** — the user commits + pushes.
- No patient, subject or sample ids, visit dates or measured values in any card body.

## Finish
Summarise the card ids and the link chain you created, then `kanban_complete`. Implement nothing.
