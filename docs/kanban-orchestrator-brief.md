# Orchestrator card — multioms_dashboard

You are the **orchestrator** for this board. Do **NOT** implement anything. One job:
index the open tasks in `tasks/` and create a **chained** implementer → reviewer pipeline
so they run **one at a time** (they share one repo working tree — never in parallel).

## Repo path — IMPORTANT, read this first
- **Inside your container the repo is at:** `/workspace/microbiome_analysis/multiomics_dashboard_v2/multiomics_dashboard`
- `cd` there before any file work; read/write under it; run tests with `.venv/bin/python -m pytest tests`.
- The dispatcher stores the **host** path `D:\HermesWorkspace\...` for bookkeeping. **Ignore it inside the container** — only the `/workspace/...` path actually exists for you. Do not `mkdir` or `cd` to any `D:\...` path.
- Open task = a `tasks/NNNN-*.md` with **no** `NNNN-*.report.md` next to it.
- Read each open task's `## Done when` and `## Do not` — that is what the implementer and
  reviewer must satisfy.

## Index (re-read `tasks/` every run — do not hardcode the list)
- **0005** stage per visit + a 0 global severity next to a lesional score (patches 0034–0039) — says *"run together with task 0006"*.
- **0006** where the global severity comes from (patch 0040, after 0005).
- **0007** batch effects + public reference (patches 0041–0043, after 0040).

**Order (patch dependencies): 0005 → 0006 → 0007.** 0005 + 0006 are one linked unit —
run 0005, then 0006, before 0007.

## Build this chain
For each task `T` (in order), create two cards and link them:
- `impl<T>` — assignee **implementer**, title `impl <T>: <task title>`
- `rev<T>`  — assignee **reviewer**, title `review <T>`, **parent = impl<T>**

Gate the next task on the previous review: **parent(impl<T+1>) = rev<T>**.
Resulting chain:
`impl_0005 → rev_0005 → impl_0006 → rev_0006 → impl_0007 → rev_0007`

Use `kanban_create` (with `parent` set for `rev<T>` and for each next `impl`), then
`kanban_link` where a link is not expressible at creation.

## Card bodies
- `impl<T>`: point at `tasks/<T>.md`; quote its `## Done when` and `## Do not`; run tests with
  `.venv/bin/python -m pytest tests`; hand off with `kanban_request_review`.
- `rev<T>`: run `.venv/bin/python -m pytest tests`, read the diff, check the Done-when
  checklist; `kanban_request_changes` or approve. **Do NOT push** — the user commits + pushes.

## Finish
Summarise the card ids and the link chain you created, then `kanban_complete`. Implement nothing.
