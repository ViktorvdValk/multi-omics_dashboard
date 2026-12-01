# literature/

Published findings on the four modalities of the dashboard (skin and gut microbiome, ceramides, energy metabolism)
in MF / CTCL and psoriasis, with related diseases where a combination has no data; and, to prepare for SKINERGY,
on its diseases (atopic dermatitis, HS, CSU, CLE) and modalities (transcriptomics, proteomics, lipidomics, plasma
metabolomics, spatial methods), response criteria and integration.

| file | what | read by |
|---|---|---|
| `overview.md` | the overview, ordered by modality, disease and strength of evidence; gaps our studies can fill | people |
| `skinergy.md` | the same for SKINERGY: its diseases and modalities, response definitions, integration | people |
| `findings.csv` | one row per directional finding | the dashboard (`literature.py`, the Literature tab of every single-modality page) |
| `references.csv` | the references | the dashboard, `python literature.py --bib` (BibTeX export) |

No PDFs and no copied text: this repository is public. Findings are paraphrased; full texts stay with the publishers.

## findings.csv

| column | values |
|---|---|
| `id` | unique, e.g. `skin-mf-staph` |
| `modality` | a view key of `modalities/`: `skin` (also nostril), `gut`, `ceramides`, `energy`, `transcriptomics`, `proteomics`, `lipidomics`, `metabolomics`, `maldi`, `spatial_transcriptomics`, `spatial_proteomics` |
| `disease` | a disease of `studies.toml` (`MF` (all of CTCL), `psoriasis`, `AD`, `HS`, `CSU`, `CLE`) or `vitiligo` (literature only) |
| `feature` | what is shown, e.g. `Staphylococcus`, `% EOS`, `Succinate` |
| `measure` | how the dashboard computes it from the loaded data: `taxon:<name>` (alternatives with `\|`, e.g. `taxon:Firmicutes\|Bacillota`), `derived:<index column>` (e.g. `derived:Shannon`, `derived:% NS`, `derived:th2_score`), `metabolite:<column>`, `gene:<symbol>`, `protein:<name>`, `lipid:<name>` (names case-insensitive, alternatives with `\|`); empty when it cannot be computed (other rank, not in the panel) |
| `comparison` | `lesional_vs_nonlesional`, `lesional_vs_healthy`, `nonlesional_vs_healthy`, `patients_vs_healthy` (with `site`), `with_global_severity`, `with_local_severity`, `over_treatment`, `responders_vs_nonresponders` (at baseline; response from `studies.toml`) |
| `site` | for `patients_vs_healthy`: `gut`, `nostril`, `plasma`; for the others optional (e.g. `blood`, `plasma`, `lesional`) |
| `direction` | `up`, `down`, `none`, `mixed` (studies disagree) |
| `evidence` | `meta-analysis`, `systematic review`, `several studies`, `single study`, `mixed` |
| `refs` | keys of `references.csv`, separated by `;` |
| `note` | one line (at most 160 characters) |

## In the dashboard

Each single-modality page has a **Literature** tab: the findings for the diseases of the selected samples, and what
those samples show. That check is descriptive (direction of medians per person, of paired lesional / non-lesional
differences, or of a rank correlation); it is not a test and says nothing about significance. Where a modality has no
published findings for a loaded disease (e.g. energy metabolism in MF), the findings of related diseases are shown and
marked "from ...".

## Adding or changing a paper

Literature search needs internet access, so it is done outside myDRE (Claude). Steps in `overview.md`, "How to add a
paper". Then run `python literature.py` (checks both tables) and `python -m pytest tests/test_literature.py`.
