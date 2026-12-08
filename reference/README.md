# Public reference (PUBLIC_REFERENCE)

Open research data the dashboard positions the project's studies in (tab **Public data** on the skin microbiome,
gut microbiome, ceramide and metabolite pages; overview on the page **Batch & public data**). Code: `reference.py`
(reading and positioning), `batch.py` (batch diagnostics and corrections), this folder (building the reference).

## Where it goes

A folder `PUBLIC_REFERENCE` on the data drive, next to the study folders (`Z:\PUBLIC_REFERENCE\`). It is built
**outside myDRE** (it downloads from public archives) and brought in through the Z: drive like other new data.
It holds public data only, never anything of the project; the dashboard reads it where it is and writes nothing.

```
PUBLIC_REFERENCE/
  BUILD.txt                 what was built, from which files, when
  skin_microbiome/          samples.csv, values.csv, sources.csv
  gut_microbiome/
  ceramides/
  metabolites/
```

| File | Columns |
|---|---|
| `samples.csv` | `sample, cohort, condition, site, person, body_site, platform, accession, country` |
| `values.csv` | `sample` + one column per feature: genus (counts or relative abundance), ceramide (species like `CER[NP] C44` or classes like `Cer[NS]`), metabolite (any unit) |
| `sources.csv` | `cohort, citation, doi, accession, licence, url, notes` (every cohort needs one) |

`condition`: a disease label of `studies.toml` (MF, psoriasis, AD, HS, CSU, CLE) or `healthy` (synonyms such as
"healthy control", "mycosis fungoides" are understood). `site`: `lesional`, `non-lesional`, `healthy` (skin of a
volunteer), `stool`, `plasma` / `serum`. `person`: the same value for samples of one person within a cohort
(lesional and non-lesional skin of one patient); empty = every sample its own person.

## Building it (outside myDRE)

```
python reference/build_reference.py PUBLIC_REFERENCE --cache downloads
python reference/build_reference.py --keys mgnify MGYS00000604      # sample metadata keys of an MGnify study
```

Needs Python 3.11+, pandas (openpyxl for .xlsx). The sources are listed in `sources.toml`: one `[[source]]` per
cohort, with its recipe (see the header of `build_reference.py`), how its samples map to condition / site /
person, and its citation and licence. One source failing does not stop the others; `BUILD.txt` says what happened.

### What is in sources.toml

| Cohort | Modality | Samples | Contrast it gives | Status |
|---|---|---|---|---|
| Zhang 2022 MF skin (GEO GSE186083) | skin microbiome, 16S | 39 MF patients, lesion + contralateral skin | lesional vs non-lesional | built and checked |
| Licht 2024 MF skin (GEO GSE221149) | skin microbiome, shotgun | 20 MF patients, lesions + contralateral skin | lesional vs non-lesional | built and checked |
| Du 2023 psoriasis gut (GEO GSE239719) | gut microbiome, 16S | 32 untreated psoriasis, 35 healthy | patients vs healthy | built and checked |
| ST003062 psoriasis plasma (Metabolomics Workbench) | metabolites, untargeted | psoriasis, urticaria, healthy | patients vs healthy | recipe written, not yet run (needs internet) |
| Kong 2012 AD skin (MGnify MGYS00000604) | skin microbiome, 16S | AD children, healthy | patients vs healthy | example, `enabled = false`: check its keys first |
| Boiten 2019 AD ceramides (Mendeley Data) | ceramides | AD, healthy | patients vs healthy | example, `enabled = false`: download the file and name its columns |

No stratum corneum ceramide table could be downloaded and checked automatically yet. Candidates are listed in
`sources.toml` (per-volunteer tables on Mendeley Data; supplementary tables of open-access papers). Download one,
check its licence, and describe it with the `table` recipe.

## Batch: what may be compared

Every public cohort is its own batch (lab, sampling, extraction, primers or column, sequencer or mass
spectrometer, bioinformatics, units). The dashboard therefore never sets a raw value of one cohort next to a raw
value of another. It compares **differences within a cohort**: patients against that cohort's own healthy
controls, or lesional against non-lesional skin of the same persons; standardised (Hedges' g, d_z), pooled over
the public cohorts with a random-effects model. The project's studies are cohorts in the same way (2230, without
volunteers of its own, through its within-patient contrast). ComBat is offered for pictures only and only where
every cohort holds every condition. Details: `reference.py` and the Methods expander of the Public data tab.

## Licences

Keep each source's licence; the dashboard shows citation, DOI and licence per cohort. GEO: NCBI places no
restrictions on the use of GEO data, but submitters may hold rights; cite the paper. Metabolomics Workbench,
MGnify / ENA: public data, cite the study and the archive. Mendeley Data, Zenodo, supplementary tables: the
licence of the file (often CC BY 4.0).
