#!/usr/bin/env python3
"""
make_demo_skinergy.py -- a SYNTHETIC SKINERGY-like drive, to develop and test the draft loaders and analyses before
the real data exists. Everything is made up at run time (ids, values, effects); nothing comes from patient data.

    python make_demo_skinergy.py <folder>        writes <folder>/CHDR9001_SKINERGY_DEMO/{metadata, processed/...}

Design (from the SKINERGY protocol, Koster et al. 2026): six diseases and healthy volunteers, visits M0 / M3 / M6
(healthy volunteers M0 / M3); skin biopsies (lesional and non-lesional; healthy skin of volunteers), tape strips,
blood and plasma; a spatial sub-study (three patients per disease, M0). Global scores: EASI (AD), PASI (psoriasis),
IHS4 (HS), UAS7 (CSU), CLASI-A (CLE), mSWAT (MF).

INVENTED effects (on the log scale, lesional skin unless said), so the tests can check that the analyses find them:
    AD         type 2 genes +2, barrier genes -1, S100A8 / S100A9 +1.5; two subtypes: type-2-high (+1 more on type 2
               genes) and IL-17 / IL-22-high (+1.5 on IL17A, IL22); short-chain ceramides up, long-chain down;
               CCL17 protein up in tape strips and in plasma (with EASI); plasma oleamide down
    psoriasis  IL-17 axis +2.5, S100A7 / S100A8 / S100A9 +1.5, KRT16 / MKI67 +1.5; plasma BCAAs up
    HS         B-cell genes +2, S100A8 / S100A9 +1.5; NON-RESPONDERS +1 more on B-cell genes at every visit
    CLE        interferon genes +2.5 in skin and +1.5 in blood (in blood too shrinking in responders)
    CSU        mast-cell genes +1
    MF         TOX, GATA3, CCR4 +1.5
    response   half of the patients respond (score -80 to -90%, UAS7 at most 5); in responders the lesional
               effects shrink to 20% by M3 and 10% by M6, in non-responders they stay at 90%
    treatment  the metadata's treatment column: the first four patients of every disease 'treatment A', the other
               four 'treatment B' (independent of response and subtype); healthy volunteers none
"""
from __future__ import annotations

import itertools
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import signatures as SG

STUDY = "9001"
FOLDER = f"CHDR{STUDY}_SKINERGY_DEMO"
GROUPS = {"AD": "AD", "PSO": "psoriasis", "HS": "HS", "CSU": "CSU", "CLE": "CLE", "MF": "MF", "healthy": "healthy"}
PER_GROUP = 8
VISITS, HV_VISITS = ("M0", "M3", "M6"), ("M0", "M3")
SCORE_RANGE = {"AD": (16, 40), "psoriasis": (10, 25), "HS": (11, 30), "CSU": (20, 40), "CLE": (10, 25), "MF": (5, 30)}
SIG = {k: v[0] for k, v in SG.SIGNATURES.items()}
MF_GENES = ["TOX", "GATA3", "CCR4"]
FILLER = [f"GENE{i:04d}" for i in range(1, 181)]
GENES = list(dict.fromkeys([g for gs in SIG.values() for g in gs] + MF_GENES + FILLER))
PROTEINS = ["CCL17", "CCL18", "CCL13", "IL13", "IL17A", "IL36G", "CXCL9", "CXCL10", "MMP12", "S100A12", "IL6",
            "CXCL8", "IFNG", "IL22", "TNF", "CXCL1", "SELE", "IL1B", "CCL22", "CCL27"]
LIPID_CLASSES = {"PC": [32, 34, 36, 38], "PE": [34, 36, 38], "TG": [48, 50, 52, 54], "SM": [34, 36, 40, 42],
                 "FA": [16, 18, 20, 22, 24, 26], "CE": [16, 18, 20], "Cer": [34, 36, 38, 40, 42, 44, 46, 48, 50]}
METABOLITES = ["isoleucine", "leucine", "valine", "glutamine", "tryptophan", "tyrosine", "phenylalanine", "methionine",
               "threonine", "oleamide", "carnitine", "acetylcarnitine", "citrate", "succinate", "lactate", "glucose",
               "creatinine", "urate", "kynurenine", "serotonin"] + [f"compound {i}" for i in range(1, 21)]
MZ = [f"{m:.4f}" for m in np.linspace(600.1234, 900.5678, 30)]
CELL_TYPES = ["keratinocyte", "fibroblast", "endothelial", "CD4 T cell", "CD8 T cell", "B cell", "plasma cell",
              "macrophage", "dendritic cell", "mast cell", "neutrophil", "pDC"]


def _effects(disease, subtype, responder, visit, nonresponder_hs_extra=True):
    """Gene -> log effect in lesional skin."""
    eff = {}

    def add(genes, x):
        for g in genes:
            eff[g] = eff.get(g, 0.0) + x
    if disease == "AD":
        add(SIG["th2_score"], 2.0 + (1.0 if subtype == 0 else 0.0))
        add(SIG["barrier_score"], -1.0)
        add(["S100A8", "S100A9"], 1.5)
        if subtype == 1:
            add(["IL17A", "IL22"], 1.5)
    elif disease == "psoriasis":
        add(SIG["th17_score"], 2.5)
        add(["S100A7", "S100A8", "S100A9"], 1.5)
        add(SIG["proliferation_score"], 1.5)
    elif disease == "HS":
        add(SIG["bcell_score"], 2.0)
        add(["S100A8", "S100A9"], 1.5)
    elif disease == "CLE":
        add(SIG["ifn_score"], 2.5)
    elif disease == "CSU":
        add(SIG["mastcell_score"], 1.0)
    elif disease == "MF":
        add(MF_GENES, 1.5)
    shrink = 1.0 if visit == "M0" else ({"M3": 0.2, "M6": 0.1}[visit] if responder else 0.9)
    eff = {g: x * shrink for g, x in eff.items()}
    if disease == "HS" and not responder and nonresponder_hs_extra:
        add(SIG["bcell_score"], 1.0)
    return eff


def make(out: str, seed: int = 11) -> tuple[str, dict]:
    """Write the drive. Returns (drive folder, truth): truth holds the invented response and AD subtype per subject."""
    rng = np.random.default_rng(seed)
    root = Path(out)
    study = root / FOLDER
    for sub in ("metadata", "processed/transcriptomics", "processed/lipidomics", "processed/proteomics",
                "processed/metabolomics", "processed/maldi", "processed/spatial"):
        (study / sub).mkdir(parents=True, exist_ok=True)
    seq = itertools.count(1)
    sid = lambda: f"SKG{next(seq):05d}"
    meta, truth = [], {"response": {}, "subtype": {}}
    samples = {k: [] for k in ("skin", "blood", "tape", "plasma", "maldi", "spatial")}
    subj = 100
    base_gene = dict(zip(GENES, rng.normal(3.0, 1.2, len(GENES))))
    for label, disease in GROUPS.items():
        for i in range(PER_GROUP):
            subj += 1
            healthy = disease == "healthy"
            responder = bool(i % 2 == 0) if not healthy else None
            subtype = i % 4 // 2 if disease == "AD" else None          # AD: 0, 0, 1, 1, 0, 0, 1, 1
            truth["response"][str(subj)] = responder
            truth["subtype"][str(subj)] = subtype
            lo, hi = SCORE_RANGE.get(disease, (0, 0))
            b = float(rng.uniform(lo, hi)) if not healthy else np.nan
            for visit in (HV_VISITS if healthy else VISITS):
                if healthy:
                    score = np.nan
                elif visit == "M0":
                    score = b
                elif disease == "CSU":
                    score = float(rng.uniform(0, 5)) if responder else float(rng.uniform(15, 30))
                else:
                    frac = rng.uniform(0.80, 0.90) if responder else rng.uniform(0.05, 0.30)
                    score = b * (1 - (frac if visit == "M6" else frac * 0.8))
                base = {"study": STUDY, "subject": str(subj), "group": label, "timepoint": visit,
                        "global_severity": round(score, 1) if not np.isnan(score) else "", "stage": "",
                        "treatment": "" if healthy else ("treatment A" if i < PER_GROUP // 2 else "treatment B")}
                info = {"disease": disease, "responder": responder, "subtype": subtype, "visit": visit, "score": score}
                skin_sites = ("",) if healthy else ("lesional", "non-lesional")
                for les in skin_sites:
                    for kind, source in (("skin", "skin biopsy"), ("tape", "tape strip")):
                        s = sid()
                        meta.append({**base, "sample_id": s, "sample_source": source, "lesion_status": les})
                        samples[kind].append((s, les or "healthy", info))
                    if visit in ("M0", "M6") or (healthy and visit == "M0"):
                        s = sid()
                        meta.append({**base, "sample_id": s, "sample_source": "biopsy section", "lesion_status": les})
                        samples["maldi"].append((s, les or "healthy", info))
                    if visit == "M0" and not healthy and i < 3 and les == "lesional":
                        s = sid()
                        meta.append({**base, "sample_id": s, "sample_source": "biopsy section (spatial)",
                                     "lesion_status": les})
                        samples["spatial"].append((s, les, info))
                for kind, source in (("blood", "blood"), ("plasma", "plasma")):
                    s = sid()
                    meta.append({**base, "sample_id": s, "sample_source": source, "lesion_status": ""})
                    samples[kind].append((s, kind, info))
    pd.DataFrame(meta)[["sample_id", "study", "subject", "group", "timepoint", "sample_source", "lesion_status",
                        "global_severity", "stage", "treatment"]].to_csv(study / "metadata" / "SKINERGY_metadata_V1.csv", index=False)

    # ---------------------------------------------------------------- transcriptomics (genes x samples counts)
    def counts(rows, systemic=False):
        cols = {}
        for s, site, info in rows:
            eff = {}
            if site == "lesional":
                eff = _effects(info["disease"], info["subtype"], info["responder"], info["visit"])
            elif site == "non-lesional":
                eff = {g: 0.25 * x for g, x in _effects(info["disease"], info["subtype"], info["responder"],
                                                          info["visit"]).items()}
            if systemic:
                shrink = 1.0 if info["visit"] == "M0" else ({"M3": 0.3, "M6": 0.2}[info["visit"]]
                                                           if info["responder"] else 0.9)
                eff = {g: 1.5 * shrink for g in SIG["ifn_score"]} if info["disease"] == "CLE" else {}
            mu = np.array([base_gene[g] + eff.get(g, 0.0) for g in GENES]) + rng.normal(0, 0.3, len(GENES))
            lam = np.exp(mu)
            lam = lam / lam.sum() * rng.uniform(2e6, 4e6)
            cols[s] = rng.poisson(lam)
        df = pd.DataFrame(cols, index=GENES)
        df.insert(0, "gene_name", GENES)
        df.insert(0, "gene_id", [f"ENSG9{i:010d}" for i in range(len(GENES))])
        return df
    counts(samples["skin"]).to_csv(study / "processed/transcriptomics/SKINERGY_skin_rnaseq_counts_V1.tsv",
                                   sep="\t", index=False)
    counts(samples["blood"], systemic=True).to_csv(
        study / "processed/transcriptomics/SKINERGY_blood_rnaseq_counts_V1.tsv", sep="\t", index=False)

    # ---------------------------------------------------------------- lipidomics (wide)
    species = [f"{c} {n}:{d}" for c, ns in LIPID_CLASSES.items() for n in ns for d in (0, 1)]
    lip = []
    for s, site, info in samples["tape"]:
        row = {"sample_id": s}
        for sp in species:
            cls, n = sp.split()[0], int(sp.split()[1].split(":")[0])
            e = 0.0
            if info["disease"] == "AD" and site == "lesional" and cls == "Cer":
                e = 0.8 if n <= 40 else (-0.8 if n >= 44 else 0.0)
                e *= 1.0 if info["visit"] == "M0" or not info["responder"] else 0.2
            row[sp] = round(float(np.exp(rng.normal(2 + e, 0.3))), 4)
        lip.append(row)
    pd.DataFrame(lip).to_csv(study / "processed/lipidomics/SKINERGY_tapestrip_lipids_V1.csv", index=False)

    # ---------------------------------------------------------------- proteomics (Olink long, tape strips + plasma)
    prot = []
    for kind in ("tape", "plasma"):
        for s, site, info in samples[kind]:
            for p in PROTEINS:
                e = 0.0
                if p == "CCL17" and info["disease"] == "AD" and (site == "lesional" or kind == "plasma"):
                    e = 0.08 * (info["score"] if not np.isnan(info["score"]) else 0)
                if p in ("IL17A", "IL36G") and info["disease"] == "psoriasis" and site == "lesional":
                    e = 2.0 * (1.0 if info["visit"] == "M0" or not info["responder"] else 0.2)
                prot.append({"SampleID": s, "Assay": p, "UniProt": "", "Panel": "Inflammation",
                             "NPX": round(float(rng.normal(5 + e, 0.4)), 3)})
    pd.DataFrame(prot).to_csv(study / "processed/proteomics/SKINERGY_olink_V1.csv", index=False)

    # ---------------------------------------------------------------- plasma metabolomics (long, made-up HMDB ids)
    hmdb = {m: f"HMDB9{i:06d}" for i, m in enumerate(METABOLITES)}
    met = []
    for s, site, info in samples["plasma"]:
        for m in METABOLITES:
            e = 0.0
            if info["disease"] == "psoriasis" and m in ("isoleucine", "leucine", "valine"):
                e = 0.6
            if info["disease"] == "AD" and m == "oleamide":
                e = -0.8
            met.append({"sample_id": s, "metabolite": m, "hmdb": hmdb[m],
                        "value": round(float(np.exp(rng.normal(3 + e, 0.25))), 4)})
    pd.DataFrame(met).to_csv(study / "processed/metabolomics/SKINERGY_plasma_metabolomics_V1.csv", index=False)

    # ---------------------------------------------------------------- MALDI-MSI (per region)
    mal = []
    for s, site, info in samples["maldi"]:
        for region in ("epidermis", "dermis"):
            row = {"sample_id": s, "region": region}
            for j, mz in enumerate(MZ):
                e = 0.7 if (info["disease"] == "psoriasis" and site == "lesional" and region == "epidermis"
                            and j < 5) else 0.0
                row[mz] = round(float(np.exp(rng.normal(4 + e, 0.3))), 3)
            mal.append(row)
    pd.DataFrame(mal).to_csv(study / "processed/maldi/SKINERGY_maldi_regions_V1.csv", index=False)

    # ---------------------------------------------------------------- spatial: IMC cells and Visium spots
    base_share = np.array([30, 15, 8, 8, 6, 2, 2, 10, 6, 4, 3, 1], float)
    for fname, n_units in (("SKINERGY_imc_cells_V1.csv", 400), ("SKINERGY_visium_spots_V1.csv", 250)):
        rows = []
        for s, site, info in samples["spatial"]:
            w = base_share.copy()
            if info["disease"] == "HS":
                w[CELL_TYPES.index("B cell")] *= 4
                w[CELL_TYPES.index("plasma cell")] *= 5
            if info["disease"] == "CLE":
                w[CELL_TYPES.index("pDC")] *= 5
            if info["disease"] == "CSU":
                w[CELL_TYPES.index("mast cell")] *= 3
            types = rng.choice(CELL_TYPES, size=n_units, p=w / w.sum())
            regions = rng.choice(["epidermis", "dermis"], size=n_units, p=[0.4, 0.6])
            rows += [{"sample_id": s, "roi": f"ROI{1 + k % 3}", "region": r, "cell_type": t}
                     for k, (t, r) in enumerate(zip(types, regions))]
        pd.DataFrame(rows).to_csv(study / "processed/spatial" / fname, index=False)
    return str(root), truth


if __name__ == "__main__":
    if len(sys.argv) != 2:
        print(__doc__)
        sys.exit(2)
    print(make(sys.argv[1])[0])
