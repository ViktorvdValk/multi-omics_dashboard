"""
make_demo_reference.py -- a SYNTHETIC public reference (PUBLIC_REFERENCE folder) for the demo data and the tests.

Nothing in it is real: cohort names start with 'Synthetic', the sources say so. It has what real public data has:
every cohort its own batch (a platform bias that multiplies some features in all its samples, other units), cohorts
with and without healthy controls, paired lesional / non-lesional cohorts, genus names written in other ways
('g__Staphylococcus', 'Propionibacterium' for Cutibacterium), ceramides as classes or species, metabolites as
'Succinic acid'. The disease effects are those of the demo data (Staphylococcus up and Cutibacterium down in
lesional skin, Faecalibacterium down in the gut, ceramide NP down and NS up, succinate up), so positioning finds
the demo's studies 'as in public data' once the batch is kept out, and not before.

    python make_demo_reference.py OUT_FOLDER
"""
from __future__ import annotations

import os
import sys

import numpy as np
import pandas as pd

import make_demo_data as MD

SOURCE = "Synthetic test data, not real (make_demo_reference.py)"


def _write(folder, samples, values, cohorts):
    os.makedirs(folder, exist_ok=True)
    pd.DataFrame(samples).to_csv(os.path.join(folder, "samples.csv"), index=False)
    pd.DataFrame(values).to_csv(os.path.join(folder, "values.csv"), index=False)
    pd.DataFrame([{"cohort": c, "citation": SOURCE, "doi": "", "accession": "", "licence": "CC0",
                   "url": "", "notes": note} for c, note in cohorts.items()]).to_csv(
        os.path.join(folder, "sources.csv"), index=False)


def _comp(rng, w, conc=14):
    x = rng.dirichlet(np.asarray(w, float) / np.sum(w) * conc + .03)
    x[x < 1e-3] = 0
    return x / x.sum()


def make(out: str, seed: int = 5) -> str:
    rng = np.random.default_rng(seed)
    # ---------------------------------------------------------------- skin microbiome
    genera = list(MD.SKIN) + ["Anaerococcus"]
    names = {g: g for g in genera}
    base = np.array(MD.SKIN_W["non-lesional"] + [0.5], float)
    samples, values, cohorts = [], [], {}

    def skin(cohort, written, bias, persons, design, platform, note):
        cohorts[cohort] = note
        for i in range(persons):
            infl = rng.uniform(0.5, 1.5)
            for cond, site in design(i):
                w = base.copy()
                if site == "lesional":
                    w[1] *= np.exp(1.1 * infl)                      # Staphylococcus
                    w[0] *= np.exp(-.5 * infl)                      # Cutibacterium
                x = _comp(rng, w * bias)
                sid = f"{cohort[:12].replace(' ', '')}_{i:03d}_{site[:3]}"
                samples.append({"sample": sid, "cohort": cohort, "condition": cond, "site": site,
                                "person": f"P{i:03d}", "body_site": "trunk", "platform": platform,
                                "accession": "", "country": ""})
                values.append({"sample": sid, **{written[g]: round(float(a) * 1e4) for g, a in zip(genera, x)}})

    bias_a = np.exp(rng.normal(0, 0.8, len(genera)))
    skin("Synthetic MF paired", {**names, "Cutibacterium": "Propionibacterium"}, bias_a, 20,
         lambda i: [("mycosis fungoides", "lesional"), ("mycosis fungoides", "non-lesional")], "16S V1-V3",
         "MF lesional and contralateral non-lesional skin, no healthy controls")
    bias_b = np.exp(rng.normal(0, 0.8, len(genera)))
    skin("Synthetic AD vs healthy", {g: f"g__{g}" for g in genera}, bias_b, 30,
         lambda i: [("atopic dermatitis", "lesional")] if i < 15 else [("healthy control", "healthy")], "16S V4",
         "AD lesional skin and healthy volunteers")
    bias_c = np.exp(rng.normal(0, 0.8, len(genera)))
    skin("Synthetic healthy skin", names, bias_c, 30, lambda i: [("healthy", "healthy")], "shotgun",
         "healthy volunteers only")
    _write(os.path.join(out, "skin_microbiome"), samples, values, cohorts)

    # ---------------------------------------------------------------- gut microbiome
    gut = list(MD.GUT)
    gw = np.array(MD.GUT_W, float)
    samples, values, cohorts = [], [], {}
    for cohort, n_pat, n_hv, note in (("Synthetic psoriasis gut", 20, 20, "psoriasis and healthy volunteers"),
                                      ("Synthetic healthy gut", 0, 30, "healthy volunteers only")):
        cohorts[cohort] = note
        bias = np.exp(rng.normal(0, 0.8, len(gut)))
        for i in range(n_pat + n_hv):
            patient = i < n_pat
            w = gw.copy()
            if patient:
                w[gut.index("Faecalibacterium")] *= np.exp(-1.0 * rng.uniform(0.5, 1.5))
            x = _comp(rng, w * bias)
            sid = f"{cohort[:12].replace(' ', '')}_{i:03d}"
            samples.append({"sample": sid, "cohort": cohort, "condition": "psoriasis" if patient else "HC",
                            "site": "stool", "person": f"P{i:03d}", "body_site": "", "platform": "16S V4",
                            "accession": "", "country": ""})
            values.append({"sample": sid, **{g: round(float(a) * 1e4) for g, a in zip(gut, x)}})
    _write(os.path.join(out, "gut_microbiome"), samples, values, cohorts)

    # ---------------------------------------------------------------- ceramides (classes or species)
    classes = ["NS", "NdS", "NP", "NH", "AS", "AP", "EOS", "EOP", "EOH"]
    share = np.array([10, 8, 25, 18, 8, 10, 3, 2, 3], float)
    samples, values, cohorts = [], [], {}
    for cohort, design, species, note in (
            ("Synthetic AD ceramides", lambda i: [("AD", "lesional")] if i < 15 else [("healthy", "healthy")],
             False, "class totals (Cer[NS] ...), AD lesional and healthy volunteers"),
            ("Synthetic psoriasis ceramides", lambda i: [("psoriasis", "lesional"), ("psoriasis", "non-lesional")],
             True, "species (CER[NP] C44 ...), lesional and non-lesional skin of the same patients")):
        cohorts[cohort] = note
        bias = np.exp(rng.normal(0, 0.5, len(classes)))
        units = 10 ** rng.uniform(0, 3)
        for i in range(30 if not species else 18):
            for cond, site in design(i):
                w = share.copy()
                if site == "lesional":
                    k = rng.uniform(0.5, 1.5)
                    w[classes.index("NP")] *= np.exp(-0.6 * k)
                    w[classes.index("NS")] *= np.exp(0.6 * k)
                x = rng.dirichlet(w * bias * 4) * units
                sid = f"{cohort[:12].replace(' ', '')}_{i:03d}_{site[:3]}"
                samples.append({"sample": sid, "cohort": cohort, "condition": cond, "site": site,
                                "person": f"P{i:03d}", "body_site": "forearm", "platform": "LC-MS",
                                "accession": "", "country": ""})
                if species:
                    row = {}
                    for c, a in zip(classes, x):
                        parts = rng.dirichlet(np.ones(3))
                        for n, p in zip((42, 44, 46) if not c.startswith("EO") else (66, 68, 70), parts):
                            row[f"CER[{c}] C{n}"] = round(float(a * p), 4)
                else:
                    row = {f"Cer[{c}]": round(float(a), 4) for c, a in zip(classes, x)}
                values.append({"sample": sid, **row})
    _write(os.path.join(out, "ceramides"), samples, values, cohorts)

    # ---------------------------------------------------------------- plasma metabolites
    samples, values, cohorts = [], [], {}
    for cohort, cond, note in (("Synthetic psoriasis plasma", "Psoriasis", "untargeted, arbitrary units"),
                               ("Synthetic urticaria serum", "chronic spontaneous urticaria", "targeted, uM")):
        cohorts[cohort] = note
        units = 10 ** rng.uniform(-1, 4)
        for i in range(40):
            patient = i < 20
            row = {}
            for m, name in (("Succinate", "Succinic acid"), ("Fumarate", "Fumaric acid"), ("Malate", "Malic acid"),
                            ("Isocitrate", "Isocitric acid"), ("Lactate", "Lactic acid")):
                level, eff = MD.METAB.get(m, (5.0, 0.0))
                k = rng.uniform(0.5, 1.5) if patient else 0.0
                row[name] = round(float(level * units * np.exp(eff * k * 1.5) * rng.lognormal(0, 0.25)), 5)
            sid = f"{cohort[:12].replace(' ', '')}_{i:03d}"
            samples.append({"sample": sid, "cohort": cohort, "condition": cond if patient else "Healthy control",
                            "site": "plasma" if "plasma" in cohort else "serum", "person": f"P{i:03d}",
                            "body_site": "", "platform": "LC-MS", "accession": "", "country": ""})
            values.append({"sample": sid, **row})
    _write(os.path.join(out, "metabolites"), samples, values, cohorts)
    with open(os.path.join(out, "README.txt"), "w") as fh:
        fh.write("Synthetic public reference for the demo and the tests (make_demo_reference.py). Not real data.\n")
    return out


if __name__ == "__main__":
    print("Synthetic reference written to", make(sys.argv[1] if len(sys.argv) > 1 else "PUBLIC_REFERENCE"))
