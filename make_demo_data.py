#!/usr/bin/env python3
"""
make_demo_data.py -- SYNTHETIC data in the real file layout, to try the dashboard without real data.

    python make_demo_data.py demo_data            manual layout (below)
    python make_demo_data.py demo_drive --drive   data drive layout, from demo_spec.toml (make_demo_drive)

make_demo_drive writes a synthetic copy of the data drive (CHDR folders with metadata/ and processed/<modality>/)
whose studies, groups, sites, timepoint labels, sizes and levels come from demo_spec.toml. Hermes updates the
values in demo_spec.toml from the real data (tasks/0002); check_spec guards the rules of that file. Every id in
the generated files is made up at run time; nothing in it comes from real data.

Manual layout (main):

Writes
    demo_data/meta_data_all3_new.csv                      sequencing metadata (skin, nostril and gut rows)
    demo_data/CHDR*/output_emu_99_emu_db/<sample>/...     filtered Emu tables
    demo_data/ceramides_long.csv                          studies 1806 and 1947, a subset of the patients
    demo_data/energy_blister.txt, energy_plasma.txt       study 1806: succinate, fumarate, malate, isocitrate
                                                          (tab-separated, decimal comma, Subj_ID like 201_AB)

Made difficult on purpose, like real files: subject ids are written differently per file ('012', 12,
'12_AB'), every file has its own timepoint labels (v1/v2/v3, 1/3, 0/1/2, 'nvt', blank), not every
modality has every visit, and some concentrations are zero or missing.
Every patient has a hidden 'inflammation' score that shifts lesional skin (Staphylococcus up), gut
(Faecalibacterium down), lesional ceramides (lower carbon numbers) and succinate, so the modalities are related.
"""
import itertools
import os
import re
import sys
import tomllib

import numpy as np
import pandas as pd

SKIN = ["Cutibacterium", "Staphylococcus", "Corynebacterium", "Streptococcus", "Micrococcus", "Moraxella",
        "Dolosigranulum", "Lawsonella", "Acinetobacter", "Pseudomonas"]
GUT = ["Bacteroides", "Faecalibacterium", "Prevotella", "Bifidobacterium", "Blautia", "Roseburia", "Akkermansia",
       "Escherichia", "Ruminococcus", "Lachnospira", "Alistipes", "Streptococcus", "Veillonella", "Enterococcus"]
SKIN_W = {"non-lesional": [8, 3, 3, 1, 1, .3, .3, 1, .5, .3], "lesional": [5, 5, 2, 1, .8, .3, .2, .8, .6, .5],
          "nostril": [1, 4, 6, 1, .5, 2, 4, .3, .3, .2]}
GUT_W = [8, 6, 4, 3, 5, 4, 2, .5, 4, 3, 3, .5, 1, .3]
CER = [(c, n) for c in ("NS", "NdS", "NP", "NH", "AS", "AP") for n in (34, 36, 38, 40, 42, 44, 46, 48)] + \
      [(c, n) for c in ("EOS", "EOP", "EOH") for n in (66, 68, 70)]
METAB = {"Succinate": (1.3, .45), "Fumarate": (.35, .25), "Malate": (1.6, .1), "Isocitrate": (180., -.1)}
SHARED = "CHDR1806_SK_FC_and_CHDR1947_FC"
INITIALS = ["AN", "AQ", "BK", "CD", "EF", "GH", "JL", "MP", "RS", "TV", "WX", "YZ"]


def main(out):
    rng = np.random.default_rng(11)
    os.makedirs(out, exist_ok=True)
    meta, cer, energy = [], [], {"blister": [], "plasma": []}

    def write_emu(folder, sample, genera, x):
        p = os.path.join(out, folder, "output_emu_99_emu_db", sample)
        os.makedirs(p, exist_ok=True)
        rows = []
        for g, a in zip(genera, x):
            if a > 0:
                for sp, f in enumerate(rng.dirichlet(np.ones(rng.integers(1, 3)))):
                    rows.append(dict(tax_id=str(abs(hash((g, sp))) % 10 ** 6), abundance=a * f,
                                     species=f"{g} sp{sp + 1}", genus=g, keep_for_analysis="True"))
        rows.append(dict(tax_id="unassigned", abundance=.01, species=None, genus=None, keep_for_analysis="True"))
        pd.DataFrame(rows).to_csv(os.path.join(p, f"{sample}_rel-abundance_filtered.tsv"), sep="\t", index=False)

    def comp(w, conc=14):
        x = rng.dirichlet(np.array(w, float) / np.sum(w) * conc + .03)
        x[x < 1e-3] = 0
        return x / x.sum()

    def skin(site, infl, region):
        w = np.array(SKIN_W[site], float)
        if site == "lesional":
            w[1] *= np.exp(1.1 * infl)
            w[0] *= np.exp(-.5 * infl)
        w[0] *= 2 if region == "sebaceous" else 1
        w[2] *= 1.8 if region == "moist" else 1
        return comp(w)

    def gut(infl):
        w = np.array(GUT_W, float)
        w[1] *= np.exp(-.6 * infl)
        w[7] *= np.exp(.9 * infl)
        return comp(w, 16)

    def add_meta(sample, study, subj, group, site, lesion, stage, pasi, region, tp):
        meta.append(dict(sample_id=sample, study=study, subject=subj, group=group, site=site, lesion_status=lesion,
                         region_location="trunk" if site == "skin" else None, region=region,
                         global_severity=pasi, stage=stage, timepoint=tp))

    def add_cer(study, subj_num, occ, loc, infl):
        for cls, n in CER:
            eo = cls.startswith("EO")
            base = 40 * np.exp(-((n - (68 if eo else 44)) / 4.5) ** 2)
            tilt = np.exp(-.10 * infl * (n - 42)) if (loc == "lesional" and not eo) else 1.0
            v = base * tilt * (np.exp(-.35 * infl) if (eo and loc == "lesional") else 1.0) * rng.lognormal(0, .25)
            u = rng.uniform()
            v = 0.0 if (v < .25 and u < .5) else np.nan if u > .99 else round(v, 3)     # low values: often 0
            cer.append(dict(study=f"CHDR{study}", subject=subj_num, occ=occ, location=loc,
                            ceramide=f"{cls}_C{n}", value=v))

    def add_energy(subj_id, time, infl, counter=[1000]):
        for site, k in (("blister", 1.0), ("plasma", .3)):
            counter[0] += 1
            row = {"LCAB_ID": f"TES0019_{counter[0]}_A", "Subj_ID": subj_id, "Sampling_time": time}
            for m, (base, eff) in METAB.items():
                v = base * np.exp(eff * k * infl) * rng.lognormal(0, .2)
                row[m] = f"{v:.3f}".replace(".", ",") if rng.uniform() > .02 else ""
            energy[site].append(row)

    regions = ["moist", "sebaceous", "dry"]
    n = 0
    # ---- 2230: MF / FMF, skin (L, NL) + nostril only; no timepoint label, a few patients with a follow-up ('fu')
    for group, stages in (("MF", ["IA", "IB", "IIB", "IV"]), ("FMF", ["IA", "IB"])):
        for si, stage in enumerate(stages):
            for j in range(6):
                n += 1
                subj, region, infl = f"{n:03d}", regions[n % 3], si * .8 + rng.normal(0, .5)
                for tp, f in ((None, 1.0), ("fu", .6)):
                    if tp == "fu" and j > 0:
                        continue
                    for lesion in ("lesional", "non_lesional", "RNOS"):
                        site = {"non_lesional": "non-lesional", "RNOS": "nostril"}.get(lesion, lesion)
                        s = f"NBD{n:03d}_{lesion}" + ("_fu" if tp else "")
                        add_meta(s, "2230", subj, group, "skin", lesion, stage, None,
                                 None if lesion == "RNOS" else region, tp)
                        write_emu("CHDR2230_SK", s, SKIN, skin(site, infl * f, region))
    # ---- 1947: mild MF + healthy; skin v1/v2/v3, gut v1/v3, ceramides occ 1/3
    for i in range(12):
        subj, region, infl = f"{100 + i:03d}", regions[i % 3], rng.normal(.3, .5)
        for tp, f in (("v1", 1.0), ("v2", .8), ("v3", .5)):
            if tp == "v2" and i >= 6:
                continue
            for lesion in ("lesional", "non_lesional"):
                s = f"S47_{subj}_{lesion}_{tp}"
                add_meta(s, "1947", subj, "MF", "skin", lesion, "IA", None, region, tp)
                write_emu("CHDR1947_SK", s, SKIN, skin(lesion.replace("_", "-"), infl * f, region))
                if i < 9 and tp != "v2":
                    add_cer("1947", 100 + i, {"v1": 1, "v3": 3}[tp], lesion.replace("_", " "), infl * f)
            if tp != "v2":
                add_meta(f"S47_{subj}_FC_{tp}", "1947", subj, "MF", "gut", None, "IA", None, None, tp)
                write_emu(SHARED, f"S47_{subj}_FC_{tp}", GUT, gut(infl * f))
    for i in range(8):
        subj, region = f"{150 + i:03d}", regions[i % 3]
        add_meta(f"S47_{subj}_SK", "1947", subj, "healthy", "skin", "healthy", None, None, region, "v1")
        write_emu("CHDR1947_SK", f"S47_{subj}_SK", SKIN, skin("non-lesional", 0, region))
        add_meta(f"S47_{subj}_FC", "1947", subj, "healthy", "gut", None, None, None, None, "v1")
        write_emu(SHARED, f"S47_{subj}_FC", GUT, gut(rng.normal(0, .3)))
        if i < 6:
            add_cer("1947", 150 + i, 1, "healthy", 0.0)
    # ---- 1806: psoriasis (PASI) + healthy; skin/gut baseline + week12, ceramides occ 1/2, energy 0/1/2
    for i in range(24):
        pasi = round(float(rng.uniform(2, 30)), 1)
        infl = (pasi - 4) / 9 + rng.normal(0, .35)
        subj, region, sid = f"{200 + i:03d}", regions[i % 3], f"{200 + i}_{INITIALS[i % 12]}"
        for tp, f in (("baseline", 1.0), ("week12", .35)):
            if tp == "week12" and i >= 16:
                continue
            for lesion in ("lesional", "non_lesional"):
                s = f"S06_{subj}_{lesion}_{tp}"
                add_meta(s, "1806", subj, "psoriasis", "skin", lesion, None, pasi, region, tp)
                write_emu(SHARED, s, SKIN, skin(lesion.replace("_", "-"), infl * f, region))
                if i < 20:
                    add_cer("1806", 200 + i, {"baseline": 1, "week12": 2}[tp], lesion.replace("_", "-"), infl * f)
            if i < 20:
                add_meta(f"S06_{subj}_FC_{tp}", "1806", subj, "psoriasis", "gut", None, None, pasi, None, tp)
                write_emu(SHARED, f"S06_{subj}_FC_{tp}", GUT, gut(infl * f))
        if i < 18:
            for time, f in ((0, 1.0), (1, .7), (2, .35)):
                if time == 0 or i < 14:
                    add_energy(sid, time, infl * f)
    for i in range(8):
        subj, region, sid = f"{250 + i:03d}", regions[i % 3], f"{250 + i}_{INITIALS[i % 12]}"
        add_meta(f"S06_{subj}_SK", "1806", subj, "healthy", "skin", "healthy", None, None, region, "baseline")
        write_emu(SHARED, f"S06_{subj}_SK", SKIN, skin("non-lesional", 0, region))
        add_meta(f"S06_{subj}_FC", "1806", subj, "healthy", "gut", None, None, None, None, "baseline")
        write_emu(SHARED, f"S06_{subj}_FC", GUT, gut(rng.normal(0, .3)))
        add_cer("1806", 250 + i, 1, "healthy", 0.0)
        add_energy(sid, 0 if i % 2 else "nvt", 0.0)

    pd.DataFrame(meta).to_csv(os.path.join(out, "meta_data_all3_new.csv"), index=False)
    pd.DataFrame(cer).to_csv(os.path.join(out, "ceramides_long.csv"), index=False)
    for site, rows in energy.items():
        pd.DataFrame(rows).to_csv(os.path.join(out, f"energy_{site}.txt"), sep="\t", index=False)
    print(f"Demo data written to {out}/  ({len(meta)} sequencing samples, {len(cer)} ceramide rows, "
          f"{len(energy['blister'])} + {len(energy['plasma'])} energy rows)")
    return out



# =============================================================== the data drive, from demo_spec.toml
SPEC_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "demo_spec.toml")
SPEC_STUDIES = ("1806", "1947", "2230")
SPEC_SITES = ("lesional", "non-lesional", "nostril")
SPEC_SHARE_SITES = ("non-lesional", "nostril")      # lesional skin: the non-lesional share + the invented effect
SPEC_FILES = ("skin_microbiome", "gut_microbiome", "ceramides", "energy")
# The rules of demo_spec.toml (see its header). "*study" / "*file" / "*body" / "*label": any key of that kind.
SPEC_SCHEMA = {
    "format": "int", "seed": "int",
    "persons": {"in_2230_and_1947": "count"},
    "studies": {"*study": {
        "patients": {"*label": "count"}, "stages": "labels", "skin_sites": "sites", "second_lesion": "share",
        "global_score": {"name": "label", "low": "level", "high": "level"},
        "local_score": {"name": "label", "low": "level", "high": "level"},
        "visits": {"*file": {"*label": "share"}}, "healthy_visit": {"*file": "label"}}},
    "skin_microbiome": {"reads": {"low": "level", "high": "level"}, "genera": "labels", "share": {"*body": "levels"}},
    "gut_microbiome": {"reads": {"low": "level", "high": "level"}, "genera": "labels", "share": "levels"},
    "energy": {"level": {"*label": "level"}, "spread": "level", "missing": "share"},
    "ceramides": {"classes": "labels", "carbons": "ints", "eo_classes": "labels", "eo_carbons": "ints",
                  "zero": "share", "missing": "share"},
    "quirks": {"empty_header_cell": "bool", "hex_barcode_rows": "bool", "skin_row_without_lesion_status": "bool",
               "tied_lesion_scores": "bool"},
}
_LABEL_OK = re.compile(r"^(?:[A-Za-z][A-Za-z0-9 .+\-]{0,29}|-?\d{1,3}(?:\.\d)?)$")
_ID_LIKE = re.compile(r"\d{4,}|_|DS\d+NBD|[\\/:]|\.(?:xlsx?|csv|tsv|txt)$", re.I)
# the shapes of ids, dates, file names and paths, searched in the whole text of demo_spec.toml (comments too)
_ID_IN_TEXT = [
    re.compile(r"DS\d+NBD", re.I),                          # sequencing ids
    re.compile(r"(?<![\w])(?:1393|1394)_\w|CMD\d{3,}|TES\d{3,}", re.I),   # NGID / LCAB ids
    re.compile(r"(?<![\w.])\d{1,4}_[A-Za-z]{2}(?![\w])"),       # subject id with initials
    re.compile(r"(?<![\w])(?=[0-9A-F]*\d)(?=[0-9A-F]*[A-F])[0-9A-F]{8,}(?![\w])", re.I),   # hex swab barcodes
    re.compile(r"(?<![\w.])\d{1,2}[-/.]\d{1,2}[-/.]\d{2,4}(?![\w])|(?<!\d)(?:19|20)\d{2}-\d{2}-\d{2}"),   # dates
    re.compile(r"\w\.(?:xlsx?|csv|tsv|txt|biom)(?![\w])", re.I),    # file names
    re.compile(r"[A-Za-z]:\\|\\\\|/mnt/|/home/|/Users/|myDRE[\\/]", re.I),   # paths
]


def load_spec(path=None) -> dict:
    with open(path or SPEC_FILE, "rb") as fh:
        return tomllib.load(fh)


def check_spec_file(path=None) -> list:
    """check_spec on demo_spec.toml (or `path`), plus its whole text, comments included, searched for anything
    shaped like an id, a date, a file name or a path. Like check_spec, a problem names the place, never the value."""
    with open(path or SPEC_FILE, encoding="utf-8") as fh:
        text = fh.read()
    problems = [f"line {n}, column {m.start() + 1}: looks like an id, a date, a file name or a path"
                for n, line in enumerate(text.splitlines(), 1) for rx in _ID_IN_TEXT for m in rx.finditer(line)]
    try:
        spec = tomllib.loads(text)
    except tomllib.TOMLDecodeError as exc:
        return problems + [f"is not valid TOML ({exc})"]
    return problems + check_spec(spec)


def _number(v) -> bool:
    return isinstance(v, (int, float)) and not isinstance(v, bool)


def _label_problem(v) -> str:
    if not isinstance(v, str):
        return "is not text"
    if _ID_LIKE.search(v) or not _LABEL_OK.match(v):
        return "is not a plain name (no '_', no run of 4 digits, no file name or path)"
    return ""


def _value_problem(kind, v) -> str:
    if kind == "int":
        return "" if isinstance(v, int) and not isinstance(v, bool) else "is not a whole number"
    if kind == "bool":
        return "" if isinstance(v, bool) else "is not true / false"
    if kind == "count":
        ok = isinstance(v, int) and not isinstance(v, bool) and v >= 0 and v % 5 == 0
        return "" if ok else "is not a count rounded to 5"
    if kind == "share":
        ok = _number(v) and 0 <= v <= 1 and round(v, 2) == v
        return "" if ok else "is not a share between 0 and 1 with at most 2 decimals"
    if kind == "level":
        ok = _number(v) and v >= 0 and float(f"{v:.2g}") == float(v)
        return "" if ok else "has more than 2 significant digits (or is negative)"
    if kind == "label":
        return _label_problem(v)
    if kind in ("labels", "sites", "levels", "ints"):
        if not isinstance(v, list) or not v:
            return "is not a list"
        for j, x in enumerate(v, 1):                     # the place of a wrong item, never its value
            if kind == "labels" and _label_problem(x):
                return f"item {j} " + _label_problem(x)
            if kind == "sites" and x not in SPEC_SITES:
                return f"item {j} is not one of {list(SPEC_SITES)}"
            if kind == "levels" and _value_problem("level", x):
                return f"item {j} " + _value_problem("level", x)
            if kind == "ints" and not (isinstance(x, int) and not isinstance(x, bool) and 10 <= x <= 99):
                return f"item {j} is not a carbon number 10-99"
        return ""
    return f"has an unknown kind {kind}"


def _key_problem(kind, k) -> str:
    if kind == "*study":
        return "" if k in SPEC_STUDIES else f"is not one of the studies {list(SPEC_STUDIES)}"
    if kind == "*file":
        return "" if k in SPEC_FILES else f"is not one of the data files {list(SPEC_FILES)}"
    if kind == "*body":
        return "" if k in SPEC_SHARE_SITES else f"is not one of {list(SPEC_SHARE_SITES)} (lesional skin has " \
                                                 f"no share of its own: its difference is invented)"
    return _label_problem(k)


def _shown(k, i) -> str:
    """A key as it may appear in a problem: itself if it is a plain name, else only its place."""
    return str(k) if isinstance(k, str) and not _label_problem(k) else f"[key {i}]"


def check_spec(spec: dict) -> list:
    """Every way demo_spec.toml breaks its rules (empty list: none). See the header of demo_spec.toml.
    A problem names the place (field, key number, item number), never the value: the value may be the very
    thing that must not be shown."""
    problems = []

    def walk(node, schema, where):
        if isinstance(schema, str):
            p = _value_problem(schema, node)
            if p:
                problems.append(f"{where} {p}")
            return
        if not isinstance(node, dict):
            problems.append(f"{where} should be a table")
            return
        wild = next((k for k in schema if k.startswith("*")), None)
        for i, (k, v) in enumerate(node.items(), 1):
            path = f"{where}.{_shown(k, i)}" if where else _shown(k, i)
            if k in schema:
                walk(v, schema[k], path)
            elif wild:
                p = _key_problem(wild, k)
                if p:
                    problems.append(f"{path}: the key {p}")
                else:
                    walk(v, schema[wild], path)
            else:
                problems.append(f"{path} is not a known field")

    walk(spec, SPEC_SCHEMA, "")
    if "skin_microbiome" in spec and "non-lesional" not in spec["skin_microbiome"].get("share", {}):
        problems.append("skin_microbiome.share has no non-lesional share")
    for name in ("skin_microbiome", "gut_microbiome"):
        m = spec.get(name, {})
        n = len(m.get("genera", []))
        shares = m.get("share", {})
        for site, lst in (shares.items() if isinstance(shares, dict) else [("", shares)]):
            if isinstance(lst, list) and len(lst) != n:
                problems.append(f"{name}.share{'.' + site if site else ''} has {len(lst)} values for {n} genera")
    for study, st in spec.get("studies", {}).items():
        for score in ("global_score", "local_score"):
            s = st.get(score, {})
            if _number(s.get("low")) and _number(s.get("high")) and s["low"] >= s["high"]:
                problems.append(f"studies.{study}.{score}: low is not below high")
    k = spec.get("persons", {}).get("in_2230_and_1947", 0)
    mf = [spec.get("studies", {}).get(s, {}).get("patients", {}).get("MF", 0) for s in ("2230", "1947")]
    if isinstance(k, int) and k > min(mf):
        problems.append("persons.in_2230_and_1947 is larger than the MF patients of 2230 or 1947")
    return problems


# the place of each genus in the Biotaviz tree (phylum); a genus not listed sits under 'Other phylum'
PHYLUM = {"Cutibacterium": "Actinomycetota", "Corynebacterium": "Actinomycetota", "Micrococcus": "Actinomycetota",
          "Lawsonella": "Actinomycetota", "Bifidobacterium": "Actinomycetota",
          "Staphylococcus": "Bacillota", "Streptococcus": "Bacillota", "Dolosigranulum": "Bacillota",
          "Blautia": "Bacillota", "Roseburia": "Bacillota", "Ruminococcus": "Bacillota", "Lachnospira": "Bacillota",
          "Faecalibacterium": "Bacillota", "Veillonella": "Bacillota", "Enterococcus": "Bacillota",
          "Moraxella": "Pseudomonadota", "Acinetobacter": "Pseudomonadota", "Pseudomonas": "Pseudomonadota",
          "Escherichia": "Pseudomonadota", "Bacteroides": "Bacteroidota", "Prevotella": "Bacteroidota",
          "Alistipes": "Bacteroidota", "Akkermansia": "Verrucomicrobiota"}
# the invented effects of the hidden inflammation score (per genus / metabolite, on the ln scale)
SKIN_EFFECT = {"Staphylococcus": 1.1, "Cutibacterium": -0.5}
GUT_EFFECT = {"Faecalibacterium": -0.6, "Escherichia": 0.9}
ENERGY_EFFECT = {"Succinate": 0.45, "Fumarate": 0.25, "Malate": 0.1, "Isocitrate": -0.1}
VISIT_POSITION = {"screening": 0.0, "baseline": 0.0, "mid": 0.5, "mid2": 0.7, "follow-up": 1.0}
NGID_PREFIX = {"2230": "1393", "1947": "1394", "1806": "CMD00304"}


def _canonical(study, labels, label):
    """The timepoint the dashboard proposes for a label of one file in drive mode (datasets.timepoint_map with
    one_metadata_file=False): the study's overrides if they cover every label of the file, else the guess on the
    file's own labels. The generator gives a patient the same scores at the same timepoint in every file."""
    import datasets as DS
    real = [x for x in labels if x.strip().lower() not in DS.NOT_APPLICABLE]
    covered = bool(real) and all(DS._override_timepoint(study, x) for x in real)
    return (DS._override_timepoint(study, label) if covered else None) or \
        DS._guess(sorted(labels)).get(label, "baseline")


def _write_biotaviz(path, columns, genera, quirk_empty_column=False):
    """columns: {sample name: reads per genus}. Root > phylum > genus > species rows, read counts per sample."""
    names = list(columns)
    reads = np.array([columns[n] for n in names], dtype=float).T            # genera x samples
    unassigned = np.round(reads.sum(axis=0) * 0.02)
    phyla = sorted({PHYLUM.get(g, "Other phylum") for g in genera})
    rows = [["#class", "class id"] + names, ["1.", "no - Root"] + list(reads.sum(axis=0) + unassigned)]
    for i, ph in enumerate(phyla, 1):
        gi = [j for j, g in enumerate(genera) if PHYLUM.get(g, "Other phylum") == ph]
        rows.append([f"1.{i}.", f"phylum - {ph}"] + list(reads[gi].sum(axis=0)))
        for k, j in enumerate(gi, 1):
            g = genera[j]
            rows.append([f"1.{i}.{k}.", f"genus - {g}"] + list(reads[j]))
            split = (0.7, 0.3) if len(g) % 2 else (1.0,)                    # one or two species per genus
            for m, f in enumerate(split, 1):
                rows.append([f"1.{i}.{k}.{m}.", f"species - {g} sp{m}"] + list(np.round(reads[j] * f)))
    table = pd.DataFrame(rows)
    if quirk_empty_column and len(names) > 2:                                # an empty spacer column
        at = 2 + len(names) // 2
        table.insert(at, "spacer", [""] * len(table))
    table.to_excel(path, header=False, index=False)


def make_demo_drive(out, spec=None):
    """Write a synthetic data drive to `out` from demo_spec.toml (or `spec`: a path or a dict). Returns out."""
    if spec is None or isinstance(spec, (str, os.PathLike)):
        problems = check_spec_file(spec)
        spec = load_spec(spec) if not problems else None
    else:
        problems = check_spec(spec)
    if problems:
        raise ValueError("demo_spec.toml breaks its rules: " + "; ".join(problems))
    rng = np.random.default_rng(spec.get("seed", 11))
    quirks = spec.get("quirks", {})
    seq = itertools.count(1)
    lcab = itertools.count(1)

    def ds_id():
        n = next(seq)
        return f"DS{n // 1000:02d}NBD{n % 1000:03d}"

    def hexcode():
        return "".join(rng.choice(list("0123456789ABCDEF"), 9))

    def folder(study, *parts):
        p = os.path.join(out, f"CHDR{study}_DEMO", *parts)
        os.makedirs(p, exist_ok=True)
        return p

    # ---- patients: numbers 901, 902 ... in every study, so the same number is a different person per study
    people = {}
    for study, st in spec["studies"].items():
        lst, n = [], 900
        for group, k in st.get("patients", {}).items():
            for _ in range(k):
                n += 1
                second = group != "healthy" and rng.uniform() < st.get("second_lesion", 0)
                lst.append(dict(study=study, number=str(n), group=group, base=float(rng.uniform()),
                                stage=str(rng.choice(st["stages"])) if group == "MF" and st.get("stages") else "",
                                lesions=2 if second else 1, ou=f"{NGID_PREFIX[study]}_{n}", dual=False))
        people[study] = lst
    # persons in 2230 and 1947: the LAST MF patients of 2230 are the FIRST of 1947, so one person has two
    # different numbers, and the same number (e.g. 901) is a different person in each study, as in the real data
    k = spec.get("persons", {}).get("in_2230_and_1947", 0)
    a = [p for p in people.get("2230", []) if p["group"] == "MF"][-k:] if k else []
    b = [p for p in people.get("1947", []) if p["group"] == "MF"][:k]
    for p, q in zip(a, b):                                    # one person, a number in each study
        ou = f"1393_{p['number']}_1394_{q['number']}"
        q["base"], p["ou"], q["ou"], p["dual"], q["dual"] = p["base"], ou, ou, True, True

    if quirks.get("tied_lesion_scores"):           # two lesions with the same local severity: L1 is the most severe
        tied = next((p for lst in people.values() for p in lst if p["lesions"] == 2), None)
        if tied:
            tied["tied"] = True
    severity = {}

    def scores(p, st, canon):
        """(global, [local per lesion], hidden inflammation) of a patient at a visit; the same in every file."""
        key = (p["study"], p["number"], canon)
        if key not in severity:
            if p["group"] == "healthy":
                severity[key] = (0.0, [], float(rng.normal(0, 0.3)))
            else:
                pos = VISIT_POSITION.get(canon, 0.5)
                level = p["base"] * (1 - 0.4 * pos) + float(rng.normal(0, 0.05))
                g, l = st["global_score"], st["local_score"]
                glob = round(g["low"] + (g["high"] - g["low"]) * min(max(level, 0), 1), 1)
                lv = min(max(level, 0.05), 1)
                loc = [round(l["low"] + (l["high"] - l["low"]) * lv * f, 1) for f in (1.0, 0.6)[:p["lesions"]]]
                if len(loc) == 2 and p.get("tied"):
                    loc[1] = loc[0]
                elif len(loc) == 2 and loc[1] >= loc[0]:              # lesion 2 is the less severe one
                    loc[1] = round(loc[0] - 0.1, 1)
                severity[key] = (glob, loc, 2 * level - 0.3 + float(rng.normal(0, 0.3)))
        return severity[key]

    def visits_of(p, st, file):
        table = st.get("visits", {}).get(file, {})
        labels = list(table)
        if not labels:
            return labels, []
        if p["group"] == "healthy":
            return labels, [st.get("healthy_visit", {}).get(file, labels[0])]
        return labels, [x for x in labels if rng.uniform() < table[x]]

    def composition(share, effect, infl):
        w = np.array(share, float) * np.exp([effect.get(g, 0) * infl for g in genera_of[share_key[0]]])
        return rng.dirichlet(w / w.sum() * 30 + 0.05)

    sm, gm = spec.get("skin_microbiome", {}), spec.get("gut_microbiome", {})
    genera_of = {"skin": sm.get("genera", []), "gut": gm.get("genera", [])}
    share_key = ["skin"]

    def reads(m, p):
        lo, hi = m["reads"]["low"], m["reads"]["high"]
        return rng.multinomial(int(rng.uniform(lo, hi)), p)

    for study, st in spec["studies"].items():
        diag = lambda p: p["stage"] or p["group"]
        # ---- skin and gut microbiome: NGID metadata workbook + Biotaviz file per compartment
        for comp, file in (("skin", "skin_microbiome"), ("gut", "gut_microbiome")):
            if file not in st.get("visits", {}):
                continue
            ngid, cols = [], {}
            m = sm if comp == "skin" else gm
            share_key[0] = comp
            for p in people[study]:
                labels, sampled = visits_of(p, st, file)
                for v in sampled:
                    canon = _canonical(study, labels, v)
                    glob, loc, infl = scores(p, st, canon)
                    if comp == "gut":
                        sites = [("faeces", "", None)]
                    elif p["group"] == "healthy":
                        sites = [("skin swab", "healthy", None)]
                    else:
                        sites = []
                        for s in st.get("skin_sites", []) + (["nostril"] if p["dual"] and study == "1947"
                                                             and "nostril" not in st.get("skin_sites", []) else []):
                            if s == "lesional":
                                sites += [("skin swab", f"L{i + 1}", loc[i]) for i in range(p["lesions"])]
                            elif s == "non-lesional":
                                sites.append(("skin swab", "NL", None))
                            else:
                                sites.append(("nostril swab", "RNOS", None))
                    for source, lesion, local in sites:
                        sid = ds_id()
                        if comp == "gut":
                            x = composition(m["share"], GUT_EFFECT, infl)
                        else:
                            site = {"NL": "non-lesional", "RNOS": "nostril", "healthy": "non-lesional"}.get(lesion,
                                                                                                         "lesional")
                            f = 1.0 if site == "lesional" else 0.2
                            x = composition(m["share"].get(site, m["share"]["non-lesional"]), SKIN_EFFECT, infl * f)
                        cols[sid] = reads(m, x)
                        ngid.append({"sample_identifier": f"{NGID_PREFIX[study]}_{hexcode() if study == '2230' else sid}",
                                     "sequencing_id": sid if study == "2230" else "",
                                     "observation_unit_identifier": p["ou"], "sample_source": source,
                                     "lesion_site": lesion, "visit": v, "diagnosis": diag(p),
                                     "lesion_type": "healthy" if p["group"] == "healthy" else "",
                                     "global_severity": glob, "local_severity": "" if local is None else local})
            if comp == "skin" and study == "2230" and quirks.get("hex_barcode_rows"):
                for p in people[study][:2]:                          # failed swabs: no sequencing id, no data
                    ngid.append({"sample_identifier": f"1393_{hexcode()}", "sequencing_id": "",
                                 "observation_unit_identifier": p["ou"], "sample_source": "skin swab",
                                 "lesion_site": "NL", "visit": list(st["visits"][file])[0], "diagnosis": diag(p),
                                 "lesion_type": "", "global_severity": "", "local_severity": ""})
            if comp == "skin" and study == "1947" and quirks.get("skin_row_without_lesion_status"):
                nl = [r for r in ngid if r["lesion_site"] == "NL"]    # a patient who has other samples too
                if nl:
                    nl[-1]["lesion_site"] = ""
            meta_path = os.path.join(folder(study, "metadata"), f"CHDR{study}_{comp}_NGID_V1.xlsx")
            with pd.ExcelWriter(meta_path) as xw:
                pd.DataFrame({"Investigation": ["synthetic demo data"]}).to_excel(xw, sheet_name="Investigation", index=False)
                pd.DataFrame(ngid).to_excel(xw, sheet_name="Sample - NGID", index=False)
            _write_biotaviz(os.path.join(folder(study, "processed", "microbiome"),
                                         f"CHDR{study}_{comp}_biotaviz_V1.xlsx"), cols, genera_of[comp],
                            quirk_empty_column=quirks.get("empty_header_cell", False) and comp == "skin"
                            and study == "2230")
        # ---- ceramides: one long table + its metadata file
        cer = spec.get("ceramides", {})
        if "ceramides" in st.get("visits", {}) and cer:
            names = [(c, n) for c in cer["classes"] for n in cer["carbons"]] + \
                    [(c, n) for c in cer.get("eo_classes", []) for n in cer.get("eo_carbons", [])]
            data, meta = [], []
            for p in people[study]:
                labels, sampled = visits_of(p, st, "ceramides")
                for v in sampled:
                    glob, loc, infl = scores(p, st, _canonical(study, labels, v))
                    locs = ([("healthy", "healthy", None)] if p["group"] == "healthy" else
                            [("L" if i == 0 else "L2", "lesional", loc[i]) for i in range(p["lesions"])]
                            + [("NL", "non-lesional", None)])
                    for code, status, local in locs:
                        meta.append({"sample_id": f"CER-{study}-{p['number']}-{v}-{code}", "study": study,
                                     "subject": p["number"], "group": p["group"], "stage": p["stage"], "site": "skin",
                                     "lesion_status": status, "timepoint": v, "global_severity": glob,
                                     "local_severity": "" if local is None else local})
                        for c, n in names:
                            eo = c.startswith("EO")
                            base = 40 * np.exp(-((n - (68 if eo else 44)) / 4.5) ** 2) + 0.5
                            tilt = np.exp(-0.10 * infl * (n - 42)) if (status == "lesional" and not eo) else 1.0
                            val = base * tilt * rng.lognormal(0, 0.25)
                            u = rng.uniform()
                            val = "" if u < cer.get("missing", 0) else 0.0 if u < cer.get("missing", 0) + \
                                cer.get("zero", 0) else round(float(val), 3)
                            data.append({"study": f"CHDR{study}", "subject": p["number"], "timepoint_code": v,
                                         "location": code, "ceramide": f"{c}_C{n}", "value": val})
            pd.DataFrame(meta).to_csv(os.path.join(folder(study, "metadata"),
                                                   f"CHDR{study}_ceramides_metadata_V1.csv"), index=False)
            pd.DataFrame(data).to_csv(os.path.join(folder(study, "processed", "ceramides"),
                                                   f"CHDR{study}_ceramides_V1.csv"), index=False)
        # ---- energy metabolism: blister and plasma files + their metadata files
        en = spec.get("energy", {})
        if "energy" in st.get("visits", {}) and en:
            files = {"blister": ([], []), "plasma": ([], [])}
            for p in people[study]:
                labels, sampled = visits_of(p, st, "energy")
                initials = "".join(rng.choice(list("ABCDEFGHJKLMNPRSTVWXYZ"), 2))
                for v in sampled:
                    glob, loc, infl = scores(p, st, _canonical(study, labels, v))
                    sources = ([("blister", "blister", 1.0)] if p["group"] == "healthy" else
                               [("blister", "blister perilesional", 1.0), ("blister", "blister non-lesional", 0.3)])
                    for specimen, source, k_eff in sources + [("plasma", "plasma", 0.3)]:
                        sid = f"TES0000_{next(lcab):04d}_A"
                        row = {"LCAB_ID": sid, "Subj_ID": f"{p['number']}_{initials}", "Sampling_time": v}
                        for mname, level in en["level"].items():
                            val = level * np.exp(ENERGY_EFFECT.get(mname, 0) * k_eff * infl) * \
                                  rng.lognormal(0, en.get("spread", 0.2))
                            row[mname] = "" if rng.uniform() < en.get("missing", 0) else \
                                f"{val:.3f}".replace(".", ",")
                        files[specimen][0].append(row)
                        files[specimen][1].append({"sample_id": sid, "study": study, "subject": p["number"],
                                                   "group": p["group"], "stage": p["stage"], "site": specimen,
                                                   "sample_source": source, "timepoint": v,
                                                   "global_severity": glob})
            for specimen, (rows, meta) in files.items():
                if not rows:
                    continue
                pd.DataFrame(rows).to_csv(os.path.join(folder(study, "processed", "energy"),
                                                       f"CHDR{study}_{specimen}_energy_V1.txt"), sep="\t", index=False)
                pd.DataFrame(meta).to_csv(os.path.join(folder(study, "metadata"),
                                                       f"CHDR{study}_{specimen}_metadata_V1.csv"), index=False)
    return out


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if "--drive" in sys.argv:
        print("Demo data drive written to", make_demo_drive(args[0] if args else "demo_drive"))
    else:
        main(args[0] if args else "demo_data")
