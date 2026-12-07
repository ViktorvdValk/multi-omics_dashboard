#!/usr/bin/env python3
"""
study_config.py -- the rules per study and per disease, read from studies.toml.

    timepoint_overrides()   {(study, label): canonical timepoint}
    id_prefixes()           {study: (prefix, ...)}; the first prefix is the study number
    studies()               the study numbers, sorted
    study_diseases(study)   the diseases of a study's patients (besides healthy volunteers)
    disease_labels()        {disease: (label, ...)}: group / diagnosis labels that mean the disease
    disease_stages(d)       the diagnosis labels that are a stage of disease d
    disease_of(group)       the disease of a group label, or None
    scores(d)               (global score name, local score name)
    manual_emu_folders()    {study: [folder, ...]} for manual loading
    manual_energy_study()   the study of an energy file without a study column (manual loading)
    check(cfg) / check_file()   every way studies.toml breaks its rules

    python study_config.py      check studies.toml

Set MULTIOMICS_STUDIES to read another file (e.g. a copy with a new study, before it is committed).
"""
from __future__ import annotations

import functools
import os
import sys
import tomllib
from pathlib import Path

import guards as G

FILE = Path(__file__).resolve().with_name("studies.toml")
CANONICAL = ("screening", "baseline", "mid", "mid2", "follow-up", "follow-up2")   # skin_engine.TIMEPOINT_ORDER
STUDY_KEYS = {"name", "diseases", "id_prefixes", "timepoints", "manual", "observational"}
DISEASE_KEYS = {"labels", "stages", "stage_order", "global_score", "local_score", "response", "related"}
RESPONSE_KEYS = {"score", "rule", "responder", "partial", "complete", "name"}
RESPONSE_RULES = ("reduction", "at_most")


def path() -> Path:
    return Path(os.environ.get("MULTIOMICS_STUDIES") or FILE)


@functools.lru_cache(maxsize=4)
def _load(p: str) -> dict:
    with open(p, "rb") as fh:
        return tomllib.load(fh)


def config() -> dict:
    return _load(str(path()))


def reload():
    _load.cache_clear()


# =============================================================== accessors
def studies() -> list:
    return sorted(config().get("studies", {}))


def timepoint_overrides() -> dict:
    return {(str(s), str(label).strip()): tp for s, st in config().get("studies", {}).items()
            for label, tp in st.get("timepoints", {}).items()}


def stage_rank(disease) -> dict:
    """{stage label (lower case): level} from [diseases.X].stage_order (0 = mildest); {} without an order."""
    order = config().get("diseases", {}).get(str(disease), {}).get("stage_order", [])
    return {str(label).strip().lower(): level for level, labels in enumerate(order) for label in labels}


def stage_ranks() -> dict:
    """{stage label: level} of every disease with a stage order (a label belongs to one disease)."""
    out = {}
    for d in config().get("diseases", {}):
        out.update(stage_rank(d))
    return out


def observational(study) -> bool:
    """A study without a study treatment: a change of score over time is the natural course, not a response."""
    return bool(config().get("studies", {}).get(str(study), {}).get("observational", False))


def id_prefixes() -> dict:
    return {str(s): tuple(str(p) for p in st.get("id_prefixes", [s])) for s, st in config().get("studies", {}).items()}


def study_diseases(study) -> list:
    return list(config().get("studies", {}).get(str(study), {}).get("diseases", []))


def disease_labels() -> dict:
    return {d: tuple(str(x).lower() for x in v.get("labels", [])) for d, v in config().get("diseases", {}).items()}


def disease_stages(disease) -> tuple:
    return tuple(str(x).lower() for x in config().get("diseases", {}).get(disease, {}).get("stages", []))


def disease_of(group) -> str | None:
    g = str(group).strip().lower()
    return next((d for d, labels in disease_labels().items() if g in labels or g == d.lower()), None)


def response_rule(disease) -> dict:
    """The response definition of a disease ({} when it has none): score, rule, responder, partial, complete, name."""
    return dict(config().get("diseases", {}).get(disease, {}).get("response", {}))


def related(disease) -> tuple:
    """Diseases whose findings are shown for a modality without findings of this disease (literature)."""
    return tuple(config().get("diseases", {}).get(disease, {}).get("related", []))


def diseases() -> list:
    return list(config().get("diseases", {}))


def scores(disease) -> tuple:
    d = config().get("diseases", {}).get(disease, {})
    return d.get("global_score", ""), d.get("local_score", "")


def manual_emu_folders() -> dict:
    return {s: list(st.get("manual", {}).get("emu_folders", [])) for s, st in config().get("studies", {}).items()
            if st.get("manual", {}).get("emu_folders")}


def manual_energy_study() -> str:
    hit = [s for s, st in config().get("studies", {}).items() if st.get("manual", {}).get("energy")]
    return hit[0] if hit else (studies()[0] if studies() else "")


# =============================================================== the rules of studies.toml
def check(cfg: dict) -> list:
    """Every way the configuration breaks its rules (empty list: none). Problems name the place, not the value."""
    problems = []
    if cfg.get("format") != 1:
        problems.append("format must be 1")
    unknown = set(cfg) - {"format", "diseases", "studies"}
    if unknown:
        problems.append(f"unknown top-level table(s): {sorted(unknown)}")
    diseases = cfg.get("diseases", {})
    for d, v in diseases.items():
        if G.label_problem(d):
            problems.append(f"diseases: a disease name {G.label_problem(d)}")
        for k in set(v) - DISEASE_KEYS:
            problems.append(f"diseases.{d}: unknown field {k!r}")
        for k in ("labels", "stages"):
            if not isinstance(v.get(k, []), list) or any(not isinstance(x, str) or "_" in x for x in v.get(k, [])):
                problems.append(f"diseases.{d}.{k} must be a list of labels without '_'")
        resp = v.get("response", {})
        if resp:
            for k in set(resp) - RESPONSE_KEYS:
                problems.append(f"diseases.{d}.response: unknown field {k!r}")
            if resp.get("rule") not in RESPONSE_RULES:
                problems.append(f"diseases.{d}.response.rule must be one of {list(RESPONSE_RULES)}")
            for k in ("responder", "partial", "complete"):
                if k in resp and not isinstance(resp[k], (int, float)):
                    problems.append(f"diseases.{d}.response.{k} must be a number")
            if resp.get("rule") == "reduction":
                if not 0 < resp.get("responder", 0) <= 1:
                    problems.append(f"diseases.{d}.response.responder is a share of baseline (0 to 1)")
                if "partial" in resp and not 0 < resp["partial"] < resp.get("responder", 1):
                    problems.append(f"diseases.{d}.response.partial is a share below responder")
        order = v.get("stage_order", [])
        if not (isinstance(order, list) and all(isinstance(x, list) and all(isinstance(y, str) for y in x)
                                                 for x in order)):
            problems.append(f"diseases.{d}.stage_order is a list of lists of labels (one list per level)")
        else:
            flat = [y.strip().lower() for x in order for y in x]
            if len(flat) != len(set(flat)):
                problems.append(f"diseases.{d}.stage_order: a label is on more than one level")
        if not isinstance(v.get("related", []), list):
            problems.append(f"diseases.{d}.related must be a list")
    seen_prefix = {}
    for s, st in cfg.get("studies", {}).items():
        where = f"studies.{s}"
        if not (len(s) == 4 and s.isdigit()):
            problems.append(f"{where}: a study key is the 4-digit study number")
        for k in set(st) - STUDY_KEYS:
            problems.append(f"{where}: unknown field {k!r}")
        for d in st.get("diseases", []):
            if d not in diseases:
                problems.append(f"{where}.diseases: {d!r} is not in [diseases]")
        if not isinstance(st.get("observational", False), bool):
            problems.append(f"{where}.observational must be true or false")
        prefixes = st.get("id_prefixes", [])
        if not prefixes or str(prefixes[0]) != s:
            problems.append(f"{where}.id_prefixes: the first prefix must be the study number")
        for p in prefixes:
            if not str(p).isalnum():
                problems.append(f"{where}.id_prefixes: a prefix holds letters and digits only")
            if str(p).upper() in seen_prefix and seen_prefix[str(p).upper()] != s:
                problems.append(f"{where}.id_prefixes: a prefix is also used by study {seen_prefix[str(p).upper()]}")
            seen_prefix[str(p).upper()] = s
        for i, (label, tp) in enumerate(st.get("timepoints", {}).items(), 1):
            if tp not in CANONICAL:
                problems.append(f"{where}.timepoints: item {i} maps to {tp!r}, not one of {list(CANONICAL)}")
            if G.label_problem(str(label)):
                problems.append(f"{where}.timepoints: the label of item {i} {G.label_problem(str(label))}")
        manual = st.get("manual", {})
        for k in set(manual) - {"emu_folders", "energy"}:
            problems.append(f"{where}.manual: unknown field {k!r}")
    return problems


def check_file(p=None) -> list:
    """check() plus the whole text, comments included, searched for ids, dates, file names and paths (the id
    prefixes themselves are allowed)."""
    text = Path(p or path()).read_text(encoding="utf-8")
    try:
        cfg = tomllib.loads(text)
    except tomllib.TOMLDecodeError as exc:
        return [f"is not valid TOML ({exc})"]
    allow = {str(x) for st in cfg.get("studies", {}).values() for x in st.get("id_prefixes", [])}
    return G.text_problems(text, allow=allow) + check(cfg)


if __name__ == "__main__":
    found = check_file(sys.argv[1] if len(sys.argv) > 1 else None)
    print("\n".join(found) if found else f"{path().name}: no problems")
    sys.exit(1 if found else 0)
