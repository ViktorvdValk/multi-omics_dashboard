#!/usr/bin/env python3
"""
fair_isa.py -- an optional FAIR copy of a NEW dataset in ISA-Tab, made only on request (intake/FAIR.md).

The dashboard does not use this copy: it keeps reading the data where and as it is. The copy is written OUTSIDE the
repository (default: output/<user>/isa/<name>/ next to the repository folder); the raw files are only read.

    python fair_isa.py --mapping intake/<name>/isa.toml --study 1806 \\
        --data <data file> [--data-sheet NAME] --metadata <metadata file> [--metadata-sheet NAME] [--out <folder>]
    python fair_isa.py --check intake/<name>/isa.toml

The mapping file (filled in by hermes, it may be committed: it holds column names and labels only) says which column
is which, and which label means which ontology term (names from vocabulary.toml). The tool writes

    i_investigation.txt                 the investigation, one study, its assay and protocols (ISA-Tab 1.0)
    s_<study>.txt                       one row per sample: subject (source), disease, organism part, lesion status,
                                        timepoint (factor), severity scores
    a_<study>_<name>.txt                one row per sample: the assay and the data file
    data/<name>.tsv                     the values, long: Sample Name, Feature, Value (decimal point), Note (a cell
                                        that is not a number, as written)
    PROVENANCE.tsv, README.md           source files with their SHA-256, counts, tool and mapping

and checks the copy against the source (every value equal) before it finishes.
"""
from __future__ import annotations

import argparse
import datetime as _dt
import getpass
import hashlib
import os
import re
import sys
import tomllib
from pathlib import Path

import numpy as np
import pandas as pd

import guards as G
import study_config as SC

REPO = Path(__file__).resolve().parent
VOCABULARY = REPO / "vocabulary.toml"
LAYOUTS = ("samples_x_features", "features_x_samples", "long")
MAPPING_SCHEMA = {
    "format": None,
    "investigation": {"identifier", "title", "description"},
    "study": {"title", "description"},
    "data": {"layout", "sample_column", "feature_column", "value_column", "skip_columns", "decimal", "unit"},
    "metadata": {"sample_column", "subject_column", "timepoint_column", "site_column", "group_column",
                 "stage_column", "global_severity_column", "local_severity_column"},
    "sites": None,          # label -> {organism_part, lesion_status, material}
    "groups": None,         # label -> disease term name (or "healthy")
    "assay": {"measurement", "technology", "platform", "collection", "measurement_protocol"},
}


# =============================================================== mapping and vocabulary
def load_toml(path) -> dict:
    with open(path, "rb") as fh:
        return tomllib.load(fh)


def vocabulary() -> dict:
    return load_toml(VOCABULARY)


def check_mapping(m: dict, text: str = "") -> list:
    """Every way a mapping file breaks its rules: unknown fields, a missing column, a layout that does not exist,
    and (whole text) anything shaped like an id, a date, a file name or a path."""
    problems = G.text_problems(text) if text else []
    for k, v in m.items():
        if k not in MAPPING_SCHEMA:
            problems.append(f"unknown table {k!r}")
        elif isinstance(MAPPING_SCHEMA[k], set):
            for f in set(v) - MAPPING_SCHEMA[k]:
                problems.append(f"{k}: unknown field {f!r}")
    d = m.get("data", {})
    if d.get("layout") not in LAYOUTS:
        problems.append(f"data.layout must be one of {list(LAYOUTS)}")
    need = {"samples_x_features": ["sample_column"], "features_x_samples": ["feature_column"],
            "long": ["sample_column", "feature_column", "value_column"]}.get(d.get("layout"), [])
    for f in need:
        if not d.get(f):
            problems.append(f"data.{f} is needed for this layout")
    if not m.get("metadata", {}).get("sample_column"):
        problems.append("metadata.sample_column is needed")
    for label, s in m.get("sites", {}).items():
        if not _label_ok(label):
            problems.append("sites: a label is not a plain name or short code")
        for f in set(s) - {"organism_part", "lesion_status", "material"}:
            problems.append(f"sites: unknown field {f!r}")
    for label in m.get("groups", {}):
        if not _label_ok(label):
            problems.append("groups: a label is not a plain name or short code")
    terms = vocabulary().get("terms", {})
    named = [m.get("assay", {}).get(k, "") for k in ("measurement", "technology")]
    named += [s.get("organism_part", "") for s in m.get("sites", {}).values()]
    named += [g for g in m.get("groups", {}).values() if g.lower() not in ("healthy", "healthy volunteer")]
    for name in sorted({n for n in named if n and n not in terms}):
        problems.append(f"term {name!r} is not in vocabulary.toml (ask Claude to add it, with its checked accession)")
    return problems


def _label_ok(label) -> bool:
    """A site or group label as written in the metadata: a name or a short code (letters first, '_' allowed, no run
    of 4 digits, no file name or path)."""
    return isinstance(label, str) and bool(re.fullmatch(r"[A-Za-z][A-Za-z0-9 _.+\-]{0,40}", label)) \
        and not re.search(r"\d{4,}|[\\/:]|\.(?:xlsx?|csv|tsv|txt)$", label, re.I)


def check_mapping_file(path) -> list:
    text = Path(path).read_text(encoding="utf-8")
    try:
        m = tomllib.loads(text)
    except tomllib.TOMLDecodeError as exc:
        return [f"is not valid TOML ({exc})"]
    return check_mapping(m, text)


# =============================================================== reading the source
def _read(path, sheet=None) -> pd.DataFrame:
    import discovery as D
    df = D.read_full(str(path), sheet)
    keep = [c for c in df.columns if str(c).strip() and not str(c).startswith("Unnamed:")]   # empty header cells
    return df[keep]


def _text(s: pd.Series) -> pd.Series:
    """Cells as stripped text, '' for an empty cell (the same in pandas 2 and 3)."""
    return s.map(lambda x: "" if pd.isna(x) else str(x).strip()).astype(object)


def _number(s: pd.Series, decimal: str) -> pd.Series:
    t = _text(s)
    if decimal == "comma":
        t = t.str.replace(".", "", regex=False).str.replace(",", ".", regex=False)
    return pd.to_numeric(t.where(~t.isin(["", "nan", "NaN", "None"])), errors="coerce")


def tidy_values(df: pd.DataFrame, d: dict) -> pd.DataFrame:
    """The data file as a long table: Sample Name, Feature, Value (number or empty), Raw (the cell as written)."""
    layout, skip = d["layout"], set(d.get("skip_columns", []))
    if layout == "samples_x_features":
        feats = [c for c in df.columns if c != d["sample_column"] and c not in skip]
        long = df.melt(id_vars=[d["sample_column"]], value_vars=feats, var_name="Feature", value_name="Raw")
        long = long.rename(columns={d["sample_column"]: "Sample Name"})
    elif layout == "features_x_samples":
        samples = [c for c in df.columns if c != d["feature_column"] and c not in skip]
        long = df.melt(id_vars=[d["feature_column"]], value_vars=samples, var_name="Sample Name", value_name="Raw")
        long = long.rename(columns={d["feature_column"]: "Feature"})
    else:
        long = df.rename(columns={d["sample_column"]: "Sample Name", d["feature_column"]: "Feature",
                                  d["value_column"]: "Raw"})[["Sample Name", "Feature", "Raw"]]
    long["Sample Name"] = _text(long["Sample Name"])
    long["Feature"] = _text(long["Feature"])
    long["Raw"] = _text(long["Raw"])
    long["Value"] = _number(long["Raw"], d.get("decimal", "point"))
    return long[long["Sample Name"].ne("")].reset_index(drop=True)


# =============================================================== ISA-Tab writing
def _cell(v) -> str:
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return ""
    s = str(v)
    return '"' + s.replace('"', "'") + '"' if any(ch in s for ch in "\t\n\"") else s


def _term(name, vocab) -> tuple[str, str, str]:
    """(term, source, accession) of a term name; plain text when the name is not in vocabulary.toml."""
    t = vocab.get("terms", {}).get(name)
    return (name, t["source"], t["accession"]) if t else (name or "", "", "")


def _write_rows(path: Path, header: list, rows: list):
    with open(path, "w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(_cell(x) for x in r) + "\n")


def timepoint_names(labels, study) -> dict:
    """The study's own timepoint labels -> the dashboard's timepoints, as the dashboard does it: studies.toml when it
    covers every label, else the proposal of Data setup (earliest = baseline, latest = follow-up, between = mid)."""
    import datasets as DS
    found = sorted({"" if pd.isna(x) else str(x).strip() for x in labels})
    fixed = {l: DS._override_timepoint(study, l) for l in found}
    if found and all(fixed.values()):
        return fixed
    key = {l: l or DS.NO_LABEL for l in found}
    guess = DS._guess(list(key.values()))
    return {l: guess[key[l]] for l in found}


def study_rows(samples: list, meta: pd.DataFrame, m: dict, study: str, vocab: dict) -> tuple[list, list, dict]:
    """(header, rows, counts) of the study file: one row per sample of the data file."""
    mm, sites, groups = m.get("metadata", {}), m.get("sites", {}), m.get("groups", {})
    by_id = meta.set_index(_text(meta[mm["sample_column"]])) if len(meta) else meta
    by_id = by_id[~by_id.index.duplicated()] if len(meta) else by_id

    def col(r, k):
        v = r.get(mm.get(k, ""), "") if mm.get(k) else ""
        return "" if pd.isna(v) else str(v).strip()
    header = ["Source Name", "Characteristics[organism]", "Term Source REF", "Term Accession Number",
              "Characteristics[disease]", "Term Source REF", "Term Accession Number", "Characteristics[disease stage]",
              "Protocol REF", "Sample Name", "Characteristics[organism part]", "Term Source REF",
              "Term Accession Number", "Characteristics[lesion status]", "Characteristics[material]",
              "Characteristics[global severity]", "Characteristics[local severity]",
              "Factor Value[timepoint]", "Comment[timepoint label]", "Comment[matched to metadata]"]
    organism = _term("Homo sapiens", vocab)
    rows, counts = [], {"samples": 0, "matched": 0, "group not mapped": 0}
    timepoints = timepoint_names(meta[mm["timepoint_column"]] if mm.get("timepoint_column") and len(meta) else [],
                                 study)
    for s in samples:
        r = by_id.loc[s].to_dict() if len(meta) and s in by_id.index else {}
        matched = bool(r)
        group = col(r, "group_column")
        disease_name = groups.get(group, group)
        disease = ("healthy volunteer", "", "") if disease_name.lower() in ("healthy", "healthy volunteer") \
            else _term(disease_name, vocab)
        site = sites.get(col(r, "site_column"), {})
        part = _term(site.get("organism_part", ""), vocab)
        label = col(r, "timepoint_column")
        tp = timepoints.get(label, "") if matched and mm.get("timepoint_column") else ""
        counts["samples"] += 1
        counts["matched"] += matched
        counts["group not mapped"] += bool(group) and group not in groups
        subject = col(r, "subject_column") or f"unknown source of {s}"
        rows.append([subject, *organism, *disease, col(r, "stage_column"), "sample collection", s, *part,
                     site.get("lesion_status", ""), site.get("material", ""), col(r, "global_severity_column"),
                     col(r, "local_severity_column"), tp, label, "yes" if matched else "no"])
    return header, rows, counts


def investigation_text(m: dict, card: dict, study: str, study_file: str, assay_file: str, vocab: dict) -> str:
    inv, st, a = m.get("investigation", {}), m.get("study", {}), m.get("assay", {})
    ds = card.get("dataset", {})
    sources = vocab.get("sources", {})
    meas, tech = _term(a.get("measurement", ""), vocab), _term(a.get("technology", ""), vocab)
    t = lambda *xs: "\t".join(_cell(x) for x in xs)
    today = _dt.date.today().isoformat()
    lines = [
        "ONTOLOGY SOURCE REFERENCE",
        t("Term Source Name", *sources),
        t("Term Source File", *[v.get("file", "") for v in sources.values()]),
        t("Term Source Version", *["" for _ in sources]),
        t("Term Source Description", *[v.get("name", "") for v in sources.values()]),
        "INVESTIGATION",
        t("Investigation Identifier", inv.get("identifier", "")),
        t("Investigation Title", inv.get("title", "")),
        t("Investigation Description", inv.get("description", "")),
        t("Investigation Submission Date", today),
        t("Investigation Public Release Date", ""),
        "INVESTIGATION PUBLICATIONS",
        *[t(x) for x in ("Investigation PubMed ID", "Investigation Publication DOI",
                         "Investigation Publication Author List", "Investigation Publication Title",
                         "Investigation Publication Status", "Investigation Publication Status Term Accession Number",
                         "Investigation Publication Status Term Source REF")],
        "INVESTIGATION CONTACTS",
        *[t(x) for x in ("Investigation Person Last Name", "Investigation Person First Name",
                         "Investigation Person Mid Initials", "Investigation Person Email", "Investigation Person Phone",
                         "Investigation Person Fax", "Investigation Person Address", "Investigation Person Affiliation",
                         "Investigation Person Roles", "Investigation Person Roles Term Accession Number",
                         "Investigation Person Roles Term Source REF")],
        "STUDY",
        t("Study Identifier", f"CHDR{study}"),
        t("Study Title", st.get("title") or SC.config().get("studies", {}).get(study, {}).get("name", "")),
        t("Study Description", st.get("description") or ds.get("description", "")),
        t("Study Submission Date", today),
        t("Study Public Release Date", ""),
        t("Study File Name", study_file),
        "STUDY DESIGN DESCRIPTORS",
        *[t(x) for x in ("Study Design Type", "Study Design Type Term Accession Number",
                         "Study Design Type Term Source REF")],
        "STUDY PUBLICATIONS",
        *[t(x) for x in ("Study PubMed ID", "Study Publication DOI", "Study Publication Author List",
                         "Study Publication Title", "Study Publication Status",
                         "Study Publication Status Term Accession Number", "Study Publication Status Term Source REF")],
        "STUDY FACTORS",
        t("Study Factor Name", "timepoint"),
        t("Study Factor Type", "timepoint"),
        t("Study Factor Type Term Accession Number", ""),
        t("Study Factor Type Term Source REF", ""),
        "STUDY ASSAYS",
        t("Study Assay Measurement Type", meas[0]),
        t("Study Assay Measurement Type Term Accession Number", meas[2]),
        t("Study Assay Measurement Type Term Source REF", meas[1]),
        t("Study Assay Technology Type", tech[0]),
        t("Study Assay Technology Type Term Accession Number", tech[2]),
        t("Study Assay Technology Type Term Source REF", tech[1]),
        t("Study Assay Technology Platform", a.get("platform", "")),
        t("Study Assay File Name", assay_file),
        "STUDY PROTOCOLS",
        t("Study Protocol Name", "sample collection", a.get("measurement_protocol") or "measurement"),
        t("Study Protocol Type", "sample collection", tech[0]),
        t("Study Protocol Type Term Accession Number", "", tech[2]),
        t("Study Protocol Type Term Source REF", "", tech[1]),
        t("Study Protocol Description", a.get("collection", ""), ""),
        *[t(x, "", "") for x in ("Study Protocol URI", "Study Protocol Version", "Study Protocol Parameters Name",
                                 "Study Protocol Parameters Term Accession Number",
                                 "Study Protocol Parameters Term Source REF", "Study Protocol Components Name",
                                 "Study Protocol Components Type", "Study Protocol Components Type Term Accession Number",
                                 "Study Protocol Components Type Term Source REF")],
        "STUDY CONTACTS",
        *[t(x) for x in ("Study Person Last Name", "Study Person First Name", "Study Person Mid Initials",
                         "Study Person Email", "Study Person Phone", "Study Person Fax", "Study Person Address",
                         "Study Person Affiliation", "Study Person Roles", "Study Person Roles Term Accession Number",
                         "Study Person Roles Term Source REF")],
    ]
    return "\n".join(lines) + "\n"


def _sha256(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def default_out(name: str) -> Path:
    user = os.environ.get("USERNAME") or os.environ.get("USER") or getpass.getuser()
    return REPO.parent / "output" / user / "isa" / name


def make_isa(mapping_path, data_path, metadata_path, study, out=None, data_sheet=None, metadata_sheet=None,
             card_path=None) -> dict:
    """Write the ISA-Tab copy; returns a summary (counts, files). Raises on a broken mapping, an output folder inside
    the repository, or a copy that differs from the source."""
    m = load_toml(mapping_path)
    problems = check_mapping_file(mapping_path)
    if problems:
        raise ValueError("the mapping file breaks its rules: " + "; ".join(problems))
    card = load_toml(card_path) if card_path else {}
    name = re.sub(r"[^a-z0-9]+", "_", (card.get("dataset", {}).get("name") or Path(mapping_path).parent.name).lower())
    out = Path(out) if out else default_out(name)
    where = out.resolve()
    if where == REPO or REPO in where.parents:
        raise ValueError("the FAIR copy is written outside the repository (the data must never be committed)")
    for src in (data_path, metadata_path):
        folder = Path(src).resolve().parent if src else None
        if folder and (where == folder or folder in where.parents):
            raise ValueError("the FAIR copy is not written next to the source files (the drive stays as it is)")
    vocab = vocabulary()
    data = _read(data_path, data_sheet)
    values = tidy_values(data, m["data"])
    meta = _read(metadata_path, metadata_sheet) if metadata_path else pd.DataFrame()
    samples = list(dict.fromkeys(values["Sample Name"]))
    (out / "data").mkdir(parents=True, exist_ok=True)
    study_file, assay_file, data_file = f"s_{study}.txt", f"a_{study}_{name}.txt", f"data/{name}.tsv"
    header, rows, counts = study_rows(samples, meta, m, str(study), vocab)
    _write_rows(out / study_file, header, rows)
    a = m.get("assay", {})
    _write_rows(out / assay_file, ["Sample Name", "Protocol REF", "Assay Name", "Derived Data File", "Comment[unit]"],
                [[s, a.get("measurement_protocol") or "measurement", f"{s} {name}", data_file,
                  m["data"].get("unit", "")] for s in samples])
    tidy = values[["Sample Name", "Feature", "Value"]].copy()
    tidy["Value"] = tidy["Value"].map(lambda v: "" if pd.isna(v) else repr(float(v)))
    raw = values["Raw"]
    not_number = values["Value"].isna() & ~raw.isin(["", "nan", "NaN", "None"])
    tidy["Note"] = raw.where(not_number, "")          # a cell that is not a number (e.g. '<LOD') is kept as written
    tidy.to_csv(out / data_file, sep="\t", index=False)
    (out / "i_investigation.txt").write_text(
        investigation_text(m, card, str(study), study_file, assay_file, vocab), encoding="utf-8")
    # the copy must equal the source, value by value
    back = pd.read_csv(out / data_file, sep="\t", dtype={"Sample Name": str, "Feature": str})
    same = (len(back) == len(values)) and np.allclose(back["Value"].to_numpy(float), values["Value"].to_numpy(float),
                                                      equal_nan=True, rtol=0, atol=0)
    unparsed = int(not_number.sum())
    if not same:
        raise RuntimeError("the copy differs from the source; nothing should be used from " + str(out))
    prov = pd.DataFrame([
        {"file": "data", "source": str(data_path), "sha256": _sha256(data_path)},
        {"file": "metadata", "source": str(metadata_path or ""), "sha256": _sha256(metadata_path) if metadata_path else ""},
        {"file": "mapping", "source": str(mapping_path), "sha256": _sha256(mapping_path)},
        {"file": "vocabulary", "source": str(VOCABULARY), "sha256": _sha256(VOCABULARY)}])
    prov.to_csv(out / "PROVENANCE.tsv", sep="\t", index=False)
    summary = {"out": str(out), "samples": counts["samples"], "matched to metadata": counts["matched"],
               "group not in the mapping": counts["group not mapped"], "features": int(values["Feature"].nunique()),
               "values": int(len(values)), "cells not read as a number": unparsed}
    (out / "README.md").write_text(
        f"# FAIR copy (ISA-Tab) of {name}, study {study}\n\nMade by fair_isa.py on {_dt.date.today().isoformat()}. "
        "The dashboard does not read this copy. The source files are listed with their SHA-256 in PROVENANCE.tsv; "
        "every value of data/ equals the source.\n\n" + "\n".join(f"- {k}: {v}" for k, v in summary.items()) + "\n",
        encoding="utf-8")
    return summary


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", help="check a mapping file and stop")
    ap.add_argument("--mapping")
    ap.add_argument("--card")
    ap.add_argument("--study")
    ap.add_argument("--data")
    ap.add_argument("--data-sheet")
    ap.add_argument("--metadata")
    ap.add_argument("--metadata-sheet")
    ap.add_argument("--out")
    a = ap.parse_args(argv)
    if a.check:
        found = check_mapping_file(a.check)
        print("\n".join(found) if found else f"{Path(a.check).name}: no problems")
        return 1 if found else 0
    if not (a.mapping and a.data and a.study):
        ap.print_help()
        return 2
    card = a.card or (Path(a.mapping).parent / "card.toml" if (Path(a.mapping).parent / "card.toml").exists() else None)
    summary = make_isa(a.mapping, a.data, a.metadata, a.study, a.out, a.data_sheet, a.metadata_sheet, card)
    for k, v in summary.items():
        print(f"{k}: {v}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
