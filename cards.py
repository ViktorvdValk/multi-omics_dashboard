#!/usr/bin/env python3
"""
cards.py -- dataset cards: a description of a data file that may leave myDRE (intake/README.md).

A card says what a new (or changed) dataset looks like without holding any of it: file layout, columns and their
roles, labels in use, how many rows (rounded), shares of missing and zero values, the order of magnitude of the
values. Claude writes the analysis plan, literature, loader, demo data and pages from it.

    python cards.py draft <file> [--sheet NAME] [--role data|metadata] [more files ...]   > intake/<name>/card.toml
    python cards.py check intake/<name>/card.toml

draft reads the file(s) and writes a card with the fields it can fill (hermes completes the rest: name, modality,
kind, sample type, description, quirks). Column names that look like ids (e.g. one column per sample) are only
counted, with their shape (digits -> #, letters -> A / a). Values of id-like columns are never listed; labels are
listed only for timepoint, site and group columns. check() enforces this, and the rounding, on the finished card.
"""
from __future__ import annotations

import math
import re
import sys
import tomllib
from pathlib import Path

import numpy as np
import pandas as pd

import guards as G
import modalities as R

KINDS = ("shares", "concentrations", "counts", "measurements", "scores", "images")
ROLES = ("sample_id", "subject", "timepoint", "site", "group", "score", "feature", "value", "measurement", "sample",
         "metadata", "other")
FILE_ROLES = ("data", "metadata")
STATUS = ("draft", "complete")
# the role of a column from words in its name (lower case, '_' / '-' as spaces); first match wins
ROLE_WORDS = [
    ("subject", r"\b(subj|subject|patient|observation unit|participant)\b"),
    ("group", r"\b(group|diagnosis|cohort|arm|disease|stage|lesion type)\b"),
    ("site", r"\b(site|location|lesion|lesion status|lesion site|source|sample source|sample type|specimen type|"
             r"matrix|body)\b"),
    ("timepoint", r"\b(visit|time|timepoint|occ|occasion|day|week|sampling time|timepoint code)\b"),
    ("sample_id", r"\b(sample|lcab|sequencing|barcode|specimen|sample identifier)\b|^id$"),
    ("score", r"\b(severity|pasi|mswat|cails|score|scorad|easi)\b"),
    ("feature", r"\b(ceramide|metabolite|analyte|taxon|gene|protein|feature|compound|class)\b"),
    ("value", r"\b(value|concentration|conc|abundance|intensity|area|amount)\b"),
]
LIST_LABELS_FOR = ("timepoint", "site", "group")
COLUMN_NAME_OK = re.compile(r"^[A-Za-z%#][A-Za-z0-9 _.\-()%/#+]{0,40}$")
MAX_COLUMNS = 80                   # columns listed one by one; the rest are grouped by shape


# =============================================================== helpers
def round5(n) -> int:
    """Rounded to 5; 1 to 4 become 5 (as in demo_spec.toml), so a small number is never shown exactly."""
    r = int(5 * round(float(n) / 5))
    return 5 if 0 < float(n) and r == 0 else r


def share(x) -> float:
    return float(round(float(x), 2))


def shape(s: str) -> str:
    """'DS00NBD251' -> 'AA##AAA###': the form of a name without its letters and digits."""
    return re.sub(r"[a-z]", "a", re.sub(r"[A-Z]", "A", re.sub(r"\d", "#", str(s))))


def column_name_ok(name: str) -> bool:
    return bool(COLUMN_NAME_OK.match(str(name))) and not re.search(r"\d{4,}", str(name)) and \
        not G.text_problems(str(name))


def guess_role(name: str, numeric: bool) -> str:
    low = re.sub(r"[_\-]+", " ", str(name).strip().lower())
    for role, rx in ROLE_WORDS:
        if re.search(rx, low):
            return role
    return "measurement" if numeric else "other"


def _numbers(col: pd.Series) -> pd.Series:
    return pd.to_numeric(col.astype(str).str.strip().str.replace(",", ".", regex=False), errors="coerce")


def _magnitude(x: pd.Series) -> str:
    x = x[x.notna() & (x != 0)].abs()
    return "" if x.empty else f"1e{int(math.floor(math.log10(float(x.median()))))}"


# =============================================================== draft
def describe_column(name, col: pd.Series) -> dict:
    text = col.astype(str).str.strip()
    blank = col.isna() | text.isin(["", "nan", "NaN", "None"])
    filled = text[~blank]
    nums = _numbers(filled)
    numeric = len(filled) > 0 and nums.notna().mean() > 0.95
    out = {"name": str(name), "role": guess_role(name, numeric), "type": "number" if numeric else "text",
           "missing": share(blank.mean()) if len(col) else 0.0}
    if numeric:
        out["zeros"] = share((nums == 0).mean())
        out["magnitude"] = _magnitude(nums)
        out["integer"] = bool((nums.dropna() % 1 == 0).all())
        out["negative"] = bool((nums < 0).any())
    distinct = filled.unique()
    out["distinct"] = round5(len(distinct))
    if out["role"] in LIST_LABELS_FOR and 0 < len(distinct) <= 20:
        labels = sorted((str(v) for v in distinct), key=lambda v: [int(t) if t.isdigit() else t
                                                                   for t in re.split(r"(\d+)", v)])
        numeric_labels = all(re.fullmatch(r"-?\d+(\.\d+)?", v) for v in labels)
        if all(not G.label_problem(v) for v in labels) and (out["role"] == "timepoint" or not numeric_labels):
            out["labels"] = labels
    if out["role"] in ("sample_id", "subject") or (not numeric and "labels" not in out and len(distinct) > 20):
        shapes = filled.map(shape).value_counts()
        if len(shapes):
            out["shape"] = str(shapes.index[0])
    return out


def describe_file(path, sheet=None, role="data") -> dict:
    import discovery as D
    p = Path(path)
    df = D.read_full(str(p), sheet)
    parts = p.resolve().parts
    i = next((k for k, x in enumerate(parts) if re.match(r"(?i)^CHDR\d{4}", x)), None)
    study = re.match(r"(?i)^CHDR(\d{4})", parts[i]).group(1) if i is not None else ""
    location = "/".join(parts[i + 1:-1]) if i is not None else ""
    tree = any(df.iloc[:, k].astype(str).str.match(r"^\s*(no|phylum|class|order|family|genus|species) - ").any()
               for k in range(min(2, df.shape[1])))
    text_head = df.head(50).astype(str).apply(lambda c: c.str.contains(r"^\s*-?\d+,\d+\s*$", regex=True)).values
    out = {"role": role, "format": p.suffix.lower().lstrip("."), "location": location,
           "sheet": (sheet if sheet and column_name_ok(sheet) else ("sheet 1" if p.suffix.lower().startswith(".xls")
                                                                    else "")),
           "layout": "taxonomy tree (Biotaviz)" if tree else "",
           "rows": round5(len(df)), "decimal": "comma" if text_head.any() else "point",
           "columns": [], "column_groups": []}
    named = [c for c in df.columns if column_name_ok(c)]
    other = [c for c in df.columns if c not in named]
    for c in named[:MAX_COLUMNS]:
        out["columns"].append(describe_column(c, df[c]))
    groups = {}
    for c in other + named[MAX_COLUMNS:]:
        groups.setdefault(shape(c) if c in other else "(more named columns)", []).append(c)
    for sh, cols in groups.items():
        sub = df[cols]
        nums = sub.apply(_numbers)
        numeric = nums.notna().to_numpy().mean() > 0.95 if sub.size else False
        g = {"shape": sh, "count": round5(len(cols)), "role": "sample" if sh != "(more named columns)" else "feature",
             "type": "number" if numeric else "text"}
        if numeric:
            v = pd.Series(nums.to_numpy().ravel())
            g.update(zeros=share((v == 0).mean()), missing=share(v.isna().mean()), magnitude=_magnitude(v))
        out["column_groups"].append(g)
    if not out["layout"]:
        n_measure = sum(c["role"] == "measurement" for c in out["columns"]) + sum(
            g["count"] for g in out["column_groups"] if g["role"] == "feature")
        out["layout"] = "wide" if n_measure > 2 else "long" if any(c["role"] == "feature"
                                                                    for c in out["columns"]) else ""
    out["study"] = study
    return out


def draft(files) -> dict:
    """files: [(path, sheet or None, role)] -> a draft card (dict)."""
    described = [describe_file(p, s, r) for p, s, r in files]
    studies = sorted({f.pop("study") for f in described if f.get("study")})
    return {"format": 1,
            "dataset": {"name": "", "modality": "", "studies": studies, "kind": "", "sample_type": "",
                        "description": "", "status": "draft"},
            "files": described, "quirks": {"notes": []}}


# =============================================================== TOML out (the card's simple structure only)
def _value(v) -> str:
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, (int, np.integer)):
        return str(int(v))
    if isinstance(v, (float, np.floating)):
        return repr(float(v))
    if isinstance(v, list):
        return "[" + ", ".join(_value(x) for x in v) + "]"
    return '"' + str(v).replace("\\", "\\\\").replace('"', '\\"') + '"'


def to_toml(card: dict) -> str:
    lines = ["# Dataset card (intake/README.md). Fill in the empty fields, then: python cards.py check <this file>",
             f"format = {card.get('format', 1)}", "", "[dataset]"]
    hints = {"name": "a short name, e.g. blister proteomics", "modality": ", ".join(R.view_keys()) + " or a new one",
             "kind": " / ".join(KINDS), "sample_type": "e.g. suction blister fluid, tape strip, swab, stool, plasma",
             "description": "one or two sentences, in words", "status": "draft until complete"}
    for k, v in card["dataset"].items():
        lines.append(f"{k} = {_value(v)}" + (f"   # {hints[k]}" if k in hints else ""))
    for f in card.get("files", []):
        lines += ["", "[[files]]"]
        lines += [f"{k} = {_value(v)}" for k, v in f.items() if k not in ("columns", "column_groups")]
        for c in f.get("columns", []):
            lines += ["", "[[files.columns]]"] + [f"{k} = {_value(v)}" for k, v in c.items()]
        for g in f.get("column_groups", []):
            lines += ["", "[[files.column_groups]]"] + [f"{k} = {_value(v)}" for k, v in g.items()]
    lines += ["", "[quirks]", f"notes = {_value(card.get('quirks', {}).get('notes', []))}   # in words, no ids or values",
              ""]
    return "\n".join(lines)


# =============================================================== check
def check(card: dict) -> list:
    """Every way a card breaks its rules (empty list: none). A draft may have empty fill-in fields; a complete card
    may not. Problems name the place, not the value."""
    problems = []
    ds = card.get("dataset", {})
    complete = ds.get("status") == "complete"
    if ds.get("status") not in STATUS:
        problems.append(f"dataset.status must be one of {list(STATUS)}")
    for k in ("name", "modality", "kind", "sample_type", "description"):
        if complete and not ds.get(k):
            problems.append(f"dataset.{k} is empty (status is complete)")
    if ds.get("kind") and ds["kind"] not in KINDS:
        problems.append(f"dataset.kind must be one of {list(KINDS)}")
    for k in ("name", "modality"):
        if ds.get(k) and G.label_problem(ds[k]):
            problems.append(f"dataset.{k} {G.label_problem(ds[k])}")
    for s in ds.get("studies", []):
        if not re.fullmatch(r"\d{4}", str(s)):
            problems.append("dataset.studies: a study is its 4-digit number")
    if len(ds.get("description", "")) > 400:
        problems.append("dataset.description is longer than 400 characters")
    if not card.get("files"):
        problems.append("files: no file described")
    for i, f in enumerate(card.get("files", []), 1):
        where = f"files[{i}]"
        if f.get("role") not in FILE_ROLES:
            problems.append(f"{where}.role must be one of {list(FILE_ROLES)}")
        if f.get("rows", 0) % 5:
            problems.append(f"{where}.rows is not rounded to 5")
        for j, c in enumerate(f.get("columns", []), 1):
            cw = f"{where}.columns[{j}]"
            if not column_name_ok(c.get("name", "")):
                problems.append(f"{cw}.name looks like an id (count such columns in a column group, by shape)")
            if c.get("role") not in ROLES:
                problems.append(f"{cw}.role must be one of {list(ROLES)}")
            for k in ("missing", "zeros"):
                if k in c and (not isinstance(c[k], (int, float)) or not 0 <= c[k] <= 1 or round(c[k], 2) != c[k]):
                    problems.append(f"{cw}.{k} is not a share with at most 2 decimals")
            if c.get("distinct", 0) % 5:
                problems.append(f"{cw}.distinct is not rounded to 5")
            if "labels" in c:
                if c.get("role") not in LIST_LABELS_FOR:
                    problems.append(f"{cw}: labels are listed only for timepoint, site and group columns")
                elif any(G.label_problem(str(v)) for v in c["labels"]):
                    problems.append(f"{cw}.labels: a label is not a plain name or short code")
            if "shape" in c and re.search(r"[0-9B-Zb-z]", c["shape"].replace("a", "").replace("A", "")):
                problems.append(f"{cw}.shape holds letters or digits (digits -> #, letters -> A / a)")
        for j, g in enumerate(f.get("column_groups", []), 1):
            gw = f"{where}.column_groups[{j}]"
            if re.search(r"[0-9B-Zb-z]", str(g.get("shape", "")).replace("a", "").replace("A", "")) and \
                    g.get("shape") != "(more named columns)":
                problems.append(f"{gw}.shape holds letters or digits (digits -> #, letters -> A / a)")
            if g.get("count", 0) % 5:
                problems.append(f"{gw}.count is not rounded to 5")
    for n in card.get("quirks", {}).get("notes", []):
        if len(str(n)) > 300:
            problems.append("quirks.notes: a note is longer than 300 characters")
    return problems


def check_file(path) -> list:
    text = Path(path).read_text(encoding="utf-8")
    try:
        card = tomllib.loads(text)
    except tomllib.TOMLDecodeError as exc:
        return [f"is not valid TOML ({exc})"]
    return G.text_problems(text) + check(card)


# =============================================================== command line
def main(argv) -> int:
    if len(argv) >= 2 and argv[0] == "check":
        found = check_file(argv[1])
        print("\n".join(found) if found else f"{Path(argv[1]).name}: no problems")
        return 1 if found else 0
    if len(argv) >= 2 and argv[0] == "draft":
        files = []                                     # [path, sheet, role]; an option applies to the file before it
        it = iter(argv[1:])
        for a in it:
            if a in ("--sheet", "--role") and not files:
                print("give the file before its --sheet / --role")
                return 2
            if a == "--sheet":
                files[-1][1] = next(it)
            elif a == "--role":
                files[-1][2] = next(it)
            else:
                files.append([a, None, "data"])
        card = draft([tuple(f) for f in files])
        text = to_toml(card)
        found = G.text_problems(text) + check(card)
        sys.stdout.write(text)
        if found:
            print("\n".join(["", "# check: problems to fix before the card may leave myDRE:"] + [f"#   {p}" for p in found]))
        return 0
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
