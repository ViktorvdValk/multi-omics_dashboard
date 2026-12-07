#!/usr/bin/env python3
"""
intake.py -- what is new on the data drive, and the drafts that start its intake (intake/README.md).

New data comes onto the drive only: its data and metadata files are put in a study folder, as for the existing
studies (CHDR<study>_.../metadata/, CHDR<study>_.../processed/<modality>/). This tool reads the drive and finds

    a new study          a study folder whose number is not in studies.toml. It loads already (timepoints guessed,
                         disease from the group labels); the tool drafts its studies.toml block.
    a new modality       data files that no modality in modalities/ recognises. The tool drafts a dataset card per
                         study and modality folder, with the metadata file that holds the file's sample ids.

    hermes\\python.cmd intake.py [--drive Z:\\]              what is new (nothing is written)
    hermes\\python.cmd intake.py [--drive Z:\\] --write      also write the card drafts to intake\\<name>\\card.toml
                                                           (an existing card is never overwritten)

The drive is only read. What is printed names studies, modality folders and counts, never a file name, id or value,
so it can go into a task report. The studies.toml blocks and the cards pass the privacy guards.
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import pandas as pd

import cards
import discovery as D
import guards as G
import modalities as R
import study_config as SC

REPO = Path(__file__).resolve().parent
INTAKE = REPO / "intake"
CANONICAL_HEALTHY = ("healthy", "healthy volunteer", "hv", "control")


# =============================================================== what is new
def new_studies(studies) -> list:
    """The study folders on the drive whose number is not in studies.toml."""
    known = set(SC.studies())
    return [s for s in studies if s.study not in known]


def unrecognised(studies) -> dict:
    """{(study, modality folder): [items]} of the data files no modality recognises (readable ones only)."""
    out = {}
    for s in studies:
        for it in s.items:
            if it["modality"] == R.UNKNOWN and not str(it["why"]).startswith("cannot read"):
                out.setdefault((s.study, it["modality folder"]), []).append(it)
    return out


def _folder_word(folder: str) -> str:
    """The modality folder as it may be printed and used in a card name ('' when it is not a plain name)."""
    return folder if folder and not G.label_problem(folder.replace("_", " ")) and not G.text_problems(folder) else ""


# =============================================================== a new study: its studies.toml block
def _plain(labels) -> tuple[list, int]:
    ok = [str(x) for x in labels if str(x).strip() and not G.label_problem(str(x)) and not G.text_problems(str(x))]
    return ok, len([x for x in labels if str(x).strip()]) - len(ok)


def _label_order(label: str):
    """Numbers in their order first (-14, 0, 28, 112), then the other labels alphabetically."""
    try:
        return (0, float(label), "")
    except ValueError:
        return (1, 0.0, label.lower())


def study_block(study, metadata: pd.DataFrame) -> str:
    """A studies.toml block for a new study, from the group and timepoint labels of its metadata (labels only).
    Diseases: the known diseases its group labels belong to; timepoints: as the dashboard guesses them, commented
    out (needed only where a guess is wrong)."""
    import datasets as DS
    rows = metadata[metadata["study"].astype(str).str.strip().eq(str(study))] if "study" in metadata else metadata
    groups = sorted({str(g).strip().lower() for g in rows.get("group", pd.Series(dtype=str)).dropna() if str(g).strip()})
    diseases = sorted({SC.disease_of(g) for g in groups if SC.disease_of(g)})
    other, _ = _plain([g for g in groups if not SC.disease_of(g) and g not in CANONICAL_HEALTHY])
    tps = sorted({"" if pd.isna(t) else str(t).strip() for t in rows.get("timepoint", pd.Series(dtype=str))},
                 key=_label_order)
    plain_tps, left_out = _plain(tps)
    guess = DS._guess([t or DS.NO_LABEL for t in tps]) if tps else {}
    lines = [f"[studies.{study}]",
             'name = ""   # fill in: a short name (disease, design)',
             f"diseases = [{', '.join(repr(d).replace(chr(39), chr(34)) for d in diseases)}]"
             + ("   # from its group labels" if diseases else "   # no group label of a known disease: fill in"),
             f'id_prefixes = ["{study}"]   # add the protocol number if its ids carry one (<prefix>_<number>)']
    if other:
        lines.append(f"# group label(s) of no disease in [diseases]: {', '.join(other)} -- add them to a disease's "
                     "labels, or a new [diseases.<name>] table")
    if plain_tps:
        lines.append("# timepoints as the dashboard guesses them; uncomment and correct only if a guess is wrong:")
        lines.append("# timepoints = { " + ", ".join(f'"{t}" = "{guess.get(t, "")}"' for t in plain_tps) + " }")
    if left_out:
        lines.append(f"# {left_out} timepoint label(s) left out: not a plain name or short code")
    text = "\n".join(lines) + "\n"
    if G.text_problems(text):                      # never print what looks like an id, a date, a file or a path
        raise ValueError(f"the studies.toml block of study {study} holds something that looks like an id")
    return text


def study_metadata(st) -> pd.DataFrame:
    """The metadata files of one study folder, combined (in memory)."""
    if not st.metadata:
        return pd.DataFrame()
    combined, _, _ = D.combine_metadata([(str(p), st.study) for p in st.metadata])
    return combined


# =============================================================== a new modality: its card
def _ids(item) -> set:
    try:
        return R.table_sample_ids(D.read_full(item["path"], item["sheet"]))
    except Exception:
        return set()


def _metadata_sheet(path) -> str | None:
    if Path(path).suffix.lower() not in (".xlsx", ".xlsm"):
        return None
    try:
        from openpyxl import load_workbook
        names = load_workbook(path, read_only=True).sheetnames
    except Exception:
        return None
    return next((n for n in names if n.strip().lower() == "sample - ngid"), None)


def card_for(items, studies) -> tuple[dict, int]:
    """A draft card for the files of one study + modality folder, with the metadata file(s) that hold their sample
    ids (discovery.match_metadata). Returns (card, number of metadata files)."""
    used, _, _ = D.match_metadata(items, studies, _ids, D.cell_values, whole_study=False)
    files = [(it["path"], it["sheet"], "data") for it in items]
    files += [(p, _metadata_sheet(p), "metadata") for p, _ in used]
    return cards.draft(files), len(used)


def card_name(study, folder, taken) -> str:
    word = re.sub(r"[^a-z0-9]+", "-", _folder_word(folder).lower()).strip("-") or "new"
    name, n = f"{study}-{word}", 2
    while name in taken:
        name, n = f"{study}-{word}-{n}", n + 1
    taken.add(name)
    return name


# =============================================================== report
def run(drive, write=False, intake=INTAKE, out=print) -> dict:
    studies, notes = D.scan(drive)
    for n in notes:
        out("! " + ("the drive or a folder on it could not be read" if G.text_problems(n) else n))
    result = {"new studies": [], "cards": [], "existing cards": []}
    known = [s for s in studies if s not in new_studies(studies)]
    out(f"Drive: {len(studies)} study folder(s); {len(known)} in studies.toml")
    for s in new_studies(studies):
        meta = study_metadata(s)
        out(f"\nNEW STUDY {s.study}: {len(s.metadata)} metadata file(s), {len(s.items)} data file(s) "
            f"({sum(it['modality'] != R.UNKNOWN for it in s.items)} of a known modality). Add to studies.toml:\n")
        block = study_block(s.study, meta) if len(meta) else (f"[studies.{s.study}]\n# no metadata rows found: "
                                                               "check its metadata folder\n")
        out(block)
        result["new studies"].append((s.study, block))
    taken = {p.name for p in Path(intake).glob("*") if p.is_dir()}
    for (study, folder), items in sorted(unrecognised(studies).items()):
        word = _folder_word(folder) or "(folder name left out)" if folder else "(no modality folder)"
        card, n_meta = card_for(items, studies)
        name = card_name(study, folder, set(taken))
        target = Path(intake) / name / "card.toml"
        existing = [p for p in Path(intake).glob(f"{study}-*/card.toml")
                    if _same_location(p, card)]
        out(f"\nNEW MODALITY? study {study}, folder {word}: {len(items)} file(s) that no modality recognises; "
            f"{n_meta} metadata file(s) hold their sample ids.")
        if existing:
            out(f"  a card exists: intake/{existing[0].parent.name}/card.toml (not overwritten)")
            result["existing cards"].append(existing[0])
            continue
        text = cards.to_toml(card)
        problems = G.text_problems(text) + cards.check(card)
        if write:
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_text(text, encoding="utf-8")
            taken.add(name)
            out(f"  card draft written: intake/{name}/card.toml" + (f"; {len(problems)} check problem(s) to fix"
                                                                    if problems else ""))
        else:
            out(f"  card draft: intake/{name}/card.toml (run with --write)")
        result["cards"].append((name, card, problems))
    if not result["new studies"] and not result["cards"] and not result["existing cards"]:
        out("\nNothing new: every study is in studies.toml and every data file is recognised.")
    else:
        out("\nNext: complete the cards and the studies.toml blocks (intake/README.md), check them "
            "(cards.py check, study_config.py), and report.")
    return result


def _same_location(card_path: Path, card: dict) -> bool:
    """An existing card describes the same study and modality folder."""
    import tomllib
    try:
        old = tomllib.loads(card_path.read_text(encoding="utf-8"))
    except Exception:
        return False
    loc = lambda c: {(tuple(c.get("dataset", {}).get("studies", [])), f.get("location"))
                     for f in c.get("files", []) if f.get("role") == "data"}
    return bool(loc(old) & loc(card))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--drive", default=D.DEFAULT_DRIVE)
    ap.add_argument("--write", action="store_true", help="write the card drafts to intake/<name>/card.toml")
    a = ap.parse_args(argv)
    run(a.drive, write=a.write)
    return 0


if __name__ == "__main__":
    sys.exit(main())
