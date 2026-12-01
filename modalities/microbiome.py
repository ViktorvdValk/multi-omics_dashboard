"""Microbiome: Biotaviz taxonomy trees (relative abundance per sample). One file can hold skin and gut samples:
the site of every sample comes from the metadata; the file or folder name is only a hint that is checked."""
from __future__ import annotations

import re

import datasets as DS
import load_studies as L
from modalities import Loaded, Modality, View

GUT_WORDS = ("gut", "faec", "fec", "feces", "faeces", "stool", "fc")
SKIN_WORDS = ("skin", "swab", "nostril", "nasal", "nose", "lesion", "sk")


def _words(text: str) -> set:
    return set(re.findall(r"[a-z]+", str(text).lower()))


def hint(text: str, words) -> bool:
    w = _words(text)
    return any(x in w or any(t.startswith(x) for t in w if len(x) > 2) for x in words)


def recognise(head) -> str:
    if not L.looks_like_biotaviz(head):
        return ""
    values = L.biotaviz_values(head)                  # 'read counts' | 'proportions' | ''
    return "Biotaviz tree" + (f" ({values})" if values else "")


def part_of(text: str) -> str:
    gut, skin = hint(text, GUT_WORDS), hint(text, SKIN_WORDS)
    return "gut" if gut and not skin else "skin" if skin and not gut else "from metadata"


def sample_ids(item, ctx) -> set:
    mat, _ = ctx.read_microbiome(item["path"], item["sheet"])
    return {str(i).strip().lower() for i in mat.index}


def load(items, ctx) -> Loaded:
    if ctx.meta_df is None:
        raise FileNotFoundError("the microbiome needs the metadata (sample ids, sites, timepoints)")
    out = Loaded()
    tables = []
    # read-count files first: a sample that is also in a proportions export of the same samples is taken from them
    for it in sorted(items, key=lambda it: "proportions" in str(it.get("why", ""))):
        mat, n = ctx.read_microbiome(it["path"], it["sheet"])
        out.notes += [f"[microbiome] {x}" for x in n]
        comp = it["part"] if it["part"] in ("skin", "gut") else None      # checked against the metadata
        tables.append((mat, {"file": it["file"], "study": it["study"], "compartment": comp}))
    mat, md, n, flags, origin = L.assemble_microbiome(tables, ctx.meta_df)
    out.datasets = DS.microbiome_datasets(mat, md, n)
    out.flags = flags
    for v in MODALITY.views:
        if v.key not in out.datasets:
            out.status[v.label] = f"no {v.key} samples in the loaded files"
            continue
        ids = set(out.datasets[v.key].md["sample"].astype(str))
        used = sorted({origin[i] for i in ids if i in origin})
        out.status[v.label] = f"{len(ids)} samples from {len(used)} file(s): {', '.join(used)}"
    return out


MODALITY = Modality(
    name="microbiome", label="Microbiome", order=10,
    recognise=recognise, looks_for="Biotaviz tree",
    parts=("from metadata", "skin", "gut"), part_of=part_of,
    locations=(("skin", r"skin|swab|nostril|nasal|\bsk\b|lesion"), ("gut", L.GUT_PATTERN)),
    sample_ids=sample_ids, load=load,
    views=(View("skin", "Skin microbiome", "Skin", kind="compositional", colour="green",
                page="views.skin_gut:skin_page", ids_from_metadata=True),
           View("gut", "Gut microbiome", "Gut", kind="compositional", colour="violet",
                page="views.skin_gut:gut_page", ids_from_metadata=True, default_site="gut")),
)
