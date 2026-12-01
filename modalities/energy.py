"""Energy metabolism: TCA-cycle intermediates (succinate, fumarate, malate, isocitrate) in suction blister fluid
(lesional / non-lesional) and plasma. The list of metabolites is in energy_loader.METABOLITES."""
from __future__ import annotations

import re

import energy_loader as EL
from modalities import Loaded, Modality, View


def recognise(head) -> str:
    cells = {re.sub(r"[\s\-]+", "_", str(v).strip().lower()) for v in head.iloc[:5].values.ravel() if str(v).strip()}
    found = [m for m in EL.METABOLITES if m in cells]
    return "metabolite columns (" + ", ".join(found) + ")" if found else ""


def part_of(text: str) -> str:
    low = text.lower()
    return "plasma" if "plasma" in low or "serum" in low else "blister"


def load(items, ctx) -> Loaded:
    out = Loaded()
    tables, notes = {}, []
    for it in items:
        raw = ctx.read_full(it["path"], it["sheet"])
        split, n = EL.split_by_metadata(raw, it["part"], it["study"], ctx.combined)   # site from 'sample source'
        notes += n
        for part, df in split.items():
            tables.setdefault(part, []).append((df, it["study"], it["file"]))
    out.datasets["energy"] = EL.energy_dataset(tables, notes)
    out.status[MODALITY.views[0].label] = ("loaded (" + ", ".join(f"{k}: {len(v)} file(s)" for k, v in tables.items())
                                           + ")")
    return out


MODALITY = Modality(
    name="energy", label="Energy metabolism", order=20,
    recognise=recognise, looks_for="metabolite",
    parts=("blister", "plasma"), part_of=part_of,
    locations=(("blister", r"blister"), ("plasma", r"plasma|serum")),
    load=load,
    views=(View("energy", "Energy metabolism", "Energy", colour="blue", page="views.energy:render"),),
)
