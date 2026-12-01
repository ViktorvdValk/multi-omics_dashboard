"""Lipidomics (ceramides): a long table with a ceramide column, or a wide one with ceramide names as columns."""
from __future__ import annotations

import re

import ceramide_loader as CL
from modalities import Loaded, Modality, View


def recognise(head) -> str:
    cells = {re.sub(r"[\s\-]+", "_", str(v).strip().lower()) for v in head.iloc[:5].values.ravel() if str(v).strip()}
    if "ceramide" in cells or "ceramides" in cells:
        return "ceramide column"
    named = [c for c in cells if CL.parse_ceramide(c).get("cer_class", "unknown") != "unknown"]
    return f"{len(named)} ceramide names as columns" if len(named) >= 3 else ""


def load(items, ctx) -> Loaded:
    out = Loaded()
    out.datasets["ceramides"] = CL.ceramide_dataset(
        [(ctx.read_full(it["path"], it["sheet"]), it["study"], it["file"]) for it in items])
    out.status[MODALITY.views[0].label] = f"loaded from {len(items)} file(s)"
    return out


MODALITY = Modality(
    name="ceramides", label="Ceramides", order=30,
    recognise=recognise, looks_for="ceramide columns",
    load=load,
    views=(View("ceramides", "Ceramides", "Ceramides", colour="orange", title="Lipidomics (ceramides)",
                page="views.ceramides:render"),),
)
