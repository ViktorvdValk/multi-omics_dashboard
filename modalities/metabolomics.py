"""Metabolomics (DRAFT, SKINERGY): LC-MS of plasma (systemic) and skin. Recognised by HMDB ids, a long table with a
metabolite column, or a wide table of 20 or more compounds; a narrow table of TCA intermediates stays 'energy'."""
from __future__ import annotations

import omics_loaders as OL
from modalities import Loaded, Modality, View


def part_of(text: str) -> str:
    return "plasma" if any(w in text.lower() for w in ("plasma", "serum", "blood")) else "skin"


def load(items, ctx) -> Loaded:
    ds = OL.build(items, ctx, "metabolomics", "metabolite", OL.metabolomics_matrix)
    return Loaded(datasets={"metabolomics": ds},
                  status={MODALITY.views[0].label: f"{ds.mat.shape[1]} metabolites, {len(ds.md)} samples "
                                                   "(draft loader)"})


MODALITY = Modality(
    name="metabolomics", label="Metabolomics (LC-MS)", order=15,
    recognise=OL.recognise_metabolomics, looks_for="metabolite table",
    parts=("plasma", "skin"), part_of=part_of, locations=(("plasma", r"plasma|serum"),),
    load=load,
    views=(View("metabolomics", "Metabolomics", "Metabolites", colour="blue", draft=True),),
)
