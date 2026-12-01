"""Proteomics (DRAFT, SKINERGY): skin-surface proteins from tape strips and circulating proteins in plasma (Olink
NPX or a wide table). Sites from the metadata file."""
from __future__ import annotations

import numpy as np

import omics_loaders as OL
import signatures as SG
from modalities import Loaded, Modality, View


def part_of(text: str) -> str:
    return "plasma" if any(w in text.lower() for w in ("plasma", "serum", "blood")) else "tape strip"


def load(items, ctx) -> Loaded:
    ds = OL.build(items, ctx, "proteomics", "protein", OL.proteomics_matrix,
                  derive=lambda d: SG.scores(np.log(d.mat.where(d.mat > 0))))
    return Loaded(datasets={"proteomics": ds},
                  status={MODALITY.views[0].label: f"{ds.mat.shape[1]} proteins, {len(ds.md)} samples (draft loader)"})


MODALITY = Modality(
    name="proteomics", label="Proteomics (tape strips, plasma)", order=45,
    recognise=OL.recognise_proteomics, looks_for="Olink NPX",
    parts=("tape strip", "plasma"), part_of=part_of, locations=(("tape", r"tape"),),
    load=load,
    views=(View("proteomics", "Proteomics", "Proteins", colour="violet", draft=True),),
)
