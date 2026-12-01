"""Lipidomics (DRAFT, SKINERGY): skin-surface lipids from tape strips, all classes (PC, PE, TG, Cer, SM, FA ...).
A table of ceramides only stays 'ceramides'. Class shares are summary indices."""
from __future__ import annotations

import omics_loaders as OL
from modalities import Loaded, Modality, View


def load(items, ctx) -> Loaded:
    ds = OL.build(items, ctx, "lipidomics", "lipid", OL.lipidomics_matrix, info_fn=OL.lipid_info,
                  derive=lambda d: OL.class_shares(d.mat, d.feature_info))
    return Loaded(datasets={"lipidomics": ds},
                  status={MODALITY.views[0].label: f"{ds.mat.shape[1]} lipid species, {len(ds.md)} samples "
                                                   "(draft loader)"})


MODALITY = Modality(
    name="lipidomics", label="Lipidomics (tape strips)", order=25,
    recognise=OL.recognise_lipidomics, looks_for="lipid species",
    load=load,
    views=(View("lipidomics", "Lipidomics", "Lipids", colour="orange", draft=True),),
)
