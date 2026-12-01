"""Spatial metabolomics by MALDI-MSI (DRAFT, SKINERGY): intensities exported per region of interest (epidermis,
dermis ...) of a biopsy section. A feature is '<m/z> | <region>'; the images themselves stay in the imaging software."""
from __future__ import annotations

import omics_loaders as OL
from modalities import Loaded, Modality, View


def load(items, ctx) -> Loaded:
    ds = OL.build(items, ctx, "maldi", "m/z", OL.maldi_matrix)
    return Loaded(datasets={"maldi": ds},
                  status={MODALITY.views[0].label: f"{ds.mat.shape[1]} m/z x region features, {len(ds.md)} sections "
                                                   "(draft loader)"})


MODALITY = Modality(
    name="maldi", label="MALDI-MSI (spatial metabolomics)", order=50,
    recognise=OL.recognise_maldi, looks_for="m/z columns",
    load=load,
    views=(View("maldi", "Spatial metabolomics (MALDI-MSI)", "MALDI", colour="primary", draft=True),),
)
