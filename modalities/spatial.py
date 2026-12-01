"""Spatial transcriptomics and spatial proteomics (imaging mass cytometry) (DRAFT, SKINERGY sub-studies): one row
per spot or cell with its cell type / cluster; a feature is the share of a sample's cells (spots) of one type, per
region when there is one. The part (from the folder or file name: imc, cytof, hyperion -> proteomics) decides the
dataset."""
from __future__ import annotations

import omics_loaders as OL
from modalities import Loaded, Modality, View

KEYS = {"transcriptomics": "spatial_transcriptomics", "proteomics": "spatial_proteomics"}


def load(items, ctx) -> Loaded:
    out = Loaded()
    for part, key in KEYS.items():
        mine = [it for it in items if (it.get("part") or OL.spatial_part(it["file"])) == part]
        if not mine:
            continue
        ds = OL.build(mine, ctx, key, "cell type", OL.spatial_matrix)
        out.datasets[key] = ds
        out.status[next(v.label for v in MODALITY.views if v.key == key)] = (
            f"{ds.mat.shape[1]} cell types (x region), {len(ds.md)} samples (draft loader)")
    return out


MODALITY = Modality(
    name="spatial", label="Spatial (cells / spots)", order=55,
    recognise=OL.recognise_spatial, looks_for="cell type per cell or spot",
    parts=("transcriptomics", "proteomics"), part_of=OL.spatial_part,
    load=load,
    views=(View("spatial_transcriptomics", "Spatial transcriptomics (cell types)", "Spatial RNA", colour="green",
                draft=True),
           View("spatial_proteomics", "Spatial proteomics (IMC cell types)", "IMC", colour="violet", draft=True)),
)
