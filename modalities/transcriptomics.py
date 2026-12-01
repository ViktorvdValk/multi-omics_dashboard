"""Transcriptomics (DRAFT, SKINERGY): bulk RNA-seq of skin biopsies (lesional / non-lesional) and blood. Format
assumed until the first file arrives: genes x samples counts (omics_loaders.py). Sites from the metadata file."""
from __future__ import annotations

import numpy as np

import omics_loaders as OL
import signatures as SG
from modalities import Loaded, Modality, View

SIGNATURE_GENES = [g for genes, _, _ in SG.SIGNATURES.values() for g in genes]


def part_of(text: str) -> str:
    return "blood" if any(w in text.lower() for w in ("blood", "pbmc", "paxgene")) else "skin"


def load(items, ctx) -> Loaded:
    ds = OL.build(items, ctx, "transcriptomics", "gene", OL.counts_matrix,
                  transform=lambda m: OL.filter_genes(m, SIGNATURE_GENES),
                  derive=lambda d: SG.scores(np.log1p(d.mat)))
    return Loaded(datasets={"transcriptomics": ds},
                  status={MODALITY.views[0].label: f"{ds.mat.shape[1]} genes, {len(ds.md)} samples from "
                                                   f"{len(items)} file(s) (draft loader)"})


MODALITY = Modality(
    name="transcriptomics", label="Transcriptomics (RNA-seq)", order=40,
    recognise=OL.recognise_transcriptomics, looks_for="gene expression table",
    parts=("skin", "blood"), part_of=part_of, locations=(("blood", r"blood|pbmc|paxgene"),),
    load=load,
    views=(View("transcriptomics", "Transcriptomics", "RNA-seq", colour="red", draft=True),),
)
