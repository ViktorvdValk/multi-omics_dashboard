"""reference/build_reference.py: the recipes on synthetic files, offline (the builder runs outside myDRE)."""
import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import reference as RF

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "reference"))
import build_reference as BR  # noqa: E402


# =============================================================== the builder (offline: synthetic files)
def test_mwtab_is_parsed():
    text = "\n".join(["#METABOLOMICS WORKBENCH", "MS_METABOLITE_DATA:UNITS\tarbitrary units",
                      "MS_METABOLITE_DATA_START",
                      "Samples\tS1\tS2\tS3\tQ1",
                      "Factors\tDisease:Healthy control\tDisease:Psoriasis\tDisease:Psoriasis | Sex:F\tDisease:QC",
                      "Succinic acid\t1.5\t2.5\t\t9", "Aconitic acid\t3\t4\t5\t9", "MS_METABOLITE_DATA_END"])
    s, v = BR.parse_mwtab(text, "Disease")
    assert list(s["condition"]) == ["Healthy control", "Psoriasis", "Psoriasis", "QC"]
    assert v.loc["S2", "Succinic acid"] == 2.5 and np.isnan(v.loc["S3", "Succinic acid"])


def test_series_matrix_is_parsed():
    text = "\n".join(['!Sample_title\t"skin of Pat1, Stage: Plaque (sample8)"\t"skin of Pat1, Stage: nonlesional (s9)"',
                      '!Sample_geo_accession\t"GSM1"\t"GSM2"',
                      '!Sample_characteristics_ch1\t"condition: Plaque"\t"condition: nonlesional"',
                      '!Sample_characteristics_ch1\t"individual: Pat1"\t"individual: Pat1"'])
    sm = BR.series_matrix(text)
    assert list(sm["condition"]) == ["Plaque", "nonlesional"] and list(sm["individual"]) == ["Pat1", "Pat1"]


def test_the_builder_writes_the_format_from_cached_and_local_files(tmp_path):
    cache = tmp_path / "cache"
    cache.mkdir()
    otu = ("# Constructed from biom file\n#OTU ID\t01A\t01B\t02A\t02B\ttaxonomy\n"
           "x1\t10\t1\t8\t2\tD_0__Bacteria; D_5__Staphylococcus; D_6__aureus\n"
           "x2\t5\t9\t4\t9\tD_0__Bacteria; D_5__Propionibacterium\n"
           "x3\t1\t1\t1\t1\tD_0__Bacteria; D_5__uncultured\n")
    (cache / "GSE1_otu.txt.gz").write_bytes(gzip.compress(otu.encode()))
    local = tmp_path / "cer.csv"
    pd.DataFrame({"id": ["a", "b", "c"], "grp": ["HC", "AD", "AD"], "Cer[NS]": ["1,5", "2", "3"],
                  "Cer[NP]": [4, 3, 2], "note": ["", "", ""]}).to_csv(local, index=False)
    sources = [
        {"cohort": "Toy MF (GSE1)", "modality": "skin_microbiome", "recipe": "geo_otu_table", "accession": "GSE1",
         "file": "GSE1_otu.txt.gz", "sample_regex": r"^0*(?P<person>\d+)(?P<code>[AB])$",
         "site_codes": {"A": "lesional", "B": "non-lesional"}, "condition": "MF", "citation": "toy",
         "licence": "CC0", "_dir": str(tmp_path)},
        {"cohort": "Toy ceramides", "modality": "ceramides", "recipe": "table", "file": str(local),
         "sample_column": "id", "condition_column": "grp", "condition_map": {"hc": "healthy"}, "site": "lesional",
         "feature_regex": r"^Cer", "citation": "toy", "licence": "CC0", "_dir": str(tmp_path)},
        {"cohort": "Unreachable", "modality": "metabolites", "recipe": "mwtab", "analysis": "AN000000",
         "citation": "toy", "_dir": str(tmp_path)}]
    out = tmp_path / "PUBLIC_REFERENCE"
    import urllib.request

    def no_network(*a, **k):
        raise OSError("offline test")
    orig, urllib.request.urlopen = urllib.request.urlopen, no_network
    try:
        res = BR.build(out, sources, cache=cache)
    finally:
        urllib.request.urlopen = orig
    assert any(r.startswith("FAILED Unreachable") for r in res["report"])     # one failure stops nothing else
    ref = RF.load(out, "skin_microbiome")
    assert not ref.notes and set(ref.values.columns) == {"Staphylococcus", "Cutibacterium"}
    assert set(ref.samples["site"]) == {"lesional", "non-lesional"} and ref.samples["person"].nunique() == 2
    cer = RF.load(out, "ceramides")
    assert set(cer.samples["condition"]) == {"healthy", "AD"} and cer.values.loc[:, "NS"].iloc[0] == 1.5
    assert (out / "BUILD.txt").read_text().count("Toy") >= 2


def test_sources_toml_is_complete():
    for src in BR.load_sources(ROOT / "reference" / "sources.toml"):
        assert src["recipe"] in BR.RECIPES and src["modality"] in RF.MODALITIES, src["cohort"]
        for k in ("cohort", "citation", "licence", "url"):
            assert src.get(k), (src["cohort"], k)
