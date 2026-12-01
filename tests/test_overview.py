"""Data setup overview: study cards, coverage matrix and modality overlap (synthetic demo drive)."""
import pytest

import discovery as D
import make_demo_data as M
import overview as O
from views import data_setup as DSU


@pytest.fixture(scope="module")
def loaded(tmp_path_factory):
    out = M.make_demo_drive(str(tmp_path_factory.mktemp("drive")))
    studies, _ = D.scan(out)
    chosen = [it for s in studies for it in s.items if it["modality"] != "unknown"]
    used, _, _ = DSU.match_metadata(chosen, studies, "genus")
    return M.load_spec(), DSU.load_bundle_drive(chosen, used, "genus")["datasets"]


def test_a_card_per_study_with_its_groups_and_modalities(loaded):
    spec, datasets = loaded
    cards = {c["study"]: c for c in O.study_cards(datasets)}
    assert set(cards) == set(spec["studies"])
    for study, st in spec["studies"].items():
        assert cards[study]["groups"] == st["patients"]
        wanted = {f.split("_")[0] for f in st["visits"]}           # skin_microbiome -> skin, ...
        assert set(cards[study]["modalities"]) == wanted
    assert cards["2230"]["disease"] == "MF / CTCL" and cards["1806"]["disease"] == "psoriasis"
    assert list(cards["1947"]["groups"])[-1] == "healthy"           # healthy last


def test_coverage_counts_patients_per_cell(loaded):
    _, datasets = loaded
    count, hover = O.coverage(datasets)
    for name, ds in datasets.items():
        md = ds.md
        for (study, group), g in md.groupby(["study", "group"]):
            assert count.loc[f"{study} · {group}", name] == g["patient"].nunique()
    assert (count.loc["2230 · MF", "gut"] == 0) and hover.loc["2230 · MF", "gut"] == ""
    assert "per timepoint" in hover.loc["1806 · psoriasis", "energy"]


def test_overlap_counts_every_patient_once(loaded):
    _, datasets = loaded
    tab = O.overlap(datasets)
    patients = set().union(*[set(ds.md["patient"].astype(str)) for ds in datasets.values()])
    assert tab["patients"].sum() == len(patients)
    studies = [c for c in tab.columns if c.startswith("study ")]
    assert (tab[studies].sum(axis=1) == tab["patients"]).all()
    assert ("skin", "gut", "energy", "ceramides") in set(tab["modalities"])      # in the order of modalities/
    assert tab["patients"].is_monotonic_decreasing


def test_the_figures_build(loaded):
    _, datasets = loaded
    count, hover = O.coverage(datasets)
    assert len(O.coverage_figure(count, hover).data) == 1
    assert len(O.overlap_figure(O.overlap(datasets)).data) > 3
