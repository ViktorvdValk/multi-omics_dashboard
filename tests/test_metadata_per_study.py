"""The combined metadata of a study: one metadata file per data file (the newest version), for every data file of
the loaded studies, so that what one modality's metadata lacks comes from another's. Synthetic data only."""
from pathlib import Path

import pandas as pd
import pytest

import discovery as D
import make_demo_skinergy as MS
import modalities as R
from views import data_setup as DSU


@pytest.fixture(scope="module")
def drive(tmp_path_factory):
    """The SKINERGY demo with its metadata split per modality: the plasma metadata has no group, score, stage or
    treatment (only sample id, patient, visit, source); an older skin version (V1) disagrees with the newest (V2)."""
    root, truth = MS.make(str(tmp_path_factory.mktemp("split")))
    folder = Path(root) / MS.FOLDER / "metadata"
    meta = pd.read_csv(folder / "SKINERGY_metadata_V1.csv", dtype=str).fillna("")
    (folder / "SKINERGY_metadata_V1.csv").unlink()
    plasma = meta["sample_source"].eq("plasma")
    meta.loc[plasma, ["sample_id", "study", "subject", "timepoint", "sample_source"]].to_csv(
        folder / "SKINERGY_plasma_metadata_V1.csv", index=False)
    meta[~plasma].to_csv(folder / "SKINERGY_skin_metadata_V2.csv", index=False)
    old = meta[~plasma].copy()
    old["group"] = old["group"].replace({"AD": "psoriasis"})            # an older version, overruled by V2
    old.to_csv(folder / "SKINERGY_skin_metadata_V1.csv", index=False)
    return root, truth


def _load(root, keys):
    studies, _ = D.scan(root)
    chosen = [it for s in studies for it in s.items if it["modality"] in keys]
    used, match, notes = DSU.match_metadata(chosen, studies, "genus")
    return [Path(p).name for p, _ in used], match, DSU.load_bundle_drive(chosen, used, "genus")


def test_only_the_newest_version_of_a_metadata_file_is_a_candidate():
    paths = ["/d/m/x_V1.csv", "/d/m/x_V2.xlsx", "/d/m/y.csv", "/e/m/x_V1.csv", "/d/m/x.csv", "/d/m/dev2_notes.csv"]
    assert D.newest_versions(paths) == ["/d/m/x_V2.xlsx", "/d/m/y.csv", "/e/m/x_V1.csv", "/d/m/dev2_notes.csv"]


def test_loading_one_modality_combines_the_metadata_of_the_whole_study(drive):
    root, _ = drive
    used, match, b = _load(root, {"metabolomics"})
    assert sorted(used) == ["SKINERGY_plasma_metadata_V1.csv", "SKINERGY_skin_metadata_V2.csv"]
    assert set(match.loc[match["loaded"].eq("yes"), "metadata file"]) == {"SKINERGY_plasma_metadata_V1.csv"}
    md = b["datasets"]["metabolomics"].md
    patients = md[~md["group"].eq("healthy")]
    # the plasma metadata has none of these: they come from the skin metadata, by patient and visit
    assert set(md["group"]) >= {"healthy"} and not md["group"].eq("unspecified").any()
    assert patients["global_severity"].notna().all()
    assert set(patients["treatment"]) == {"treatment A", "treatment B"}
    assert not any("psoriasis" == g for g in md.loc[md["patient"].isin(
        md.loc[md["group"].eq("AD"), "patient"]), "group"])              # the older V1 is not used
    disc = b["discrepancies"]
    assert not len(disc) or not disc["kind"].ne(D.LINK).any()


def test_a_stage_that_changes_between_visits_is_no_discrepancy(tmp_path):
    rows = pd.DataFrame({"sample_id": ["a1", "a2", "a3"], "study": "2230", "subject": "901", "group": "MF",
                         "timepoint": ["visit1", "visit2", "visit3"], "stage": ["IA", "IB", "IB"],
                         "lesion_status": "lesional"})
    path = tmp_path / "m.csv"
    rows.to_csv(path, index=False)
    _, disc, _ = D.combine_metadata([(str(path), "2230")])
    assert not len(disc) or not disc["field"].eq("stage").any()


def test_intake_keeps_to_the_files_of_its_dataset(drive):
    root, _ = drive
    studies, _ = D.scan(root)
    one = [it for s in studies for it in s.items if it["modality"] == "metabolomics"]
    used, _, _ = DSU.match_metadata(one, studies, "genus")
    alone, _, _ = D.match_metadata(one, studies, lambda it: DSU._item_ids(it, "genus"), D.cell_values,
                                   whole_study=False)
    assert len(used) == 2 and [Path(p).name for p, _ in alone] == ["SKINERGY_plasma_metadata_V1.csv"]
    assert all(it["modality"] != R.UNKNOWN for it in one)
