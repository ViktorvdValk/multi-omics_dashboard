"""Where a global severity comes from (maintainer, December 2026: values seemed to come from another file than the
metadata file expected). A corrected copy of a metadata file saved under a new name next to the old one: the most
recently modified copy is used, the choice is a note to check, and every sample's value names its file.
Synthetic data only."""
import os
from pathlib import Path

import pandas as pd
import pytest

import discovery as D
import loading_notes as LN
import make_demo_skinergy as MS
import modalities as R
from views import data_setup as DSU


@pytest.fixture(scope="module")
def drive(tmp_path_factory):
    root, _ = MS.make(str(tmp_path_factory.mktemp("source")))
    folder = Path(root) / MS.FOLDER / "metadata"
    old = folder / "SKINERGY_metadata_V1.csv"
    meta = pd.read_csv(old, dtype=str).fillna("")
    subject = sorted(meta.loc[meta["group"].eq("AD"), "subject"].unique(), key=int)[0]
    fixed = meta.copy()
    fixed.loc[fixed["subject"].eq(subject) & fixed["timepoint"].eq("M0"), "global_severity"] = "99.5"
    new = folder / "SKINERGY_metadata_V1_corrected.csv"          # another name: not a version of the old file
    fixed.to_csv(new, index=False)
    os.utime(old, (1_700_000_000, 1_700_000_000))               # the old file is older
    os.utime(new, (1_800_000_000, 1_800_000_000))
    return root, subject


def _load(root, keys):
    studies, _ = D.scan(root)
    chosen = [it for s in studies for it in s.items if it["modality"] in keys]
    used, match, notes = DSU.match_metadata(chosen, studies, "genus")
    return [Path(p).name for p, _ in used], match, notes, DSU.load_bundle_drive(chosen, used, "genus")


def test_the_most_recently_modified_copy_is_used(drive):
    root, subject = drive
    used, match, notes, b = _load(root, {"transcriptomics", "metabolomics"})
    assert used == ["SKINERGY_metadata_V1_corrected.csv"]                     # the old copy is not combined
    assert set(match["metadata file"]) == {"SKINERGY_metadata_V1_corrected.csv"}
    assert "SKINERGY_metadata_V1.csv" in set(match.loc[match["loaded"].eq("yes"), "other files with its ids"])
    md = b["datasets"]["transcriptomics"].md
    rows = md[md["patient"].eq(f"{MS.STUDY}|{subject}") & md["timepoint"].eq("baseline")]
    assert len(rows) and (rows["global_severity"].astype(float) == 99.5).all()
    shown, _ = LN.split(notes)
    assert any("metadata files hold its sample ids" in n and "Not used for it: SKINERGY_metadata_V1.csv" in n
               for n in shown)


def test_every_used_value_names_its_file(drive):
    root, subject = drive
    _, _, _, b = _load(root, {"transcriptomics", "metabolomics"})
    tab = DSU.score_check(b["datasets"], b["metadata_file"])
    glob = tab[tab["score"].eq("global_severity") & tab["used"].notna()]
    assert len(glob) and glob["used comes from"].ne("").all()
    patients = glob[~glob["used comes from"].eq("healthy volunteer: 0")]
    assert patients["used comes from"].str.endswith("SKINERGY_metadata_V1_corrected.csv").all()


def test_a_value_taken_from_the_visit_names_the_files_of_the_visit(tmp_path):
    """A sample without a value in its own row takes the visit's value: the source says so, with the file."""
    root, _ = MS.make(str(tmp_path))
    path = Path(root) / MS.FOLDER / "metadata" / "SKINERGY_metadata_V1.csv"
    meta = pd.read_csv(path, dtype=str).fillna("")
    plasma = meta["sample_source"].eq("plasma")
    meta.loc[plasma, "global_severity"] = ""                       # plasma rows without a score
    meta.to_csv(path, index=False)
    _, _, _, b = _load(root, {"metabolomics"})
    tab = DSU.score_check(b["datasets"], b["metadata_file"])
    glob = tab[tab["score"].eq("global_severity") & tab["used"].notna() & tab["used"].gt(0)]
    assert len(glob) and glob["used comes from"].str.startswith("visit (").all()
    assert glob["used comes from"].str.endswith("SKINERGY_metadata_V1.csv").all()


def test_only_holders_of_about_as_many_ids_count_as_copies():
    """A file holding far fewer of the data file's ids is no copy: date does not decide over a fuller file."""
    studies = [D.Study("9001", Path("/x"))]
    studies[0].metadata = [Path("/x/metadata/full.csv"), Path("/x/metadata/partial_new.csv")]
    item = {"id": "a", "study": "9001", "file": "data.csv", "modality": "metabolomics"}
    studies[0].items = [item]
    values = {"/x/metadata/full.csv": set(range(100)), "/x/metadata/partial_new.csv": set(range(20))}
    used, match, notes = D.match_metadata([item], studies, lambda it: set(range(100)), lambda p: values[p],
                                          modified=lambda p: 2.0 if "new" in p else 1.0)
    assert [Path(p).name for p, _ in used] == ["full.csv"]
    assert R.UNKNOWN != "metabolomics"
