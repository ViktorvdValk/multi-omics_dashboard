"""The synthetic data drive of demo_spec.toml loads in drive mode as the spec says (synthetic data only)."""
from pathlib import Path

import pandas as pd
import pytest

import discovery as D
import make_demo_data as M
from views import data_setup as DSU


@pytest.fixture(scope="module")
def drive(tmp_path_factory):
    out = M.make_demo_drive(str(tmp_path_factory.mktemp("drive")))
    studies, _ = D.scan(out)
    chosen = [it for s in studies for it in s.items if it["modality"] != "unknown"]
    used, _, _ = DSU.match_metadata(chosen, studies, "genus")
    return M.load_spec(), DSU.load_bundle_drive(chosen, used, "genus"), Path(out)


def _tp(bundle, dataset, study, label):
    t = bundle["tmap"]
    hit = t[t["dataset"].eq(dataset) & t["study"].astype(str).eq(study) & t["label in file"].astype(str).eq(label)]
    assert len(hit) == 1, (dataset, study, label)
    return hit["timepoint"].iloc[0]


def test_every_modality_loads(drive):
    _, b, _ = drive
    assert {"skin", "gut", "ceramides", "energy"} <= set(b["datasets"])
    assert all(len(ds.md) for ds in b["datasets"].values())


def test_patients_per_study_and_group_follow_the_spec(drive):
    spec, b, _ = drive
    pat = b["metadata_ref"].patients
    got = pat.groupby([pat.index.str.split("|").str[0], pat["group"]]).size().to_dict()
    want = {(s, g): k for s, st in spec["studies"].items() for g, k in st["patients"].items()}
    assert got == want
    skin = b["datasets"]["skin"].md                               # every patient has a first skin visit
    assert skin.groupby("study")["patient"].nunique().to_dict() == \
        {s: sum(st["patients"].values()) for s, st in spec["studies"].items()}


def _numbers(spec, study, group):
    """The patient numbers the generator gives a group: 901, 902 ... per study, groups in the spec's order."""
    n, out = 900, {}
    for g, k in spec["studies"][study]["patients"].items():
        out[g] = [str(n + i) for i in range(1, k + 1)]
        n += k
    return out.get(group, [])


def _in_both(spec):
    """(2230 number, 1947 number) of every person in both studies: the last MF of 2230 = the first MF of 1947."""
    k = spec["persons"]["in_2230_and_1947"]
    return list(zip(_numbers(spec, "2230", "MF")[-k:], _numbers(spec, "1947", "MF")[:k])) if k else []


def test_nostril_only_where_the_spec_has_it(drive):
    spec, b, _ = drive
    skin = b["datasets"]["skin"].md
    nostril = skin[skin["site"].eq("nostril")]
    with_nostril = {s for s, st in spec["studies"].items() if "nostril" in st.get("skin_sites", [])}
    assert set(nostril["study"].astype(str)) == with_nostril | ({"1947"} if _in_both(spec) else set())
    if "nostril" not in spec["studies"]["1947"].get("skin_sites", []):     # only the persons also in 2230
        assert set(nostril.loc[nostril["study"].astype(str).eq("1947"), "patient"]) == \
            {f"1947|{m}" for _, m in _in_both(spec)}


def test_one_person_two_numbers_and_one_number_two_persons(drive):
    spec, b, _ = drive
    persons, patients = b["metadata_ref"].persons, b["metadata_ref"].patients.index
    pairs = _in_both(spec)
    assert pairs
    for n, m in pairs:                                            # one person, a number in each study
        assert persons[f"2230|{n}"] == persons[f"1947|{m}"]
    linked = {f"2230|{n}" for n, _ in pairs}
    same = [n for n in _numbers(spec, "2230", "MF") if f"1947|{n}" in patients and f"2230|{n}" not in linked]
    assert same                                                   # a number used in both studies ...
    assert all(persons.get(f"2230|{n}") != persons.get(f"1947|{n}") or f"2230|{n}" not in persons
               for n in same)                                     # ... by two different persons


def test_every_file_keeps_its_own_timepoint_labels(drive):
    _, b, _ = drive
    # drive mode: each file's labels are proposed on their own, so the codes of the ceramide and energy files
    # (0, 28, 112 ...) do not shift the microbiome labels (d1, d112 ...); the generator assumes the same
    t = b["tmap"]
    data = t[t["dataset"].ne("Metadata file")]
    assert len(data)
    for (dataset, study), g in data.groupby(["dataset", "study"]):
        labels = [str(x) for x in g["label in file"]]
        for label, tp in zip(labels, g["timepoint"]):
            assert tp == M._canonical(str(study), labels, label), (dataset, study, label)


def test_scores_are_matched_without_conflicts(drive):
    _, b, _ = drive
    notes = " ".join(b["notes"])
    for bad in ("different global severity", "averaged", "have no local severity", "no global severity"):
        assert bad not in notes, bad
    cer = b["datasets"]["ceramides"].md
    lesional = cer["site"].eq("lesional")
    assert cer.loc[lesional, "local_severity"].notna().all()
    assert len(b["discrepancies"]) == 0


def test_the_quirks_of_the_real_files_show_up(drive):
    _, b, _ = drive
    notes = " ".join(b["notes"])
    assert "are not a DS##NBD## id" in notes                      # hex swab barcode rows
    assert "have no lesion_status and are not used" in notes      # skin row without lesion status
    skin = b["datasets"]["skin"].md                               # the Biotaviz file with an empty header cell
    assert skin["study"].astype(str).eq("2230").sum() > 0


def test_equal_lesion_scores_lesion_1_is_the_most_severe(drive):
    _, b, out = drive
    ngid = pd.concat(pd.read_excel(f, sheet_name="Sample - NGID", dtype=str)
                     for f in sorted(out.glob("CHDR*/metadata/*skin_NGID*.xlsx")))
    les = ngid[ngid["lesion_site"].isin(["L1", "L2"])]
    tied = [d for _, d in les.groupby(["observation_unit_identifier", "visit"])
            if len(d) == 2 and d["local_severity"].nunique() == 1]
    assert tied                                                   # the quirk tied_lesion_scores
    skin = b["datasets"]["skin"].md
    rank = dict(zip(skin["sample"], skin["lesion_rank"]))
    cer = b["datasets"]["ceramides"].md
    for d in tied:
        ids = d["sequencing_id"].fillna(d["sample_identifier"].str.split("_").str[-1])
        assert {site: rank[i] for site, i in zip(d["lesion_site"], ids)} == {"L1": 1.0, "L2": 2.0}
        number = d["observation_unit_identifier"].iloc[0].split("_")[1]
        two = cer[cer["patient"].eq(f"2230|{number}") & cer["site"].eq("lesional")].groupby("timepoint")
        for _, g in two:                                          # the ceramide codes L / L2 keep their order
            if len(g) == 2:
                assert g["local_severity"].nunique() == 1
                assert sorted(g["lesion_rank"]) == [1.0, 2.0]
