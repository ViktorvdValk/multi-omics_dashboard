"""Patient numbers across studies (synthetic data only).

A patient is study + number: number 27 in 2230 and number 27 in 1947 can be two different people. A patient in two
studies carries both numbers, e.g. observation unit 1393_901_1394_902 = 2230 patient 901 = 1947 patient 902
(1393 = 2230, 1394 = 1947, see datasets.STUDY_ID_PREFIXES).
"""
import pandas as pd
from openpyxl import Workbook

import datasets as DS
import discovery as D
from ceramide_loader import ceramide_dataset


def test_the_same_number_in_two_studies_is_two_patients(tmp_path):
    meta = pd.DataFrame({"sample_id": ["A1", "B1"], "study": ["2230", "1947"], "subject": ["27", "27"],
                         "group": ["MF", "healthy"], "stage": ["iib", ""], "site": ["skin", "skin"],
                         "lesion_status": ["lesional", "healthy"], "timepoint": ["1", "1"]})
    ref = DS.load_metadata_reference(meta)
    assert ref.patients.loc["2230|27", "group"] == "MF" and ref.patients.loc["1947|27", "group"] == "healthy"
    cer = pd.DataFrame({"study": ["2230", "1947"], "subject": ["27", "27"], "occ": ["1", "1"],
                        "location": ["L", "healthy"], "ceramide": ["NS_C34", "NS_C34"], "value": ["1.0", "2.0"]})
    ds = {"ceramides": ceramide_dataset(cer)}
    DS.harmonise(ds, ref)
    md = ds["ceramides"].md.set_index("patient")
    assert md.loc["2230|27", "group"] == "MF" and md.loc["1947|27", "group"] == "healthy"


def test_study_numbers_reads_each_study_its_own_number():
    assert DS.study_numbers("1393_901_1394_902") == {"2230": "901", "1947": "902"}
    assert DS.study_numbers("1806_0903") == {"1806": "903"}
    assert DS.study_numbers("CMD00304_903") == {"1806": "903"}
    assert DS.study_numbers("903_XY") == {}


def test_a_dual_id_is_linked_by_the_own_study_number():
    keys = DS._subject_keys("1393_901_1394_902", "2230")
    assert keys["first number"] == keys["last number"] == "901"
    assert DS._subject_keys("1393_901_1394_902", "1947")["last number"] == "902"


def test_another_studys_number_is_never_read_as_this_studys_patient():
    keys = DS._subject_keys("1394_902", "2230")           # a 1947 number in a 2230 table
    assert "first number" not in keys and "last number" not in keys


def test_combined_metadata_links_a_dual_id_to_the_right_patient(tmp_path):
    clinical = pd.DataFrame({"sample_id": ["S22", "S13"], "study": ["2230", "2230"], "subject": ["901", "902"],
                             "group": ["MF", "MF"], "site": ["skin", "skin"]})
    other = pd.DataFrame({"sample_id": ["P1"], "study": ["2230"], "subject": ["1393_901_1394_902"], "site": ["plasma"]})
    clinical.to_csv(tmp_path / "clinical.csv", index=False)
    other.to_csv(tmp_path / "other.csv", index=False)
    combined, _, _ = D.combine_metadata([(str(tmp_path / "clinical.csv"), "2230"), (str(tmp_path / "other.csv"), "2230")])
    assert combined.set_index("sample_id").loc["P1", "subject"] == "901"


def _ngid(path, rows):
    wb = Workbook()
    ws = wb.active
    ws.title = "Sample - NGID"
    ws.append(["sample_identifier", "sequencing_id", "observation_unit_identifier", "sample_source"])
    for r in rows:
        ws.append(r)
    wb.save(path)


def test_ngid_subject_is_the_number_of_the_own_study(tmp_path):
    _ngid(tmp_path / "ngid.xlsx", [["x1", "DS00NBD01", "1393_901_1394_902", "skin swab"],
                                   ["x2", "DS00NBD02", "1394_902", "skin swab"]])
    df, notes = D.read_ngid_metadata(str(tmp_path / "ngid.xlsx"), "1947")
    assert df["subject"].tolist() == ["902", "902"]
    df, notes = D.read_ngid_metadata(str(tmp_path / "ngid.xlsx"), "2230")
    assert df["subject"].tolist() == ["901", ""]          # 1394_902 is a 1947 number: not 2230 patient 902
    assert any("another study" in n for n in notes)


def test_one_person_written_both_ways_is_one_patient():
    meta = pd.DataFrame({"sample_id": ["S1", "S2", "S3"], "study": ["2230", "2230", "1947"],
                         "subject": ["901", "1393_901_1394_902", "1393_901_1394_902"], "group": ["MF", "MF", "MF"],
                         "stage": ["ib", "ib", "ia"], "site": ["skin"] * 3, "lesion_status": ["lesional"] * 3,
                         "timepoint": ["1", "1", "1"]})
    ref = DS.load_metadata_reference(meta)
    assert set(ref.patients.index) == {"2230|901", "1947|902"}


def test_microbiome_metadata_uses_the_own_study_number():
    import load_studies as L
    rows = pd.DataFrame({"sample_id": ["a", "b", "c"], "study": ["2230"] * 3, "subject": ["901", "1393_901_1394_902", "5"],
                         "group": ["MF"] * 3, "site": ["skin"] * 3, "lesion_status": ["lesional", "non-lesional", "lesional"],
                         "region_location": [""] * 3, "region": [""] * 3, "global_severity": ["3"] * 3,
                         "stage": ["ib"] * 3, "timepoint": ["1"] * 3})
    md, _ = L.standardize_study_metadata(rows, "2230")
    assert md["patient"].tolist() == ["2230|901", "2230|901", "2230|5"]
