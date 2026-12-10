"""A ceramide x sample table (ceramides as rows, one column per sample, a 'subject' row with its own short numbers)
takes subject, visit and site from the metadata file, matched by sample id (task 0009). Synthetic data only."""
import pandas as pd
import pytest
from openpyxl import Workbook

import ceramide_loader as CL
import datasets as DS
import discovery as D
import loading_notes as LN


def _ngid(path, rows):
    wb = Workbook()
    ws = wb.active
    ws.title = "Sample - NGID"
    ws.append(["sample identifier", "sequencing id", "observation unit identifier", "sample source", "lesion site",
               "diagnosis", "lesion_type", "visit", "global severity", "local severity", "sample name"])
    for r in rows:
        ws.append(r)
    wb.save(path)


# 1806-style: the observation unit holds the study prefix and the patient number, the ceramide file's own
# 'subject' row holds another (short) number that is not used
NGID = [
    ["TS9701", "", "CMD00304_97", "tape strip", "L1", "psoriasis", "", "0", "12", "3", "P97V0L"],
    ["TS9702", "", "CMD00304_97", "tape strip", "NL", "psoriasis", "", "0", "12", "", "P97V0N"],
    ["TS9801", "", "CMD00304_98", "tape strip", "L1", "psoriasis", "", "28", "8", "2", "P98V28L"],
    ["TS9901", "", "CMD00304_99", "tape strip", "HS", "healthy", "healthy", "0", "", "", "P99V0H"],
    ["SW9701", "DS91NBD01", "CMD00304_97", "skin swab", "L1", "psoriasis", "", "0", "12", "3", "P97V0SW"],
]


def _wide():
    return pd.DataFrame({
        "ceramide": ["subject", "NS_C34", "NdS_C42", "EOS_C68", "AH_C44"],
        "TS9701": ["7", "1.0", "2.0", "0.5", "3.0"],
        "ts9702": ["7", "1.5", "2.5", "0.7", "3.5"],          # case differs from the metadata's id
        "TS-9801": ["8", "0.8", "1.9", "0.4", "2.8"],         # a separator the metadata's id does not have
        "TS9901": ["9", "1.2", "2.2", "0.6", "3.2"],
        "TS0000": ["5", "1.1", "2.1", "0.5", "3.1"],          # not in the metadata file
    })


@pytest.fixture
def meta(tmp_path):
    _ngid(tmp_path / "ngid.xlsx", NGID)
    meta_df, _, _ = D.combine_metadata([(str(tmp_path / "ngid.xlsx"), "1806")])
    return meta_df


def test_a_ceramide_by_sample_table_is_recognised():
    assert CL.by_sample(_wide())
    long = pd.DataFrame({"subject": ["1"], "ceramide": ["NS_C34"], "value": [1.0]})
    wide_by_ceramide = pd.DataFrame({"subject": ["1", "2"], "NS_C34": [1.0, 2.0], "NdS_C42": [1.0, 2.0]})
    assert not CL.by_sample(long) and not CL.by_sample(wide_by_ceramide)


def test_tape_strips_are_skin_rows_of_the_metadata(meta):
    rows = meta.set_index("raw_id")
    assert rows.loc["TS9701", "site"] == "skin" and str(rows.loc["TS9701", "local_severity"]) == "3"
    assert rows.loc["TS9901", "lesion_status"] == "healthy"      # a healthy volunteer's tape strip coded HS


def test_subject_visit_and_site_come_from_the_metadata_by_sample_id(meta):
    ds = CL.ceramide_dataset([(_wide(), "1806", "cer.csv")], meta)
    md = ds.md.copy()
    md["sid"] = ds.sample_ids.reindex(md.index).astype(str)
    got = md.set_index("sid")
    # the patient is the one the skin swab of the same observation unit gets, not the file's own 'subject' row
    swab_subject = meta.set_index("raw_id").loc["SW9701", "subject"]
    assert swab_subject == "97"
    assert got.loc["TS9701", "patient"] == f"1806|{swab_subject}" == got.loc["TS9702", "patient"]
    assert got.loc["TS9801", "patient"] == "1806|98" and got.loc["TS9901", "patient"] == "1806|99"
    assert got.loc["TS9701", "site"] == "lesional" and got.loc["TS9702", "site"] == "non-lesional"
    assert got.loc["TS9901", "site"] == "healthy"
    assert "TS0000" not in got.index and not any(p.endswith("|7") or p.endswith("|5") for p in md["patient"])
    assert ds.mat.shape[1] == 4                                   # the 'subject' row is not a ceramide


def test_the_samples_match_the_metadata_rows_by_id(meta):
    ds = CL.ceramide_dataset([(_wide(), "1806", "cer.csv")], meta)
    ref = DS.load_metadata_reference(meta)
    DS.apply_sample_metadata({"ceramides": ds}, ref, None)
    how = ds.metadata_match["matched by"].astype(str)
    assert how.str.startswith("sample id").all(), how.value_counts().to_dict()


def test_notes_for_samples_not_in_the_metadata(meta):
    _, notes = CL.samples_from_metadata(_wide(), "1806", meta, "cer.csv")
    assert any("1 sample(s) are not in the metadata file" in n for n in notes)
    label = next(n for n in notes if "not read as ceramides" in n)
    assert "'subject'" in label and LN.is_routine(label)


def test_without_metadata_the_table_cannot_be_read():
    with pytest.raises(ValueError, match="matched to the metadata file by sample id"):
        CL.ceramide_dataset([(_wide(), "1806", "cer.csv")], None)


def test_sample_columns_named_by_the_metadata_sample_name(meta):
    # the matrix may name its samples by the metadata's 'sample name' instead of its 'sample identifier'
    wide = _wide().rename(columns={"TS9701": "P97V0L", "ts9702": "p97v0n", "TS-9801": "P98V28L"})
    ds = CL.ceramide_dataset([(wide, "1806", "cer.csv")], meta)
    patients = ds.md["patient"].astype(str)
    assert (patients == "1806|97").sum() == 2 and (patients == "1806|98").sum() == 1


def test_backup_metadata_files_are_not_used(tmp_path):
    study = tmp_path / "CHDR1806_TEST"
    (study / "metadata").mkdir(parents=True)
    (study / "processed").mkdir()
    _ngid(study / "metadata" / "CHDR1806_lipids_metadata_V1.xlsx", NGID)
    _ngid(study / "metadata" / "CHDR1806_lipids_metadata_V1_backup_.xlsx", NGID)
    studies, _ = D.scan(str(tmp_path))
    names = [p.name for p in studies[0].metadata]
    assert names == ["CHDR1806_lipids_metadata_V1.xlsx"]
    note = next(n for n in studies[0].notes if "backup" in n)
    assert LN.is_routine(note)
    assert D.is_backup("x_Backup.xlsx") and D.is_backup("x back-up.csv") and not D.is_backup("x_V2.xlsx")
