"""A healthy volunteer's skin sample without a known lesion code (1947 writes lesion_site 'HS') is healthy skin,
not a row to leave out. Synthetic data only."""
import pandas as pd
from openpyxl import Workbook

import discovery as D
import loading_notes as LN


def _ngid(path, rows):
    wb = Workbook()
    ws = wb.active
    ws.title = "Sample - NGID"
    ws.append(["sample_identifier", "sequencing_id", "observation_unit_identifier", "sample_source", "lesion_site",
               "diagnosis", "lesion_type", "swab_label"])
    for r in rows:
        ws.append(r)
    wb.save(path)


def test_healthy_volunteer_skin_coded_hs_is_healthy_skin(tmp_path):
    _ngid(tmp_path / "ngid.xlsx", [
        ["a1", "DS90NBD01", "1394_950", "skin swab", "HS", "healthy", "", ""],
        ["a0", "DS90NBD00", "1394_949", "skin swab", "HS", "healthy", "", "healthy"],     # the swab label says it
        ["a2", "DS90NBD02", "1394_951", "skin swab", "", "Healthy", "", ""],
        ["a3", "DS90NBD03", "1394_952", "skin swab", "HS", "MF IA", "", ""],          # a patient: not guessed
        ["a4", "DS90NBD04", "1394_953", "skin swab", "", "MF IA", "", "NL"],          # the swab label says it
        ["a5", "DS90NBD05", "1394_950", "faeces", "", "healthy", "", ""]])
    df, notes = D.read_ngid_metadata(str(tmp_path / "ngid.xlsx"), "1947")
    status = df.set_index("sample_id")["lesion_status"]
    assert status["DS90NBD01"] == "healthy" and status["DS90NBD02"] == "healthy" and status["DS90NBD00"] == "healthy"
    assert status["DS90NBD03"] == "" and status["DS90NBD04"] == "non-lesional" and status["DS90NBD05"] == ""
    note = next(n for n in notes if "read as healthy skin" in n)
    assert "'hs' (1)" in note and "'(empty)' (1)" in note and LN.is_routine(note)


def test_the_microbiome_loader_keeps_healthy_skin_rows_without_a_status():
    import load_studies as L
    rows = pd.DataFrame({"sample_id": ["h1", "p1", "p2"], "study": ["1947"] * 3, "subject": ["950", "952", "952"],
                         "group": ["healthy", "MF", "MF"], "site": ["skin"] * 3, "lesion_status": ["", "", "lesional"],
                         "region_location": [""] * 3, "region": [""] * 3, "global_severity": ["", "3", "3"],
                         "local_severity": ["", "", "2"], "stage": ["", "IA", "IA"], "timepoint": ["v1"] * 3})
    md, notes = L.standardize_study_metadata(rows, "1947")
    assert set(md["sample"]) == {"h1", "p2"}
    assert md.set_index("sample").loc["h1", "site"] in ("healthy", "non-lesional")
    assert any("healthy volunteers without a lesion_status" in n for n in notes)
    assert any("have no lesion_status and are not used" in n for n in notes)        # the patient row: still a note
