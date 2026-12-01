"""studies.toml: the study and disease rules keep their rules, and the code reads them (synthetic data only)."""
import copy
from pathlib import Path

import pandas as pd

import datasets as DS
import discovery as D
import study_config as SC


def test_studies_toml_keeps_its_rules():
    assert SC.check_file() == []


def test_the_code_reads_studies_toml():
    # (when the rules moved here, the values were checked against the former hard-coded ones; hermes may now change
    # them, so only the link is tested)
    assert DS.STUDY_ID_PREFIXES == SC.id_prefixes()
    assert DS.TIMEPOINT_OVERRIDES == SC.timepoint_overrides()
    assert all(DS._override_timepoint(s, l) == tp for (s, l), tp in SC.timepoint_overrides().items())
    assert {"2230", "1947", "1806"} <= set(SC.studies())


def test_check_catches_mistakes():
    cfg = copy.deepcopy(SC.config())
    cfg["studies"]["1806"]["timepoints"]["28"] = "week four"
    cfg["studies"]["1947"]["id_prefixes"] = ["1394", "1947"]
    cfg["studies"]["2230"]["diseases"] = ["lymphoma"]
    cfg["studies"]["2230"]["owner"] = "someone"
    problems = " ".join(SC.check(cfg))
    for part in ("week four", "first prefix", "lymphoma", "owner"):
        assert part in problems, part


def test_the_text_is_searched_but_the_prefixes_are_allowed(tmp_path):
    text = SC.FILE.read_text(encoding="utf-8")
    assert SC.check_file() == []                                    # CMD00304, 1393 and 1394 are allowed
    bad = tmp_path / "studies.toml"
    bad.write_text(text + "\n# patient 12_AB, swab DS01NBD123\n", encoding="utf-8")
    problems = SC.check_file(bad)
    assert len(problems) == 2 and not any("12_AB" in p or "NBD123" in p for p in problems)


def test_a_new_study_needs_no_code(tmp_path, monkeypatch):
    text = SC.FILE.read_text(encoding="utf-8") + (
        '\n[studies.2401]\nname = "new"\ndiseases = ["psoriasis"]\nid_prefixes = ["2401", "1500"]\n'
        'timepoints = { d1 = "baseline", d29 = "follow-up" }\n')
    new = tmp_path / "studies.toml"
    new.write_text(text, encoding="utf-8")
    monkeypatch.setenv("MULTIOMICS_STUDIES", str(new))
    SC.reload()
    try:
        assert SC.check_file() == []
        assert "2401" in SC.studies()
        assert DS._override_timepoint("2401", "d29") == "follow-up"
        assert SC.study_diseases("2401") == ["psoriasis"]
    finally:
        monkeypatch.delenv("MULTIOMICS_STUDIES")
        SC.reload()


def test_groups_and_stages_come_from_the_diseases():
    assert D._derive_group_stage("2230", "IA", "") == ("MF", "IA")
    assert D._derive_group_stage("1947", "MF", "") == ("MF", "")          # the group label is not a stage
    assert D._derive_group_stage("1947", "FMF", "") == ("MF", "FMF")      # a subtype is
    assert D._derive_group_stage("1806", "psoriasis", "") == ("psoriasis", "")
    assert D._derive_group_stage("1947", "", "healthy") == ("healthy", "")
    assert D._derive_group_stage("1947", "something else", "") == ("", "")


def test_a_group_of_a_disease_the_study_does_not_have_is_fixed(tmp_path):
    pd.DataFrame({"sample_id": ["S1", "S2", "S3"], "study": ["1806"] * 3, "subject": ["903", "903", "904"],
                  "group": ["psoriasis", "MF", "unspecified"], "site": ["skin"] * 3,
                  "lesion_status": ["lesional", "non-lesional", "lesional"], "timepoint": ["0"] * 3}
                 ).to_csv(tmp_path / "meta.csv", index=False)
    combined, _, notes = D.combine_metadata([(str(tmp_path / "meta.csv"), "1806")])
    groups = dict(zip(combined["sample_id"], combined["group"]))
    assert groups == {"S1": "psoriasis", "S2": "psoriasis", "S3": "unspecified"}   # an unknown label is left alone
    assert any("a disease the study does not have" in n for n in notes)
    assert Path(SC.FILE).name == "studies.toml"
