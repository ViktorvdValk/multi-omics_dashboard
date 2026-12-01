"""The optional FAIR (ISA-Tab) copy of a new dataset: made from the synthetic demo drive, outside the repository; the
drive stays as it is, every value equals the source, and the dashboard never reads the copy."""
import hashlib
import re
import tomllib
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import fair_isa as F
import guards as G
import make_demo_data as M

ROOT = Path(__file__).resolve().parents[1]
MAPPING = ROOT / "intake" / "example" / "isa.toml"
CARD = ROOT / "intake" / "example" / "card.toml"
SECTIONS = ["ONTOLOGY SOURCE REFERENCE", "INVESTIGATION", "INVESTIGATION PUBLICATIONS", "INVESTIGATION CONTACTS",
            "STUDY", "STUDY DESIGN DESCRIPTORS", "STUDY PUBLICATIONS", "STUDY FACTORS", "STUDY ASSAYS",
            "STUDY PROTOCOLS", "STUDY CONTACTS"]


@pytest.fixture(scope="module")
def drive(tmp_path_factory):
    return Path(M.make_demo_drive(str(tmp_path_factory.mktemp("drive"))))


@pytest.fixture(scope="module")
def files(drive):
    data = next(drive.glob("CHDR1806_*/processed/energy/*blister*"))
    meta = next(drive.glob("CHDR1806_*/metadata/*blister*"))
    return data, meta


def _hashes(folder: Path) -> dict:
    return {p: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(folder.rglob("*")) if p.is_file()}


@pytest.fixture(scope="module")
def made(drive, files, tmp_path_factory):
    before = _hashes(drive)
    out = tmp_path_factory.mktemp("isa") / "blister"
    summary = F.make_isa(MAPPING, files[0], files[1], "1806", out, card_path=CARD)
    return out, summary, before


def test_the_example_mapping_and_the_vocabulary_pass_their_checks():
    assert F.check_mapping_file(MAPPING) == []
    voc = F.vocabulary()
    for name, t in voc["terms"].items():
        assert t["source"] in voc["sources"], name
        assert re.fullmatch(r"http://purl\.obolibrary\.org/obo/[A-Za-z]+_\d+", t["accession"]), name
        assert t["accession"].split("/")[-1].split("_")[0].upper() == t["source"].upper(), name


def test_check_catches_what_must_not_be_in_a_mapping():
    m = tomllib.loads(MAPPING.read_text(encoding="utf-8"))
    bad = dict(m, data=dict(m["data"], layout="wide", colour="red"))
    found = F.check_mapping(bad)
    assert any("layout" in p for p in found) and any("colour" in p for p in found)
    bad = dict(m, groups={"psoriasis": "psoriasis", "lesion_1234": "psoriasis", "healthy": "healthy"})
    assert any(p.startswith("groups:") for p in F.check_mapping(bad))
    bad = dict(m, groups={"psoriasis": "plaque psoriasis of the elbow"})
    assert any("vocabulary.toml" in p for p in F.check_mapping(bad))
    text = MAPPING.read_text(encoding="utf-8") + '\n# example sample TES0000_0001_A taken 2021-03-04\n'
    found = F.check_mapping(tomllib.loads(text), text)
    assert found and all("TES0000" not in p and "2021" not in p for p in found)    # place, never the value


def test_the_copy_is_isa_tab_and_complete(made, files):
    out, summary, _ = made
    names = sorted(p.relative_to(out).as_posix() for p in out.rglob("*") if p.is_file())
    assert names == ["PROVENANCE.tsv", "README.md", "a_1806_blister_energy_metabolism.txt",
                     "data/blister_energy_metabolism.tsv", "i_investigation.txt", "s_1806.txt"]
    inv = (out / "i_investigation.txt").read_text(encoding="utf-8").splitlines()
    assert [l for l in inv if l.isupper() and "\t" not in l] == SECTIONS
    row = {l.split("\t")[0]: l.split("\t")[1:] for l in inv}
    assert row["Study File Name"] == ["s_1806.txt"]
    assert row["Study Assay File Name"] == ["a_1806_blister_energy_metabolism.txt"]
    assert row["Study Assay Measurement Type Term Source REF"] == ["OBI"]
    assert row["Term Source Name"] == ["NCBITAXON", "UBERON", "MONDO", "OBI"]
    s = pd.read_csv(out / "s_1806.txt", sep="\t", dtype=str, keep_default_na=False)
    assert list(s.columns[:1]) == ["Source Name"] and "Sample Name" in s.columns
    assert s.columns.get_loc("Protocol REF") < s.columns.get_loc("Sample Name")
    assert set(s["Factor Value[timepoint]"]) <= {"baseline", "mid", "follow-up"}
    assert set(s["Characteristics[disease]"]) == {"psoriasis", "healthy volunteer"}
    pso = s[s["Characteristics[disease]"] == "psoriasis"]
    disease_at = s.columns.get_loc("Characteristics[disease]")       # its Term Source REF / Accession follow it
    assert set(pso.iloc[:, disease_at + 1]) == {"MONDO"}
    assert set(pso.iloc[:, disease_at + 2]) == {"http://purl.obolibrary.org/obo/MONDO_0005083"}
    assert (s["Comment[matched to metadata]"] == "yes").all() and "nan" not in s.to_numpy()
    a = pd.read_csv(next(out.glob("a_*.txt")), sep="\t", dtype=str)
    assert list(a.columns[:2]) == ["Sample Name", "Protocol REF"] and set(a["Sample Name"]) == set(s["Sample Name"])
    assert summary["samples"] == len(s) == summary["matched to metadata"]


def test_every_value_equals_the_source(made, files):
    out, _, _ = made
    src = pd.read_csv(files[0], sep="\t", dtype=str)
    feats = [c for c in src.columns if c not in ("LCAB_ID", "Subj_ID", "Sampling_time")]
    wide = src.set_index("LCAB_ID")[feats].apply(lambda c: pd.to_numeric(c.str.replace(",", "."), errors="coerce"))
    tidy = pd.read_csv(out / "data" / "blister_energy_metabolism.tsv", sep="\t", dtype={"Sample Name": str})
    back = tidy.pivot(index="Sample Name", columns="Feature", values="Value").loc[wide.index, feats]
    assert np.array_equal(back.to_numpy(float), wide.to_numpy(float), equal_nan=True)


def test_the_drive_stays_as_it_is(made, drive):
    _, _, before = made
    assert _hashes(drive) == before                    # nothing changed, moved or added on the drive


def test_never_inside_the_repository_or_next_to_the_data(files, tmp_path):
    with pytest.raises(ValueError, match="outside the repository"):
        F.make_isa(MAPPING, files[0], files[1], "1806", ROOT / "output" / "isa")
    with pytest.raises(ValueError, match="next to the source"):
        F.make_isa(MAPPING, files[0], files[1], "1806", files[0].parent / "isa")
    assert not (ROOT / "output" / "isa").exists() and not (files[0].parent / "isa").exists()


def test_the_dashboard_never_reads_the_copy():
    code = [p for p in ROOT.glob("*.py") if p.name != "fair_isa.py"] + list((ROOT / "views").glob("*.py"))
    assert code and not any(re.search(r"\bfair_isa\b|i_investigation|\bs_\d+\.txt", p.read_text(encoding="utf-8"))
                            for p in code)


def test_the_committed_files_hold_no_ids_dates_or_paths():
    for p in (MAPPING, ROOT / "vocabulary.toml"):
        assert G.text_problems(p.read_text(encoding="utf-8")) == [], p.name
