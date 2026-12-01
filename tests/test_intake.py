"""New data comes in through the drive only: a new study folder and a file of a new modality, put on the synthetic
demo drive like the existing data, are found by intake.py, which drafts a studies.toml block and a dataset card.
The drive is only read; what is printed and written holds no file names, ids or values."""
import hashlib
import tomllib
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import cards
import discovery as D
import guards as G
import intake as I
import make_demo_data as M
import study_config as SC
from views import data_setup as DSU


@pytest.fixture(scope="module")
def drive(tmp_path_factory):
    drive = Path(M.make_demo_drive(str(tmp_path_factory.mktemp("drive"))))
    src = next(drive.glob("CHDR1806_*"))
    # a new study: blister energy data and its metadata, study 4321, other subjects and sample ids
    new = drive / "CHDR4321_NEWSTUDY"
    (new / "metadata").mkdir(parents=True)
    (new / "processed" / "energy").mkdir(parents=True)
    meta = pd.read_csv(next(src.glob("metadata/*blister*")), dtype=str)
    meta["study"] = "4321"
    meta["subject"] = (meta["subject"].astype(int) + 100).astype(str)
    meta["sample_id"] = meta["sample_id"].str.replace("TES0000", "TES4321")
    meta.to_csv(new / "metadata" / "CHDR4321_blister_metadata_V1.csv", index=False)
    data = pd.read_csv(next(src.glob("processed/energy/*blister*")), sep="\t", dtype=str)
    data["LCAB_ID"] = data["LCAB_ID"].str.replace("TES0000", "TES4321")
    data["Subj_ID"] = data["Subj_ID"].str.replace(r"^9", "10", regex=True)
    data.to_csv(new / "processed" / "energy" / "CHDR4321_blister_energy_V1.txt", sep="\t", index=False)
    # a new modality in an existing study: cytokines in plasma
    pm = pd.read_csv(next(src.glob("metadata/*plasma*")), dtype=str)
    rng = np.random.default_rng(1)
    (src / "processed" / "cytokines").mkdir()
    pd.DataFrame({"LCAB_ID": pm["sample_id"], "Subj_ID": pm["subject"], "Sampling_time": pm["timepoint"],
                  **{c: np.round(rng.lognormal(1, .4, len(pm)), 2) for c in ("IL17A", "IL22", "IFNG", "TNF")}}
                 ).to_csv(src / "processed" / "cytokines" / "CHDR1806_cytokines_V1.csv", index=False)
    return drive


def _hashes(folder):
    return {p: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(folder.rglob("*")) if p.is_file()}


def test_the_drive_shows_what_is_new(drive):
    studies, _ = D.scan(str(drive))
    notes = {s.study: " ".join(s.notes) for s in studies}
    assert "not in studies.toml" in notes["4321"]
    assert all("not in studies.toml" not in notes[s] for s in SC.studies())
    unknown = [it for s in studies for it in s.items if it["modality"] == "unknown"]
    assert len(unknown) == 1 and unknown[0]["modality folder"] == "cytokines"


def test_a_new_study_on_the_drive_loads_as_it_is(drive):
    studies, _ = D.scan(str(drive))
    chosen = [it for s in studies for it in s.items if it["study"] == "4321"]
    used, _, _ = DSU.match_metadata(chosen, studies, "genus")
    b = DSU.load_bundle_drive(chosen, used, "genus")
    md = b["datasets"]["energy"].md
    assert set(md["study"]) == {"4321"} and md["group"].notna().all()
    assert set(md["timepoint"].dropna()) == {"baseline", "mid", "follow-up"}


def test_intake_drafts_the_study_block_and_the_card(drive, tmp_path):
    before = _hashes(drive)
    lines = []
    res = I.run(str(drive), write=True, intake=tmp_path, out=lines.append)
    text = "\n".join(lines)
    assert G.text_problems(text) == []                       # the report holds no file names, ids or paths
    assert "TES" not in text and "_V1" not in text
    # the studies.toml block: valid, checked, the disease from the group labels
    (study, block), = res["new studies"]
    assert study == "4321" and G.text_problems(block) == []
    cfg = SC.config()
    merged = {**cfg, "studies": {**cfg["studies"], **tomllib.loads(block)["studies"]}}
    merged["studies"]["4321"]["name"] = "new study"
    assert SC.check(merged) == []
    assert merged["studies"]["4321"]["diseases"] == ["psoriasis"]
    line = next(l for l in block.splitlines() if l.startswith("# timepoints = {"))   # commented out
    assert line.index('"0" = ') < line.index('"28" = ') < line.index('"112" = ')          # in visit order
    # the card: one per study + modality folder, with the metadata file that holds its ids
    (name, card, problems), = res["cards"]
    assert name == "1806-cytokines"
    written = (tmp_path / name / "card.toml").read_text(encoding="utf-8")
    assert G.text_problems(written) == [] and "TES" not in written
    roles = [f["role"] for f in tomllib.loads(written)["files"]]
    assert roles == ["data", "metadata"]
    assert tomllib.loads(written)["dataset"]["studies"] == ["1806"]
    assert _hashes(drive) == before                          # the drive is only read


def test_an_existing_card_is_never_overwritten(drive, tmp_path):
    I.run(str(drive), write=True, intake=tmp_path, out=lambda x: None)
    card = tmp_path / "1806-cytokines" / "card.toml"
    card.write_text(card.read_text(encoding="utf-8").replace('name = ""', 'name = "plasma cytokines"'),
                    encoding="utf-8")
    lines = []
    res = I.run(str(drive), write=True, intake=tmp_path, out=lines.append)
    assert res["cards"] == [] and len(res["existing cards"]) == 1
    assert 'name = "plasma cytokines"' in card.read_text(encoding="utf-8")
    assert any("not overwritten" in x for x in lines)
    assert sorted(p.name for p in tmp_path.iterdir()) == ["1806-cytokines"]


def test_nothing_new_on_the_plain_demo_drive(tmp_path):
    drive = M.make_demo_drive(str(tmp_path / "plain"))
    lines = []
    res = I.run(drive, write=True, intake=tmp_path / "intake", out=lines.append)
    assert res == {"new studies": [], "cards": [], "existing cards": []}
    assert lines[-1].startswith("\nNothing new") and not (tmp_path / "intake").exists()


def test_the_drafted_card_completes_into_a_valid_card(drive, tmp_path):
    I.run(str(drive), write=True, intake=tmp_path, out=lambda x: None)
    card = tomllib.loads((tmp_path / "1806-cytokines" / "card.toml").read_text(encoding="utf-8"))
    card["dataset"].update(name="plasma cytokines", modality="cytokines", kind="concentrations",
                           sample_type="plasma", description="Four cytokines in plasma.", status="complete")
    assert cards.check(card) == []
