"""Dataset cards: drafted from the synthetic demo drive, they hold no ids or values and pass their check."""
import copy
import re
import tomllib
from pathlib import Path

import pytest

import cards
import guards as G
import make_demo_data as M

ROOT = Path(__file__).resolve().parents[1]
# shapes of the demo drive's made-up ids, which must never appear in a card
ID_TEXT = re.compile(r"DS\d+NBD\d+|TES\d+_\d+|\b9\d\d_[A-Z]{2}\b|\b1393_\d|\b1394_\d|CMD\d+_|CER-\d")


@pytest.fixture(scope="module")
def drive(tmp_path_factory):
    return Path(M.make_demo_drive(str(tmp_path_factory.mktemp("drive"))))


def _cards(drive):
    for data in sorted(drive.glob("CHDR*/processed/*/*")):
        meta = sorted(drive.glob(f"{data.parts[-4]}/metadata/*{data.stem.split('_')[1]}*"))
        files = [(str(data), None, "data")]
        for m in meta:
            files.append((str(m), "Sample - NGID" if m.suffix == ".xlsx" else None, "metadata"))
        yield data.name, cards.draft(files)


def test_every_demo_file_gives_a_card_without_ids(drive):
    n = 0
    for name, card in _cards(drive):
        text = cards.to_toml(card)
        assert G.text_problems(text) == [], name
        assert cards.check(card) == [], name
        assert not ID_TEXT.search(text), name
        assert tomllib.loads(text)["files"], name
        n += 1
    assert n >= 10


def test_the_draft_finds_layout_roles_and_labels(drive):
    files = [(str(next(drive.glob("CHDR1806_*/processed/energy/*blister*"))), None, "data")]
    card = cards.draft(files)
    f = card["files"][0]
    roles = {c["name"]: c["role"] for c in f["columns"]}
    assert roles["Sampling_time"] == "timepoint" and roles["Subj_ID"] == "subject" and roles["Succinate"] == "measurement"
    tp = next(c for c in f["columns"] if c["name"] == "Sampling_time")
    assert "nvt" in tp["labels"] and f["decimal"] == "comma" and f["layout"] == "wide"
    assert card["dataset"]["studies"] == ["1806"] and f["location"] == "processed/energy"
    subj = next(c for c in f["columns"] if c["name"] == "Subj_ID")
    assert "labels" not in subj and subj["shape"] == "###_AA"
    tree = cards.draft([(str(next(drive.glob("CHDR2230_*/processed/microbiome/*skin*"))), None, "data")])
    assert tree["files"][0]["layout"] == "taxonomy tree (Biotaviz)"
    assert any(g["shape"] == "AA##AAA###" for g in tree["files"][0]["column_groups"])


def test_check_catches_what_must_not_leave(drive):
    card = cards.draft([(str(next(drive.glob("CHDR1806_*/processed/energy/*blister*"))), None, "data")])
    bad = copy.deepcopy(card)
    cols = bad["files"][0]["columns"]
    cols[0]["name"] = "DS01NBD123"                                   # an id as a column name
    next(c for c in cols if c["role"] == "subject")["labels"] = ["901", "902"]   # patient numbers listed
    bad["files"][0]["rows"] = 113                                    # not rounded
    next(c for c in cols if c["role"] == "subject")["shape"] = "901_AB"
    problems = " ".join(cards.check(bad))
    for part in ("looks like an id", "labels are listed only", "rows is not rounded", "shape holds"):
        assert part in problems, part
    assert "901" not in problems and "DS01" not in problems


def test_a_complete_card_needs_its_fields(drive):
    card = cards.draft([(str(next(drive.glob("CHDR1806_*/processed/energy/*blister*"))), None, "data")])
    card["dataset"]["status"] = "complete"
    problems = " ".join(cards.check(card))
    assert "dataset.name is empty" in problems and "dataset.kind is empty" in problems


def test_the_example_card_passes():
    assert cards.check_file(ROOT / "intake" / "example" / "card.toml") == []
