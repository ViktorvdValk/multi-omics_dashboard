"""Scanning the data drive (synthetic folders only)."""
import discovery as D


def test_biom_files_are_not_listed(tmp_path):
    study = tmp_path / "CHDR1806_TEST"
    (study / "metadata").mkdir(parents=True)
    (study / "processed" / "microbiome").mkdir(parents=True)
    (study / "metadata" / "meta.csv").write_text("sample_id,study\nX1,1806\n")
    (study / "processed" / "microbiome" / "emu_1806_skin.biom").write_bytes(b"not used")
    studies, _ = D.scan(str(tmp_path))
    assert [s.study for s in studies] == ["1806"]
    assert studies[0].items == []
    assert [p.name for p in studies[0].metadata] == ["meta.csv"]
