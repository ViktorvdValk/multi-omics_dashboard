"""Data setup: temporary metadata files (synthetic data only)."""
import tempfile

import make_demo_data
from views import data_setup as DSU


class Upload:                                   # what st.file_uploader returns, as far as load_bundle uses it
    def __init__(self, path):
        self.name, self._data = path.name, path.read_bytes()

    def getvalue(self):
        return self._data


def test_uploaded_metadata_is_not_left_on_disk(tmp_path, monkeypatch):
    demo = tmp_path / "demo"
    make_demo_data.main(str(demo))
    temp = tmp_path / "temp"
    temp.mkdir()
    monkeypatch.setattr(tempfile, "tempdir", str(temp))       # where NamedTemporaryFile writes
    bundle = DSU.load_bundle("", "", "genus", str(demo / "ceramides_long.csv"), "", "",
                             Upload(demo / "meta_data_all3_new.csv"))
    assert list(temp.iterdir()) == []                         # the temporary copy is deleted
    assert bundle["metadata_ref"] is not None and "ceramides" in bundle["datasets"]
    assert bundle["metadata_label"] == "meta_data_all3_new.csv"
    assert len(DSU.score_check(bundle["datasets"], bundle["metadata_file"]))   # the check still works
