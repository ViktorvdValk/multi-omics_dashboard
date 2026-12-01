"""The paired lesional vs non-lesional PERMANOVA uses patients' lesional and non-lesional samples only."""
import itertools

import numpy as np
import pandas as pd

import skin_engine as E


def test_healthy_samples_are_not_counted_as_lesional():
    rows = []
    for i in range(5):
        for site in ("lesional", "non-lesional"):
            rows.append({"patient": f"2230|{i}", "site": site, "severity": "ib", "group": "MF"})
    for i in range(3):
        rows.append({"patient": f"2230|h{i}", "site": "healthy", "severity": "healthy", "group": "healthy"})
    mb = pd.DataFrame(rows).assign(study="2230", timepoint="baseline", healthy_match="", skin_type=np.nan)
    mb.index = [f"s{i}" for i in range(len(mb))]
    x = np.random.default_rng(0).normal(size=(len(mb), 4))
    D = np.sqrt(((x[:, None, :] - x[None, :, :]) ** 2).sum(-1))
    S = E.Settings(n_perm=19, permdisp=False)
    rows = E.beta_tests({"euclidean": D}, mb, "pooled", "severity", ["healthy", "ib"], True, [], None, S,
                        itertools.count(1))
    site = [r for r in rows if r["kind"] == "site_overall"]
    assert site and site[0]["n"] == 10                       # 5 patients x (lesional + non-lesional), no healthy
