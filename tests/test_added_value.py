"""added_value.py and the page 'Overlap & added value': synthetic blocks with a known structure (shared signal,
signal of one block only, no signal). Synthetic data only."""
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

import added_value as AV


@dataclass
class Block:                                   # the parts of datasets.Dataset that added_value uses
    name: str
    label: str
    kind: str
    mat: pd.DataFrame
    md: pd.DataFrame
    notes: list = field(default_factory=list)


def blocks(scenario: str, n_pat: int = 36, seed: int = 1):
    """Two studies (1947 MF, 1806 psoriasis), baseline and follow-up, lesional and non-lesional skin, plus healthy
    volunteers. 'adds': a latent factor in both blocks plus a factor (and the response) in the microbiome only;
    local severity = shared factor + the microbiome's own. 'shared': the microbiome follows the ceramides as
    measured (no information of its own); local severity = shared factor."""
    rng = np.random.default_rng(seed)
    rows = []
    resp = {}
    for i in range(n_pat):
        study, group = ("1947", "MF") if i % 2 else ("1806", "psoriasis")
        resp[i] = rng.random() < 0.5
        base_sev = rng.uniform(10, 40)
        for tp in ("baseline", "follow-up"):
            glob = base_sev * (0.2 if (tp == "follow-up" and resp[i]) else 0.95 if tp == "follow-up" else 1.0)
            for site in ("lesional", "non-lesional"):
                rows.append({"study": study, "patient": f"{study}-{i:03d}", "group": group, "site": site,
                             "skin_type": "dry", "timepoint": tp, "global_severity": glob,
                             "local_severity": np.nan, "lesion_rank": 1.0 if site == "lesional" else np.nan})
    for j in range(6):
        rows.append({"study": "1947", "patient": f"1947-H{j}", "group": "healthy", "site": "healthy",
                     "skin_type": "dry", "timepoint": "baseline", "global_severity": np.nan,
                     "local_severity": np.nan, "lesion_rank": np.nan})
    md = pd.DataFrame(rows)
    md.index = [f"s{i}" for i in range(len(md))]
    n = len(md)
    les = md["site"].eq("lesional").values.astype(float)
    shared = rng.normal(size=n) + 1.0 * les
    own_b = rng.normal(size=n)
    resp_b = np.array([1.0 if resp.get(int(p.split("-")[1]) if p.split("-")[1].isdigit() else -1, False) else 0.0
                       for p in md["patient"]])
    local = 4 + shared + (1.2 * own_b if scenario == "adds" else 0) + 0.4 * rng.normal(size=n)
    md.loc[md["site"].eq("lesional"), "local_severity"] = np.round(local[les == 1], 1)
    wa = rng.normal(size=30)
    wb, wo = rng.normal(size=40), rng.normal(size=40)
    A = np.exp(0.6 * np.outer(shared, wa) + 0.5 * rng.normal(size=(n, 30)) + 3)
    if scenario == "adds":
        logit_b = 0.6 * np.outer(shared, wb) + 0.6 * np.outer(own_b + 1.5 * resp_b, wo) + 0.5 * rng.normal(size=(n, 40))
    else:                                     # the microbiome follows the ceramides as measured: nothing of its own
        la = np.log(A) - np.log(A).mean(0)
        logit_b = la @ rng.normal(size=(30, 40)) / 6 + 0.5 * rng.normal(size=(n, 40))
    B = np.exp(logit_b)
    B = np.round(B / B.sum(1, keepdims=True) * 5000)
    a = Block("ceramides", "Ceramides", "abundance",
              pd.DataFrame(A, index=md.index, columns=[f"CER[NS] C{40 + i}" if i < 15 else f"CER[NP] C{40 + i}"
                                                       for i in range(30)]), md.copy())
    b = Block("skin", "Skin microbiome", "compositional",
              pd.DataFrame(B, index=md.index, columns=[f"Genus{i}" for i in range(40)]), md.copy())
    return a, b


def test_matching_and_outcome_rows():
    a, b = blocks("adds")
    m, notes = AV.match(a, b)
    assert len(m) == len(a.md) and not notes
    rows, y, _ = AV.outcome_rows(m, "local severity", a)
    assert (rows["site"] == "lesional").all() and y.notna().all() and len(rows) == 72
    rows, y, _ = AV.outcome_rows(m, "lesional vs non-lesional", a)
    assert set(y) == {0.0, 1.0} and rows.groupby("pair")["site"].nunique().eq(2).all()
    assert not rows["group"].str.lower().eq("healthy").any()
    rows, y, notes = AV.outcome_rows(m, "response", a)
    assert rows["timepoint"].eq("baseline").all() and rows["patient"].is_unique and set(y) == {0.0, 1.0}
    rows, y, _ = AV.outcome_rows(m, "global severity", a)
    assert rows["site"].eq("lesional").all() and rows.groupby(["patient", "timepoint"]).size().eq(1).all()


def test_features_are_log_ratios():
    a, b = blocks("adds")
    Xb = AV.block_features(b, b.md.index[:20])
    assert np.allclose(Xb.mean(axis=1), 0) and Xb.notna().all().all()
    Xa = AV.block_features(a, a.md.index[:20], "classes")
    assert list(Xa.columns) == ["NP", "NS"] and np.allclose(Xa.sum(axis=1), 0)


def test_folds_keep_patients_together_and_cover_studies():
    a, b = blocks("adds")
    m, _ = AV.match(a, b)
    rows, _, _ = AV.outcome_rows(m, "local severity", a)
    f = AV.folds(rows, 5, 0)
    assert rows.assign(f=f).groupby("patient")["f"].nunique().eq(1).all()
    assert rows.assign(f=f).groupby("f")["study"].nunique().eq(2).all()


def test_microbiome_beyond_ceramides_is_found_when_it_is_there():
    res = AV.run(*blocks("adds"), outcomes=["local severity"], n_perm=49, repeats=2)
    s = res["summary"].set_index("outcome").loc["local severity"]
    assert s["R2 B"] > s["R2 A"] > 0.1
    assert s["unique B"] > 0.15 and s["shared"] > 0.05
    assert s["R2 B beyond A"] > 0.2 and s["p B beyond A"] < 0.05
    assert s["p A beyond B"] > 0.05


def test_no_added_value_when_the_microbiome_only_shares():
    res = AV.run(*blocks("shared", seed=2), outcomes=["local severity"], n_perm=49, repeats=2)
    s = res["summary"].set_index("outcome").loc["local severity"]
    assert s["R2 A"] > 0.2 and s["shared"] > 0.1
    assert s["unique B"] < 0.1 and s["R2 B beyond A"] < 0.1


def test_every_outcome_runs_and_the_paired_one_uses_within_pair_labels():
    res = AV.run(*blocks("adds", seed=3), n_perm=19, repeats=1)
    assert set(res["summary"]["outcome"]) == set(AV.OUTCOMES)
    s = res["summary"].set_index("outcome")
    assert s.loc["lesional vs non-lesional", "AUC A+B"] > 0.8               # lesional skin is shifted in both
    assert s.loc["response", "AUC B"] > 0.6                                   # response is in the microbiome
    assert {"lesional", "non-lesional"} <= set(res["redundancy"])
    assert res["redundancy"]["lesional"]["B from A"]["R2"] > 0               # the shared factor


def test_permutations_move_whole_patients_or_swap_pairs():
    a, b = blocks("adds")
    m, _ = AV.match(a, b)
    rows, _, _ = AV.outcome_rows(m, "local severity", a)
    p = AV.permuter(rows, "local severity", np.random.default_rng(0))()
    moved = rows["patient"].values[p]
    assert pd.Series(moved).groupby(rows["patient"].values).nunique().eq(1).all()
    assert (rows["study"].values[p] == rows["study"].values).all()
    rows, _, _ = AV.outcome_rows(m, "lesional vs non-lesional", a)
    p = AV.permuter(rows, "lesional vs non-lesional", np.random.default_rng(0))()
    assert (rows["pair"].values[p] == rows["pair"].values).all()


def test_pictures_of_the_residual():
    a, b = blocks("adds")
    res = AV.run(a, b, outcomes=["local severity"], n_perm=19, repeats=1)
    det = res["detail"]["local severity"]
    r = det["beyond"]["B beyond A"]["residual"]
    coords, var = AV.pcoa_b(det["Xb"])
    assert coords.shape == (len(r), 2) and 0 < var.sum() <= 1
    arr = AV.arrow(coords, r, det["rows"], "local severity", n_perm=19)
    assert np.isclose(np.linalg.norm(arr["direction"]), 1)
    rda = AV.partial_rda(det["Xb"], r, det["rows"], "local severity", n_perm=49)
    assert rda["R2"] > 0 and rda["p"] < 0.1 and len(rda["loadings"]) == det["Xb"].shape[1]
    tab = AV.stability(det["beyond"]["B beyond A"]["coef"], det["features B"])
    assert tab["same sign"].between(0, 1).all() and len(tab) == 15


def test_the_page_renders(tmp_path):
    from streamlit.testing.v1 import AppTest
    a, b = blocks("adds", seed=4)
    at = AppTest.from_string("from views import overlap\noverlap.render()", default_timeout=600)
    at.session_state["bundle"] = {"datasets": {"ceramides": a, "skin": b}}
    at.run()
    assert not at.exception, [str(e.value) for e in at.exception]
    at.number_input(key="ov_perm").set_value(9)
    at.number_input(key="ov_rep").set_value(1)
    at.button(key="ov_run").click()
    at.run()
    assert not at.exception, [str(e.value) for e in at.exception]
    for o in at.selectbox(key="ov_detail").options:
        at.selectbox(key="ov_detail").set_value(o)
        at.run()
        at.radio(key="ov_order").set_value(at.radio(key="ov_order").options[1])
        at.run()
        assert not at.exception, (o, [str(e.value) for e in at.exception])
