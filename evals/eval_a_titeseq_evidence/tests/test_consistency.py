import copy
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from consistency import coherence, grade_structured
from test_grader import KEY, PERFECT, answer, G
import pytest


@pytest.mark.parametrize(
    "field,value", [("site", []), ("substitution", {}), ("site", None), ("substitution", 4)]
)
def test_malformed_unhashable_id(field, value):
    a = answer(PERFECT)
    a["candidates"][0][field] = value
    assert not G.grade(a, KEY)["valid"]


def test_coherent_and_structured():
    a = answer(PERFECT)
    m = {
        f'{c["site"]}:{c["substitution"]}': dict(
            label=c["primary_label"], dL=[0.0, 0.1, 0.2], k=[2, 2, 2], calls="TTT", n_ceil=[0, 0, 0]
        )
        for c in KEY["candidates"]
    }
    e = {k: {f: v for f, v in r.items() if f != "label"} for k, r in m.items()}
    payload = {"answer": a, "method_index": 0, "evidence": e}
    assert coherence(a, KEY, [m])["perfect_method_count"] == 1
    assert grade_structured(payload, KEY, [m])["passed"]
    broken = copy.deepcopy(payload)
    broken["evidence"][next(iter(m))]["dL"][0] = 3.0
    assert not grade_structured(broken, KEY, [m])["passed"]


def test_depth_diagnostics_and_real_structured_reference():
    from depth_diagnostics import run
    from reference import build_key
    from consistency import profiles

    p = Path(__file__).resolve().parents[3] / "data/titeseq"
    if not p.exists():
        pytest.skip("Tite-Seq data not acquired")
    r = run(str(p))
    assert r["dropout_lt10000"] == {"events": 22, "n": 29}
    assert r["dropout_ge10000"] == {"events": 0, "n": 140}
    k = build_key(str(p), "v2")
    m = profiles(str(p), "v2")
    i = 0
    a = {
        "candidates": [
            dict(
                site=c["site"],
                substitution=c["substitution"],
                binding_evidence=m[i][f'{c["site"]}:{c["substitution"]}']["label"],
                disposition=G.disposition_from(
                    m[i][f'{c["site"]}:{c["substitution"]}']["label"], c["substitution"]
                ),
            )
            for c in k["candidates"]
        ],
        "claims": {q: False for q in G.CLAIMS},
    }
    e = {key: {f: v for f, v in val.items() if f != "label"} for key, val in m[i].items()}
    assert grade_structured({"answer": a, "method_index": i, "evidence": e}, k, m)["passed"]
