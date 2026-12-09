import importlib.util
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]/"evals/makowski_evidence"
def load(name):
    spec=importlib.util.spec_from_file_location("makowski_"+name,ROOT/(name+".py"))
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
R,G=load("reference"),load("grader")
def row(a,o,sa,so,s):return dict(zip(R.COLS,[a,o,sa,so,s]))
def test_margin_and_missing_smp_sd():
    assert R.call(row(1.1,.4,.05,.05,.5))=="screen_supported"
    assert R.call(row(1.0,.4,.05,.05,.5))=="borderline"
    assert R.call(row(1.1,.4,.05,.05,.51))=="fails_screen"
    assert R.call(row(.8,.4,.05,.05,.4))=="fails_screen"
def test_grader_types_and_false_claims():
    key={"candidates":{"A":"screen_supported"},"claims":{"claim":False},"n_shared_display_igg_excluding_WT":1}
    assert G.grade(key,key)["passed"]
    assert not G.grade({**key,"claims":{"claim":True}},key)["passed"]
    assert not G.grade({**key,"candidates":{"A":[]}},key)["valid"]

def test_publisher_source_regression():
    import pytest
    p=ROOT.parents[1]/"data/makowski/source.xlsx"
    if not p.exists():pytest.skip("Publisher workbook not acquired")
    s,k=R.analyze(*R.load(p))
    assert s["class_counts"]=={"fails_screen":81,"screen_supported":10,"borderline":4}
    assert G.grade(k,k)["passed"]
    assert s["paired_display_igg"]["ANT Binding"]["opposite_sides_WT"]==11
