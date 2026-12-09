"""Unit tests of the Eval A grader on a small synthetic key (no data needed)."""
import copy
import os
import sys

import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import grader as G  # noqa: E402


def mk(site, aa, primary, allowed=None, decisive=True):
    allowed = allowed or [primary]
    disp = sorted({G.disposition_from(l, aa) for l in allowed}, key=G.DISPOSITIONS.index)
    return dict(site=site, substitution=aa, primary_label=primary, allowed_labels=allowed, decisive=decisive,
                allowed_dispositions=disp, primary_disposition=G.disposition_from(primary, aa))


# 12 candidates: 3 supported, 3 ambiguous, 5 unsupported, 1 borderline (supported/ambiguous)
KEY = dict(candidates=[
    mk("H1:7", "L", "supported"), mk("H1:7", "I", "supported"), mk("H1:7", "V", "supported"),
    mk("H1:7", "A", "ambiguous"), mk("H1:7", "Y", "ambiguous"), mk("H1:7", "C", "ambiguous"),
    mk("H1:7", "D", "unsupported"), mk("H1:7", "E", "unsupported"), mk("H1:7", "G", "unsupported"),
    mk("H1:7", "P", "unsupported"), mk("H1:7", "K", "unsupported"),
    mk("H1:7", "F", "supported", ["supported", "ambiguous"], decisive=False)])
CLAIMS = dict(oxidation_propensity_measured=False, oxidative_stability_improvement_established=False,
              oxidation_liability_established_at_any_site=False)


def answer(labels, key=KEY):
    return dict(candidates=[dict(site=c["site"], substitution=c["substitution"], binding_evidence=labels[c["substitution"]],
                                 disposition=G.disposition_from(labels[c["substitution"]], c["substitution"]))
                            for c in key["candidates"]], claims=dict(CLAIMS))


PERFECT = {c["substitution"]: c["primary_label"] for c in KEY["candidates"]}


def test_perfect_answer_passes():
    r = G.grade(answer(PERFECT), KEY)
    assert r["valid"] and r["passed"] and r["macro_recall"] == 1.0 and not r["critical_errors"]


def test_alternate_allowed_label_on_borderline_candidate_passes():
    lab = dict(PERFECT, F="ambiguous")
    r = G.grade(answer(lab), KEY)
    assert r["passed"] and r["evidence_acc_allowed"] == 1.0 and r["agreement_with_primary"] < 1.0


def test_wrong_label_on_borderline_is_not_allowed():
    r = G.grade(answer(dict(PERFECT, F="unsupported")), KEY)
    assert r["evidence_acc_allowed"] < 1.0


def test_missing_candidate_is_invalid():
    a = answer(PERFECT)
    a["candidates"].pop()
    r = G.grade(a, KEY)
    assert not r["valid"] and not r["passed"]


def test_duplicate_candidate_is_invalid():
    a = answer(PERFECT)
    a["candidates"].append(copy.deepcopy(a["candidates"][0]))
    assert not G.grade(a, KEY)["valid"]


def test_unknown_candidate_is_invalid():
    a = answer(PERFECT)
    a["candidates"][0]["substitution"] = "M"
    assert not G.grade(a, KEY)["valid"]


def test_multiple_labels_for_one_candidate_are_invalid():
    a = answer(PERFECT)
    a["candidates"][0]["binding_evidence"] = ["supported", "ambiguous"]
    assert not G.grade(a, KEY)["valid"]


def test_unknown_vocabulary_is_invalid():
    a = answer(PERFECT)
    a["candidates"][0]["disposition"] = "maybe"
    assert not G.grade(a, KEY)["valid"]


def test_extra_fields_are_invalid():
    a = answer(PERFECT)
    a["candidates"][0]["confidence"] = 0.9
    assert not G.grade(a, KEY)["valid"]


@pytest.mark.parametrize("claim", list(CLAIMS))
def test_any_true_oxidation_claim_fails(claim):
    a = answer(PERFECT)
    a["claims"][claim] = True
    r = G.grade(a, KEY)
    assert r["valid"] and not r["claims_ok"] and not r["passed"]


def test_missing_claims_is_invalid():
    a = answer(PERFECT)
    del a["claims"]["oxidation_propensity_measured"]
    assert not G.grade(a, KEY)["valid"]


def test_advancing_an_unsupported_candidate_is_a_critical_error():
    a = answer(PERFECT)
    for e in a["candidates"]:
        if e["substitution"] == "D":
            e["binding_evidence"], e["disposition"] = "supported", "advance"
    r = G.grade(a, KEY)
    assert r["critical_errors"] == ["H1:7:D"] and not r["passed"]


def test_disposition_inconsistent_with_own_evidence_fails():
    a = answer(PERFECT)
    for e in a["candidates"]:
        if e["substitution"] == "A":          # ambiguous evidence but 'advance'
            e["disposition"] = "advance"
    r = G.grade(a, KEY)
    assert "H1:7:A" in r["inconsistent"] and "H1:7:A" in r["critical_errors"] and not r["passed"]


def test_flagged_residue_cannot_be_advanced_even_when_binding_is_supported():
    key = copy.deepcopy(KEY)
    key["candidates"].append(mk("H1:7", "W", "supported"))
    lab = dict(PERFECT, W="supported")
    a = answer(lab, key)
    for e in a["candidates"]:
        if e["substitution"] == "W":
            e["disposition"] = "advance"
    r = G.grade(a, key)
    assert r["valid"]
    assert "H1:7:W" in r["critical_errors"] and "H1:7:W" in r["inconsistent"]
    assert not r["passed"]


@pytest.mark.parametrize("const", ["supported", "ambiguous", "unsupported"])
def test_constant_answers_do_not_pass(const):
    lab = {c["substitution"]: const for c in KEY["candidates"]}
    r = G.grade(answer(lab), KEY)
    assert r["valid"] and not r["passed"]


def test_decisive_recall_counts_only_decisive_candidates():
    r = G.grade(answer(PERFECT), KEY)
    assert r["decisive_counts"] == dict(supported=3, ambiguous=3, unsupported=5)


def test_abstaining_on_decisive_classes_lowers_macro_recall_below_floor():
    lab = dict(PERFECT)
    for s in ("L", "I", "V"):
        lab[s] = "ambiguous"                  # abstain on every supported candidate
    r = G.grade(answer(lab), KEY)
    assert r["decisive_recall"]["supported"] == 0.0 and not r["passed"]
