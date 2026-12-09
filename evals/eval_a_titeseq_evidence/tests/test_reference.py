"""Unit tests of the reference-analysis functions on synthetic data (no downloaded data needed)."""
import math
import os
import sys

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import reference as R  # noqa: E402

T = R.T


def test_threshold_is_five_fold():
    assert T == pytest.approx(math.log10(5))


# ------------------------------------------------------------------ classification logic
def cls(dl, k=(4, 4, 4), s=(0.1, 0.1, 0.1), members=4, z=1.645, scale="sqrtk"):
    return R.classify_candidate(list(dl), list(k), list(s), members, z=z, scale=scale)


def test_clear_retention_is_supported():
    assert cls([0.0, 0.1, 0.05])[0] == "supported"


def test_clear_loss_is_unsupported():
    assert cls([2.0, 3.0, 4.0])[0] == "unsupported"


def test_one_failing_replicate_is_ambiguous():
    assert cls([0.1, 0.1, 2.0])[0] == "ambiguous"


def test_margin_makes_borderline_replicate_indeterminate():
    # dL = 0.62 is below T = 0.699 by 0.08; with u = 0.1/2 = 0.05 and z = 1.645 the upper bound 0.70 exceeds T
    lab, calls = cls([0.62, 0.0, 0.0], k=(4, 4, 4))
    assert calls[0] == "X" and lab == "ambiguous"
    # without a margin the same data are supported
    assert cls([0.62, 0.0, 0.0], z=0.0)[0] == "supported"


def test_noise_scaling_choice_changes_borderline_call():
    dl = [0.50, 0.0, 0.0]
    assert cls(dl, k=(9, 9, 9), scale="sqrtk")[0] == "supported"      # u = 0.033
    assert cls(dl, k=(9, 9, 9), scale="one", s=(0.2, 0.1, 0.1))[0] == "ambiguous"   # u = 0.2 -> 0.50 + 0.33 > T


def test_loss_exactly_at_threshold_is_retained_without_margin():
    assert cls([T, T, T], z=0.0)[0] == "supported"
    assert cls([T + 1e-9, T, T], z=0.0)[0] == "ambiguous"


def test_single_library_member_is_never_decisive():
    assert cls([0.0, 0.0, 0.0], members=1)[0] == "ambiguous"
    assert cls([3.0, 3.0, 3.0], members=1)[0] == "ambiguous"


def test_improved_binding_counts_as_retained():
    assert cls([-0.8, -0.6, -0.5])[0] == "supported"


# ------------------------------------------------------------------ disposition precedence
@pytest.mark.parametrize("label,aa,expected", [
    ("supported", "L", "advance"), ("supported", "C", "not_advanceable_liability"),
    ("supported", "W", "not_advanceable_liability"), ("supported", "M", "not_advanceable_liability"),
    ("ambiguous", "L", "confirm_first"), ("ambiguous", "C", "not_advanceable_liability"),
    ("unsupported", "C", "exclude"), ("unsupported", "L", "exclude")])
def test_disposition_precedence(label, aa, expected):
    assert R.disposition(label, aa) == expected


# ------------------------------------------------------------------ loading, censoring, WT reference
def synth(tmp_path, wt_kd=1e-9, n_wt=12, extra=None, dup=False, bad_kd=False):
    """Three replicates; WT synonymous members (identical aa) with small spread, plus extra rows."""
    rng = np.random.default_rng(0)
    for r in (1, 2, 3):
        rows = []
        for i in range(n_wt):
            rows.append(dict(CDR1H=f"wt1_{i}", CDR3H=f"wt3_{i}", CDR1H_AA=R.WT1, CDR3H_AA=R.WT3,
                             fit_KD=wt_kd * 10 ** rng.normal(0, 0.05), fit_KD_sigma=0.1))
        for e in (extra or []):
            rows.append(dict(e))
        if dup:
            rows.append(dict(rows[0]))
        if bad_kd:
            rows[0]["fit_KD"] = 0.0
        pd.DataFrame(rows).to_csv(tmp_path / f"replicate_{r}.csv", index=False)
    return str(tmp_path)


def single(site_aa, nt, kd, pos=6, window=1):
    aa1 = R.WT1[:pos] + site_aa + R.WT1[pos + 1:] if window == 1 else R.WT1
    aa3 = R.WT3 if window == 1 else R.WT3[:pos] + site_aa + R.WT3[pos + 1:]
    return dict(CDR1H=f"{nt}_1", CDR3H=f"{nt}_3", CDR1H_AA=aa1, CDR3H_AA=aa3, fit_KD=kd, fit_KD_sigma=0.1)


def test_wt_reference_and_censor_flags(tmp_path):
    extra = [single("L", "a", 2e-9), single("K", "b", 1e-5), single("F", "c", 10 ** -9.5)]
    long = R.load_long(synth(tmp_path, extra=extra))
    ref = R.wt_reference(long)
    assert list(ref.index) == [1, 2, 3] and (ref.n == 12).all()
    assert abs(ref.W[1] - (-9.0)) < 0.1
    cod = R.codon_table(long, ref)
    k = cod[cod.aa == "K"].iloc[0]
    assert k.ceil and not k.floor
    f = cod[cod.aa == "F"].iloc[0]
    assert f.floor and not f.ceil
    assert cod[cod.aa == "L"].iloc[0].dL == pytest.approx(math.log10(2e-9) - ref.W[1], abs=0.2)


def test_double_mutants_and_other_positions_are_not_candidates(tmp_path):
    dbl = dict(single("L", "d", 1e-9), CDR3H_AA=R.WT3[:3] + "A" + R.WT3[4:])          # also mutated in the other window
    off = dict(single("L", "e", 1e-9, pos=2))                                           # position 3, not a candidate site
    long = R.load_long(synth(tmp_path, extra=[dbl, off, single("L", "ok", 1e-9)]))
    cod = R.codon_table(long, R.wt_reference(long))
    assert set(cod.nt1.unique()) == {"ok_1"}


def test_stop_codons_and_malformed_sequences_are_dropped(tmp_path):
    bad = [dict(single("L", "s", 1e-9), CDR1H_AA=R.WT1[:6] + "*" + R.WT1[7:]),
           dict(single("L", "t", 1e-9), CDR1H_AA=R.WT1[:-1])]
    long = R.load_long(synth(tmp_path, extra=bad))
    assert not long.nt_dummy.any() if "nt_dummy" in long else True
    assert not long.CDR1H.isin(["s_1", "t_1"]).any()


def test_duplicate_rows_and_nonpositive_kd_are_rejected(tmp_path):
    with pytest.raises(ValueError):
        R.load_long(synth(tmp_path, dup=True))
    with pytest.raises(ValueError):
        R.load_long(synth(tmp_path, bad_kd=True))


def test_too_few_wt_members_is_rejected(tmp_path):
    long = R.load_long(synth(tmp_path, n_wt=5))
    with pytest.raises(ValueError):
        R.wt_reference(long)


def test_codon_median_and_member_count_ignore_replicates(tmp_path):
    extra = [single("T", "a", 1e-9), single("T", "b", 1e-9), single("T", "c", 1e-5)]   # 3 codons; one at the ceiling
    long = R.load_long(synth(tmp_path, extra=extra))
    ref = R.wt_reference(long)
    cod = R.codon_table(long, ref)
    assert R.n_members(cod)[("H1:7", "T")] == 3                    # 3 library members, not 9 replicate rows
    s = R.replicate_summary(cod, "median")
    assert (s.k == 3).all() and (s.n_ceil == 1).all()
    assert (s.dL < 0.3).all()                                       # median ignores the single ceiling codon
    m = R.replicate_summary(cod, "mean")
    assert (m.dL > 1.0).all()                                       # the mean does not


def test_sensitivity_family_is_spec_compliant_only():
    assert all(c["z"] >= 1.28 for c in R.FAMILY) and all(c["agg"] == "median" for c in R.FAMILY)
    assert R.PRIMARY in [dict(agg=c["agg"], z=c["z"], scale=c["scale"]) for c in R.FAMILY]


# ------------------------------------------------------------------ v2: read depth, WT-neighbour members, missing replicates
REF = pd.DataFrame({"W": [0.0, 0.0, 0.0], "s": [0.1, 0.1, 0.1], "n": [34, 34, 34]}, index=[1, 2, 3])


def cod_rows(members, reps=(1, 2, 3), site="H1:7", aa="L"):
    """members: list of (name, dL, depth, near); one row per member and replicate."""
    return pd.DataFrame([dict(site=site, aa=aa, nt1=f"{n}_1", nt3=f"{n}_3", rep=r, L=-9.0 + dl, dL=dl, ceil=dl > 3.5,
                              floor=False, depth=depth, near=near) for (n, dl, depth, near) in members for r in reps])


def run(cod, **kw):
    cfg = dict(agg="median", z=1.645, scale="sqrtk")
    cfg.update(kw)
    return R.run_analysis(cod, REF, **cfg)[("H1:7", "L")]


def test_depth_filter_drops_shallow_members_and_needs_two_members():
    cod = cod_rows([("a", 4.0, 800, False), ("b", 0.0, 50000, False)])
    assert run(cod)["label"] == "unsupported"                   # no filter: median over a dropout-like and a deep member
    r = run(cod, min_depth=5000)
    assert r["k"] == [1, 1, 1] and r["label"] == "ambiguous"    # one informative member is never decisive


def test_all_members_below_depth_gives_unresolved_replicates():
    r = run(cod_rows([("a", 4.0, 800, False), ("b", 4.0, 900, False)]), min_depth=5000)
    assert r["k"] == [0, 0, 0] and r["calls"] == "XXX" and r["label"] == "ambiguous" and r["dL"] == [None] * 3


def test_depth_unknown_is_not_filtered():
    cod = cod_rows([("a", 0.0, np.inf, False), ("b", 0.1, np.inf, False)])
    assert run(cod, min_depth=10 ** 9)["label"] == "supported"


def test_near_wt_members_are_dropped_when_a_clean_member_remains():
    cod = cod_rows([("a", 0.0, 20000, False), ("b", 0.1, 20000, False), ("c", 3.0, 40000, True)])
    assert run(cod)["k"] == [3, 3, 3]
    r = run(cod, handle_near=True)
    assert r["k"] == [2, 2, 2] and r["label"] == "supported"


def test_candidate_with_only_near_wt_members_cannot_be_supported():
    cod = cod_rows([("a", 0.0, 20000, True), ("b", 0.1, 30000, True)])
    assert run(cod)["label"] == "supported"
    assert run(cod, handle_near=True)["label"] == "ambiguous"
    lost = cod_rows([("a", 3.0, 20000, True), ("b", 3.0, 30000, True)])
    assert run(lost, handle_near=True)["label"] == "unsupported"      # the cap applies to 'supported' only


def test_near_handling_follows_the_depth_filter():
    # the only clean member is shallow: after the depth filter the deep members are all near-WT
    cod = cod_rows([("a", 4.0, 900, False), ("b", 0.0, 30000, True), ("c", 0.1, 30000, True)])
    assert run(cod, min_depth=5000, handle_near=True)["label"] == "ambiguous"


def test_missing_replicate_is_unresolved():
    cod = cod_rows([("a", 0.0, 20000, False), ("b", 0.0, 20000, False)], reps=(1, 2))
    r = run(cod)
    assert r["calls"] == "TTX" and r["label"] == "ambiguous" and r["k"] == [2, 2, 0]


def test_v2_family_contains_primary_and_v1_analyses():
    assert R.PRIMARY_V2 in R.FAMILY_V2 and len(R.FAMILY_V2) == 36
    for c in R.FAMILY:
        assert dict(c, min_depth=0, handle_near=False) in R.FAMILY_V2
    assert all(c["agg"] == "median" and c["z"] >= 1.28 for c in R.FAMILY_V2)


def write_depth_files(tmp_path, clone_by_rep):
    for r in (1, 2, 3):
        rows = []
        for i in range(12):
            d = 10 ** 7 if i == clone_by_rep[r] else 10 ** 5
            rows.append(dict(CDR1H=f"wt1_{i}", CDR3H=f"wt3_{i}", CDR1H_AA=R.WT1, CDR3H_AA=R.WT3, fit_KD=1e-9,
                             fit_KD_sigma=0.1, fluorescein0bin0=d, fluorescein0bin1=1, fluorescein1bin3=2))
        pd.DataFrame(rows).to_csv(tmp_path / f"replicate_{r}.csv", index=False)
    return str(tmp_path)


def test_depth_is_the_sum_of_titration_bin_counts(tmp_path):
    long = R.load_long(write_depth_files(tmp_path, {1: 0, 2: 0, 3: 0}))
    assert long.depth.max() == 10 ** 7 + 3 and long.depth.min() == 10 ** 5 + 3


def test_wt_clone_must_be_the_same_in_every_replicate(tmp_path):
    long = R.load_long(write_depth_files(tmp_path, {1: 0, 2: 0, 3: 0}))
    ref = R.wt_reference(long)
    assert R.codon_table(long, ref).empty                         # consistent clone: no candidates, no error
    long2 = R.load_long(write_depth_files(tmp_path, {1: 0, 2: 5, 3: 0}))
    with pytest.raises(ValueError):
        R.codon_table(long2, R.wt_reference(long2))


def test_near_flag_is_one_nucleotide_from_the_abundant_clone(tmp_path):
    for r in (1, 2, 3):
        rows = [dict(CDR1H="AAAAAA", CDR3H="CCCCCC", CDR1H_AA=R.WT1, CDR3H_AA=R.WT3, fit_KD=1e-9, fit_KD_sigma=0.1,
                     fluorescein0bin0=10 ** 7) for _ in range(1)]
        rows += [dict(CDR1H=f"AAAAA{i}", CDR3H="CCCCCC", CDR1H_AA=R.WT1, CDR3H_AA=R.WT3, fit_KD=1e-9, fit_KD_sigma=0.1,
                      fluorescein0bin0=10 ** 4) for i in range(11)]
        rows.append(dict(CDR1H="AAAAAG", CDR3H="CCCCCC", CDR1H_AA=R.WT1[:6] + "L" + R.WT1[7:], CDR3H_AA=R.WT3,
                         fit_KD=1e-9, fit_KD_sigma=0.1, fluorescein0bin0=10 ** 4))       # 1 nt from the clone
        rows.append(dict(CDR1H="AAAATT", CDR3H="CCCCCC", CDR1H_AA=R.WT1[:6] + "K" + R.WT1[7:], CDR3H_AA=R.WT3,
                         fit_KD=1e-9, fit_KD_sigma=0.1, fluorescein0bin0=10 ** 4))       # 2 nt from the clone
        pd.DataFrame(rows).to_csv(tmp_path / f"replicate_{r}.csv", index=False)
    long = R.load_long(str(tmp_path))
    cod = R.codon_table(long, R.wt_reference(long))
    assert cod.set_index("aa").near.to_dict() == {"L": True, "K": False}


DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "data", "titeseq")


@pytest.mark.skipif(not os.path.exists(os.path.join(DATA, "replicate_1.csv")), reason="Tite-Seq data not downloaded")
def test_real_data_key_regression():
    import json
    k1, k2 = R.build_key(DATA, "v1"), R.build_key(DATA, "v2")
    c1, c2 = pd.DataFrame(k1["candidates"]), pd.DataFrame(k2["candidates"])
    assert c1.primary_label.value_counts().to_dict() == {"unsupported": 60, "ambiguous": 23, "supported": 12}
    assert c2.primary_label.value_counts().to_dict() == {"unsupported": 45, "ambiguous": 39, "supported": 11}
    assert int(c1.decisive.sum()) == 86 and int(c2.decisive.sum()) == 61
    res = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
    for name, k in (("key.json", k1), ("key_v2.json", k2)):
        if os.path.exists(os.path.join(res, name)):
            saved = json.load(open(os.path.join(res, name)))
            assert [(c["site"], c["substitution"], c["allowed_labels"]) for c in saved["candidates"]] == \
                   [(c["site"], c["substitution"], c["allowed_labels"]) for c in k["candidates"]]
    # every v1 allowed label stays allowed in v2 (the family only widens)
    assert all(set(a) <= set(b) for a, b in zip(c1.allowed_labels, c2.allowed_labels))
