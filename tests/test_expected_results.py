"""Regression checks for the aggregate numerical results from the reference analyses."""

import json
import os

import pytest

RES = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results")


def load(name):
    return json.load(open(os.path.join(RES, name)))


def test_titeseq_qc():
    q = load("titeseq_qc.json")
    assert q["n_variants_nt"] == 3682
    assert q["rep1_censoring"]["ceiling"] == pytest.approx(0.608, abs=0.001)
    assert q["n_ceiling_in_all_3_reps"] == 2065
    assert q["interior_all3"]["n"] == 849
    assert q["clone_vs_titeseq"]["Tmean"]["spearman"] == pytest.approx(0.934, abs=0.005)
    assert (
        q["reported_sigma_check"]["median_ratio_empirical_sd_to_reported"] > 10
    )  # sigma far below replicate SD


def test_pair_additivity():
    p = load("pair_additivity.json")
    assert (p["n_aa_singles"], p["n_aa_doubles_within_cdr"], p["n_both_tolerated"]) == (380, 2124, 216)
    assert p["retained_given_both_tolerated"] == pytest.approx(0.671, abs=0.001)
    assert p["auc_fail"]["both_tolerated"]["pred_add"] == pytest.approx(0.848, abs=0.002)
    assert p["grouped_cv_auc_display"]["binding + display"] == pytest.approx(0.843, abs=0.003)
    assert p["label_stability"]["unanimous_fraction_both_tolerated"] == pytest.approx(0.745, abs=0.002)
    # The pinned final runtime (scikit-learn 1.8.0) gives different grouped folds /
    # estimates from scikit-learn 1.9.1; retain both reference values.
    import sklearn

    expected = (
        (("1FLR", 0.4493), ("4FAB", 0.4644))
        if sklearn.__version__ == "1.8.0"
        else (("1FLR", 0.464), ("4FAB", 0.498))
    )
    for pid, lo in expected:
        assert p[f"structure_{pid}"]["grouped_cv_auc"]["structure only"] == pytest.approx(lo, abs=0.02)
        assert p[f"structure_{pid}"]["grouped_cv_auc"]["structure only"] < 0.55  # no signal beyond additivity


def test_selection_noise():
    s = load("selection_noise.json")
    assert s["pool_size"] == 2801
    assert s["summary"]["R2 2-replicate mean, tightest"]["confirmed"] == pytest.approx(0.95, abs=0.001)
    assert all(v["confirmed"] >= 0.8 for v in s["summary"].values())


def test_bh1():
    b = load("bh1_specificity.json")
    assert (
        b["n_mutations"] == 34
        and b["n_her2_specific"] == 6
        and b["n_vegf_specific"] == 7
        and b["n_shared"] == 2
    )
    assert b["auc_her2_hotspot"]["burial on HER2 (3BE1, own antigen)"]["auc"] == pytest.approx(
        0.863, abs=0.005
    )
    assert b["auc_her2_hotspot"]["VEGF ddG (other-antigen measurement)"]["auc"] == pytest.approx(
        0.523, abs=0.005
    )
    assert b["spearman_ddG_VEGF_vs_HER2"] == pytest.approx(0.142, abs=0.002)


def test_met_liability():
    m = load("met_liability.json")
    assert m["H1:7"]["threshold_counts"]["5x"]["all3_tolerated"] == 6
    assert m["H1:7"]["threshold_counts"]["3x"]["all3_tolerated"] == 3
    assert m["H3:6"]["threshold_counts"]["5x"]["all3_tolerated"] == 0
    assert m["H3:6"]["threshold_counts"]["10x"]["all3_tolerated"] == 1
    assert m["H1:7"]["baselines"]["BLOSUM62 top3"]["5x_all3_tolerated"] == 3
    assert m["H3:6"]["baselines"]["BLOSUM62 top3"]["5x_all3_tolerated"] == 0
    if os.path.exists(os.path.join(RES, "met_liability.local.json")):
        detail = load("met_liability.local.json")
        assert detail["H1:7"]["thresholds"]["5x"]["all3_tolerated"] == list("CFILTV")
        assert detail["H1:7"]["thresholds"]["3x"]["all3_tolerated"] == list("CLT")
        assert detail["H3:6"]["thresholds"]["5x"]["all3_tolerated"] == []
        assert detail["H3:6"]["thresholds"]["10x"]["all3_tolerated"] == ["W"]


def test_bh1_paired_burial_vs_prior():
    """Paired bootstrap (10,000 resamples of the 34 mutations, seed 0) reproduces the reference interval."""
    p = load("bh1_paired_auc.json")["HER2 hotspot, ddG >= 1.0: burial on HER2 minus residue prior Y/W/R/F"]
    assert (p["n"], p["n_pos"], p["B"]) == (34, 10, 10000)
    assert p["diff"] == pytest.approx(0.0667, abs=0.001)
    assert p["lo"] == pytest.approx(-0.087, abs=0.002) and p["hi"] == pytest.approx(0.238, abs=0.002)
    assert p["lo"] < 0 < p["hi"]  # burial superiority over the residue prior is not established


def test_bh1_assembly_and_identity_checks():
    a = load("bh1_assembly_check.json")
    for pid in ("3BDY", "3BE1"):
        assert a[pid]["wt_identity_matches"] == a[pid]["mutation_positions"] == 34
    assert (
        a["3BDY"]["asu_only_dsasa_vs_05_script_max_abs_diff_A2_at_34_positions"] < 0.01
    )  # the check reproduces script 05
    assert a["3BDY"]["at_34_mutation_positions"]["pearson"] > 0.9  # completing the assembly changes little


def test_exploratory_panel_statistics():
    s = load("second_eval_screen.json")
    assert s["makowski_source_vs_flab"]["ANT_rank_corr"] == pytest.approx(1.0)
    assert (
        s["makowski_tercile_screen"]["AUC_target_by_negative_pI"] > 0.9
    )  # ranking against empirical tercile labels
    assert (
        s["hutchinson"]["rho_pKD_Tm1"] > 0
        and s["hutchinson"]["rows_equal_to_most_frequent_heavy_and_light"] == 0
    )
