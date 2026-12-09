"""Feasibility screen of two candidate second evaluations (Makowski 2022 emibetuzumab IgG panel; Hutchinson 2024 anti-HEL panel).

Purpose: decide, with recorded numbers, whether either panel supports a decision-type evaluation that a single simple heuristic does
not already solve.  This is a screen, not an evaluation: no answer key or grader is built from it.

Data are NOT redistributed.  They are fetched from immutable revisions:
  FLAb   Graylab/FLAb @ e05e3f0135783ffb7de412df6a1467e7a0031911  (Hutchinson tables: licence CC BY-NC 4.0 per FLAb README;
                                                                      Makowski tables: CC BY 4.0 per FLAb README)
  Tessier-Lab-UMich/Emi_Pareto_Opt_ML @ 0ed9ea241ad154de86acce0bdc63586ce66d99fa  (source table of Makowski 2022; no licence file
                                                                      was checked here, so use is limited to this screen)
Usage:  python 11_second_eval_screen.py --record   (first acquisition, writes the checksum file)
        python 11_second_eval_screen.py            (verify; a mismatch aborts and deletes the file)
"""
import hashlib
import json
import os
import sys
import urllib.request

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data", "screen")
RES = os.path.join(ROOT, "results")
CHK = os.path.join(RES, "second_eval_screen_checksums.json")
FLAB = "e05e3f0135783ffb7de412df6a1467e7a0031911"
TESS = "0ed9ea241ad154de86acce0bdc63586ce66d99fa"
FILES = {
    "flab_igg_ant.csv": f"https://raw.githubusercontent.com/Graylab/FLAb/{FLAB}/data/binding/makowski2022cooptimization_igg_ant.csv",
    "flab_igg_ova.csv": f"https://raw.githubusercontent.com/Graylab/FLAb/{FLAB}/data/binding/makowski2022cooptimization_igg_ova.csv",
    "flab_iso_ova.csv": f"https://raw.githubusercontent.com/Graylab/FLAb/{FLAB}/data/binding/makowski2022cooptimization_iso_ova.csv",
    "tessier_igg_binding.csv": f"https://raw.githubusercontent.com/Tessier-Lab-UMich/Emi_Pareto_Opt_ML/{TESS}/igg_binding.csv",
    "flab_hutch_kd.csv": f"https://raw.githubusercontent.com/Graylab/FLAb/{FLAB}/data/binding/hutchinson2023enhancement_top200kd_igg.csv",
    "flab_hutch_tm1.csv": f"https://raw.githubusercontent.com/Graylab/FLAb/{FLAB}/data/thermostability/hutchinson2023enhancement_top200tm1_igg.csv",
}


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def acquire(record):
    os.makedirs(DATA, exist_ok=True)
    if record and os.path.exists(CHK):
        raise RuntimeError("Cannot overwrite recorded source checksums")
    exp = {} if record else json.load(open(CHK))
    out = {}
    for name, url in FILES.items():
        p = os.path.join(DATA, name)
        if not os.path.exists(p):
            req = urllib.request.Request(url, headers={"User-Agent": "screen-script"})
            open(p, "wb").write(urllib.request.urlopen(req, timeout=60).read())
        out[name] = sha(p)
        if not record and out[name] != exp.get(name):
            os.remove(p)
            sys.exit(f"checksum mismatch for {name}; file deleted; nothing computed")
    if record:
        os.makedirs(RES, exist_ok=True)
        json.dump(out, open(CHK, "w"), indent=1)
    return out


def rho(a, b):
    r = stats.spearmanr(a, b)
    return round(float(r.statistic), 3)


def makowski(res):
    ant = pd.read_csv(os.path.join(DATA, "flab_igg_ant.csv"))
    ova = pd.read_csv(os.path.join(DATA, "flab_igg_ova.csv"))
    t = pd.read_csv(os.path.join(DATA, "tessier_igg_binding.csv"), index_col=False)
    assert t.shape[1] == 11 and "VH Sequence" in t.columns
    d = t.rename(columns={"VH Sequence": "heavy", "ANT Binding": "ANT", "OVA Binding": "OVA", "SMP Binding": "SMP"})
    m = d.merge(ant[["heavy", "ANT Binding"]], on="heavy").merge(ova[["heavy", "OVA Binding"]], on="heavy")
    assert len(m) == len(d) == 96, "variant identity join failed"
    res["makowski_source_vs_flab"] = {"ANT_rank_corr": rho(m.ANT, m["ANT Binding"]), "OVA_rank_corr": rho(m.OVA, m["OVA Binding"]), "n": len(m)}
    c = ["ANT", "OVA", "SMP", "pI_seq"]
    res["makowski_spearman"] = {a: {b: rho(d[a], d[b]) for b in c} for a in c}
    res["makowski_median_replicate_sd_over_sd"] = {"ANT": round(float(d["ANT STDEV"].median() / d.ANT.std()), 3), "OVA": round(float(d["OVA STDEV"].median() / d.OVA.std()), 3)}
    iso = pd.read_csv(os.path.join(DATA, "flab_iso_ova.csv")).rename(columns={"OVA Binding": "iso_OVA"})[["heavy", "iso_OVA"]]
    ov = d.merge(iso, on="heavy")
    res["makowski_igg_vs_isolated_format"] = {"n_shared": len(ov), "rho_OVA": rho(ov.OVA, ov.iso_OVA)}
    # Exploratory, data-driven tercile targets: NOT a pre-specified decision.  The rank-sum composite is built from the same three
    # measurements that define the target, so its AUC is circular and is reported only as a ceiling, not as a comparator.
    hi = d.ANT >= d.ANT.quantile(2 / 3)
    lowp = (d.OVA <= d.OVA.quantile(1 / 3)) & (d.SMP <= d.SMP.quantile(1 / 3))
    tgt = hi & lowp
    res["makowski_tercile_screen"] = {
        "n_high_ANT": int(hi.sum()), "n_high_ANT_and_low_OVA_and_low_SMP": int(tgt.sum()),
        "AUC_target_by_negative_pI": round(float(roc_auc_score(tgt, -d.pI_seq)), 3),
        "AUC_target_by_ANT": round(float(roc_auc_score(tgt, d.ANT)), 3),
        "AUC_target_by_negative_OVA": round(float(roc_auc_score(tgt, -d.OVA)), 3),
        "AUC_target_by_negative_SMP": round(float(roc_auc_score(tgt, -d.SMP)), 3),
        "AUC_rank_sum_composite_CIRCULAR_ceiling": round(float(roc_auc_score(tgt, d.ANT.rank() + (-d.OVA).rank() + (-d.SMP).rank())), 3)}
    res["makowski_verdict"] = ("not adopted: affinity and polyspecificity are weakly coupled (rho ANT~OVA 0.36) but the polyspecificity side is "
                               "tracked by pI (rho OVA~pI 0.65) and OVA~SMP is 0.87, so one inexpensive descriptor already gives most of the "
                               "clean/unclean ordering; only 4 of 33 high-binding variants are clean on both readouts; target thresholds "
                               "would be data-defined; 16 variants shared with the isolated-format table is too few to test format dependence")


def hutchinson(res):
    k = pd.read_csv(os.path.join(DATA, "flab_hutch_kd.csv")).rename(columns={"-log10(KD M IgG)": "pKD"})[["heavy", "light", "pKD"]]
    tm = pd.read_csv(os.path.join(DATA, "flab_hutch_tm1.csv")).rename(columns={"Tm1 (C) Thermostability (IgG)": "Tm1"})[["heavy", "light", "Tm1"]]
    m = k.merge(tm, on=["heavy", "light"])
    H0, L0 = m.heavy.value_counts().index[0], m.light.value_counts().index[0]
    ham = lambda a, b: sum(x != y for x, y in zip(a, b))
    m["nmut"] = [ham(h, H0) + ham(l, L0) for h, l in zip(m.heavy, m.light)]
    r = stats.spearmanr(m.pKD, m.Tm1)
    v = m.pKD.var()
    res["hutchinson"] = {
        "n_kd": len(k), "n_tm1": len(tm), "n_matched": len(m), "n_heavy": int(m.heavy.nunique()), "n_light": int(m.light.nunique()),
        "rho_pKD_Tm1": round(float(r.statistic), 3), "p": float(r.pvalue),
        "rows_equal_to_most_frequent_heavy_and_light": int(((m.heavy == H0) & (m.light == L0)).sum()),
        "nmut_vs_most_frequent_pair_distribution": {int(a): int(b) for a, b in m.nmut.value_counts().sort_index().items()},
        "variance_share_pKD_by_light_identity": round(float(m.groupby("light").pKD.transform("mean").var() / v), 3),
        "variance_share_pKD_by_heavy_identity": round(float(m.groupby("heavy").pKD.transform("mean").var() / v), 3),
        "verdict": ("not adopted: one non-therapeutic anti-HEL parent; affinity and Tm1 are positively associated (rho +0.37), so there is no "
                    "binding-versus-stability trade-off to adjudicate; the parental sequence is not a row of the matched table, so "
                    "'improved over parent' cannot be defined from these files; variants are combinations on a few heavy and light "
                    "backgrounds, which makes the panel a combinatorial-effect prediction problem, the formulation set aside")}


if __name__ == "__main__":
    res = {"checksums": acquire("--record" in sys.argv)}
    makowski(res)
    hutchinson(res)
    json.dump(res, open(os.path.join(RES, "second_eval_screen.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in res.items() if k != "checksums"}, indent=1))
