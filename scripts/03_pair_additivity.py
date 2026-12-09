"""Do additive single-mutant effects predict which CDR double mutants keep binding?  (Tite-Seq, 4-4-20 scFv)

Question: among double mutants whose two single mutations are each tolerated (<= 10x loss), which pairs fail?
Tests: (a) additive prediction from single effects, (b) display-level (stability/expression proxy),
(c) crystal-structure features (distance to ligand, burial, side-chain contact), with grouped cross-validation
(group = unordered position pair) so that the same pair of positions never sits in train and test.
Also reports replicate agreement on the 'retained' label.
"""
import json
import os

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from common import HI, RES, aa_level, auc, load_titeseq_merged, singles_table, wt_logK

TOL = 1.0   # <= 10x loss relative to WT (log10 units)
m = load_titeseq_merged()
Lwt = wt_logK(m)
aa = aa_level(m)
single = singles_table(aa).set_index("key")
dbl = aa[(aa.muts.str.len() == 2) & ((aa.d1 == 2) | (aa.d3 == 2))].copy()
capr = {i: HI - Lwt[i] for i in (1, 2, 3)}
cap = float(np.mean(list(capr.values())))
rows = []
for _, r in dbl.iterrows():
    a, b = r.muts
    if a in single.index and b in single.index:
        sa, sb = single.loc[a], single.loc[b]
        pa = np.mean([min(sa[f"D{i}"] + sb[f"D{i}"], capr[i]) for i in (1, 2, 3)])
        rows.append(dict(cdr=a.split(":")[0], pi=int(a.split(":")[1]), pj=int(b.split(":")[1]), ma=a, mb=b, n_codon=r.n_codon,
                         meas_D=r.Dm, meas_lnEn=r.lnEn, Da=sa.Dm, Db=sb.Dm, lnEa=sa.lnEn, lnEb=sb.lnEn, pred_add=pa,
                         k=f"{a}|{b}"))
d = pd.DataFrame(rows)
d["sep"] = (d.pj - d.pi).abs()
d["both_tol"] = (d.Da <= TOL) & (d.Db <= TOL)
d["retained"] = d.meas_D <= TOL
d["pred_Kd_add"] = np.log10(np.clip(10 ** d.Da + 10 ** d.Db - 1, 1e-3, None))
d["pred_max"] = np.maximum(d.Da, d.Db)
out = dict(n_aa_singles=int(len(single)), n_aa_doubles_within_cdr=int(len(dbl)), n_doubles_with_both_singles=int(len(d)),
           n_both_tolerated=int(d.both_tol.sum()), wt_cap_log10=cap, retained_overall=float(d.retained.mean()),
           retained_given_both_tolerated=float(d[d.both_tol].retained.mean()),
           retained_given_not_both_tolerated=float(d[~d.both_tol].retained.mean()))
out["auc_fail"] = {nm: {p: auc(sub[p], ~sub.retained) for p in ["pred_add", "pred_Kd_add", "pred_max"]}
                   for nm, sub in [("all_doubles", d), ("both_tolerated", d[d.both_tol])]}
bt = d[d.both_tol].copy()
bt["sepbin"] = pd.cut(bt.sep, [0, 1, 3, 9], labels=["adjacent", "2-3 apart", "4+ apart"])
out["by_separation"] = {str(k): dict(n=int(len(x)), retained=float(x.retained.mean()), auc_add=float(auc(x.pred_add, ~x.retained)))
                        for k, x in bt.groupby("sepbin", observed=True)}

# ---- display (expression) as a stability proxy
bt["pred_lnE"] = bt.lnEa + bt.lnEb
out["display"] = dict(pearson_meas_vs_additive=float(stats.pearsonr(bt.meas_lnEn, bt.pred_lnE).statistic),
                      auc_pred_display_deficit=float(auc(-bt.pred_lnE, ~bt.retained)),
                      auc_measured_display_oracle=float(auc(-bt.meas_lnEn, ~bt.retained)))
bt["grp"] = bt.cdr + ":" + bt[["pi", "pj"]].min(axis=1).astype(str) + "-" + bt[["pi", "pj"]].max(axis=1).astype(str)
y = (~bt.retained).values.astype(float)


def grouped_cv(X, C=1.0):
    pr = np.zeros(len(bt))
    for tr, te in GroupKFold(n_splits=5).split(X, y, bt.grp):
        clf = make_pipeline(StandardScaler(), LogisticRegression(C=C, max_iter=1000)).fit(X[tr], y[tr])
        pr[te] = clf.predict_proba(X[te])[:, 1]
    return float(roc_auc_score(y, pr))


Xb = np.c_[bt.pred_add.clip(upper=cap), -bt.pred_lnE]
out["grouped_cv_auc_display"] = {"binding-additive only": grouped_cv(Xb[:, [0]]), "display only": grouped_cv(Xb[:, [1]]),
                                 "binding + display": grouped_cv(Xb)}

# ---- replicate agreement on the label
dd = d.merge(aa.assign(k=[("|".join(x)) for x in aa.muts])[["k", "D1", "D2", "D3"]], on="k", how="left")
nret = dd[["D1", "D2", "D3"]].le(TOL).sum(axis=1)
sub = dd[dd.both_tol]
nr = sub[["D1", "D2", "D3"]].le(TOL).sum(axis=1)
out["label_stability"] = dict(all_doubles={int(k): int(v) for k, v in nret.value_counts().sort_index().items()},
                              both_tolerated={int(k): int(v) for k, v in nr.value_counts().sort_index().items()},
                              unanimous_fraction_both_tolerated=float(nr.isin([0, 3]).mean()))

# ---- structure features
S = {}
for pid in ("1FLR", "4FAB"):
    P = pd.read_csv(os.path.join(RES, f"structure_residue_{pid}.csv")).set_index(["cdr", "pos"])
    PR = pd.read_csv(os.path.join(RES, f"structure_pairs_{pid}.csv")).set_index(["cdr", "pi", "pj"])
    b = bt.copy()
    ga = b.apply(lambda r: P.loc[(r.cdr, r.pi)], axis=1)
    gb = b.apply(lambda r: P.loc[(r.cdr, r.pj)], axis=1)
    b["dl_a"], b["dl_b"] = ga.d_lig.values, gb.d_lig.values
    b["dlmin"], b["dlmax"] = b[["dl_a", "dl_b"]].min(axis=1), b[["dl_a", "dl_b"]].max(axis=1)
    b["rsa_a"], b["rsa_b"] = ga.rsa_apo.values, gb.rsa_apo.values
    b["rsa_min"], b["rsa_mean"] = b[["rsa_a", "rsa_b"]].min(axis=1), (b.rsa_a + b.rsa_b) / 2
    b["dsa_sum"] = ga.dSASA_lig.values + gb.dSASA_lig.values
    b["pair_d"] = [PR.loc[(r.cdr, min(r.pi, r.pj), max(r.pi, r.pj)), "pair_d"] for _, r in b.iterrows()]
    b["both_near"], b["in_contact"] = b.dlmax <= 6.0, b.pair_d <= 4.5
    fail = ~b.retained
    res = dict(n=int(len(b)), n_fail=int(fail.sum()),
               auc_fail={f: float(auc(b[f], fail)) for f in ["pred_add", "dlmin", "dlmax", "rsa_min", "rsa_mean", "dsa_sum", "pair_d"]},
               fail_rate_both_within_6A=[float(fail[b.both_near].mean()), int(b.both_near.sum())],
               fail_rate_not_both_within_6A=[float(fail[~b.both_near].mean()), int((~b.both_near).sum())],
               fail_rate_sidechain_contact=[float(fail[b.in_contact].mean()), int(b.in_contact.sum())],
               fail_rate_no_contact=[float(fail[~b.in_contact].mean()), int((~b.in_contact).sum())])
    sets = {"additive binding": ["pred_add"], "structure only": ["dlmin", "dlmax", "pair_d", "rsa_min"],
            "additive + structure": ["pred_add", "dlmin", "dlmax", "pair_d", "rsa_min"]}
    res["grouped_cv_auc"] = {nm: grouped_cv(b[cols].values, C=0.5) for nm, cols in sets.items()}
    out[f"structure_{pid}"] = res

# ---- per-position tolerance vs structure (all AA singles)
sg = single.reset_index()
posq = (sg.groupby(["cdr", "pos"]).agg(frac_intol=("Dm", lambda x: float(np.mean(x > TOL))), med_lnEn=("lnEn", "median"))
        .reset_index().merge(pd.read_csv(os.path.join(RES, "structure_residue_1FLR.csv")), on=["cdr", "pos"]))
out["position_tolerance_vs_structure_1FLR"] = {
    f: dict(spearman=float(stats.spearmanr(posq.frac_intol, posq[f]).statistic), p=float(stats.spearmanr(posq.frac_intol, posq[f]).pvalue))
    for f in ["d_lig", "d_lig_sc", "rsa_apo", "dSASA_lig"]}
posq.round(3).to_csv(os.path.join(RES, "position_tolerance.csv"), index=False)
d.drop(columns=["k"]).round(4).to_csv(os.path.join(RES, "doubles_table.csv"), index=False)
json.dump(out, open(os.path.join(RES, "pair_additivity.json"), "w"), indent=2)
print(json.dumps(out, indent=1))
