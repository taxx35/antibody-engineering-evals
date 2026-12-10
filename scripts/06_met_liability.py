"""Binding retention after methionine substitution in the 4-4-20 CDR windows.

Tite-Seq measures all 19 alternatives at CDR1H position 7 (1FLR H34) and
CDR3H position 6 (1FLR H105). Compare three-replicate retention at 2-, 3-,
5- and 10-fold loss with majority and mean rules. Sequence comparators
use BLOSUM62 and Kyte-Doolittle hydrophobicity. Oxidation is unmeasured."""

import json
from aggregate_results import summarise_met
import os

import numpy as np
import pandas as pd

from common import RES, aa_level, load_titeseq_merged, mut_labels, singles_table

BLOSUM_M = dict(
    A=-1,
    R=-1,
    N=-2,
    D=-3,
    C=-1,
    Q=0,
    E=-2,
    G=-3,
    H=-2,
    I=1,
    L=2,
    K=-1,
    M=5,
    F=0,
    P=-2,
    S=-1,
    T=-1,
    W=-1,
    Y=-1,
    V=1,
)
KD = dict(
    A=1.8,
    R=-4.5,
    N=-3.5,
    D=-3.5,
    C=2.5,
    Q=-3.5,
    E=-3.5,
    G=-0.4,
    H=-3.2,
    I=4.5,
    L=3.8,
    K=-3.9,
    M=1.9,
    F=2.8,
    P=-1.6,
    S=-0.8,
    T=-0.7,
    W=-0.9,
    Y=-1.3,
    V=4.2,
)
SITES = (("H1", 7, "M"), ("H3", 6, "M"))
FOLDS = (2, 3, 5, 10)

m = load_titeseq_merged()
aa = aa_level(m)
single = singles_table(aa)
res, tables = {}, {}
for cdr, pos, wtaa in SITES:
    t = single[(single.cdr == cdr) & (single.pos == pos) & (single.aa != wtaa)].copy().set_index("aa")
    t["mean3"] = t[["D1", "D2", "D3"]].mean(axis=1)
    t["sd3"] = t[["D1", "D2", "D3"]].std(axis=1, ddof=1)
    t["BLOSUM"] = pd.Series(BLOSUM_M)
    t["KD_dist"] = (pd.Series(KD) - KD[wtaa]).abs()
    tables[(cdr, pos)] = t
    sets = {}
    for f in FOLDS:
        thr = np.log10(f)
        le = t[["D1", "D2", "D3"]].le(thr)
        gt = t[["D1", "D2", "D3"]].gt(thr)
        sets[f"{f}x"] = dict(
            all3_tolerated=sorted(t.index[le.all(axis=1)]),
            maj_2of3=sorted(t.index[le.sum(axis=1) >= 2]),
            mean_rule=sorted(t.index[t.mean3 <= thr]),
            ambiguous=sorted(t.index[~(le.all(axis=1) | gt.all(axis=1))]),
        )
    # baselines
    base = {}
    for nm, sc in (("BLOSUM62", t.BLOSUM), ("hydrophobicity-matched", -t.KD_dist)):
        order = sc.sort_values(ascending=False, kind="stable").index.tolist()
        for k in (3, 5):
            picks = order[:k]
            base[f"{nm} top{k}"] = dict(
                picks=picks,
                **{
                    f"{f}x_{rule}": int(sum(a in sets[f"{f}x"][rule] for a in picks))
                    for f in (3, 5)
                    for rule in ("all3_tolerated", "maj_2of3", "mean_rule")
                },
            )
    res[f"{cdr}:{pos}"] = dict(
        wt=wtaa, thresholds=sets, baselines=base, n_codons={a: int(t.n_codon[a]) for a in t.index}
    )
    t.reset_index().round(3).to_csv(os.path.join(RES, f"met_{cdr}_{pos}_substitutions.csv"), index=False)

# ---- orthogonal clone titrations that touch these positions
cl = pd.read_csv(os.path.join(RES, "clone_vs_titeseq.csv"))
cl["muts"] = [mut_labels(a, b) for a, b in zip(cl.CDR1HAA, cl.CDR3HAA)]
touch = cl[cl.muts.map(lambda L: any(x.startswith(("H1:7:", "H3:6:")) for x in L))]
res["clone_titrations_touching_Met_sites"] = (
    touch[["name", "CDR1HAA", "CDR3HAA", "n_titr", "L_mean", "L_sd", "Tmean"]].round(3).to_dict("records")
)
res["clone_wt_reference"] = (
    cl[cl.muts.map(len) == 0][["name", "n_titr", "L_mean", "L_sd", "Tmean"]].round(3).to_dict("records")
)
json.dump(res, open(os.path.join(RES, "met_liability.local.json"), "w"), indent=2)
json.dump(summarise_met(res), open(os.path.join(RES, "met_liability.json"), "w"), indent=2)

for key in ("H1:7", "H3:6"):
    print(f"\n=== {key} ({res[key]['wt']}) tolerated sets by threshold and rule ===")
    for f in FOLDS:
        o = res[key]["thresholds"][f"{f}x"]
        print(
            f"  <= {f:>2}x | all3: {''.join(o['all3_tolerated']) or '-':9s} | 2of3: {''.join(o['maj_2of3']) or '-':9s} | mean: {''.join(o['mean_rule']) or '-':9s} | ambiguous(all3): {''.join(o['ambiguous'])}"
        )
    for b, v in res[key]["baselines"].items():
        print("  ", b, v)
print("\nclones touching Met sites:", res["clone_titrations_touching_Met_sites"])
print("WT clone reference:", res["clone_wt_reference"])
for key, t in tables.items():
    print(f"\n{key}")
    print(
        t.sort_values("mean3")[["n_codon", "D1", "D2", "D3", "mean3", "sd3", "En", "BLOSUM"]]
        .round(2)
        .to_string()
    )
