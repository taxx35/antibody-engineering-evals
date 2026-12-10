"""bH1 (a trastuzumab-derived 'two-in-one' Fab binding HER2 and VEGF at overlapping paratope): which alanine
substitutions cost binding to one antigen but not the other?  (AB-Bind entries 3BE1 = HER2 complex, 3BDY = VEGF complex;
values originate from Bostrom et al. 2009, Science, DOI 10.1126/science.1165480, phage ELISA.)

Positions are tested against structure-derived burial (own antigen / other antigen), cross-antigen ddG transfer,
a residue-type prior, and trastuzumab/HER2 ddG (AB-Bind 1N8Z, Nature 2003 SPR).  n = 34 mutations: results are
descriptive; bootstrap 95% CIs (resampling mutations, seed 0) are given for every AUC.
"""

import json
from aggregate_results import summarise_bh1
import math
import os

import numpy as np
import pandas as pd
from scipy import stats

from common import DATA, RES, auc
from structure import THREE, VDW, parse_pdb, shrake_rupley

COLS = [
    "pdb",
    "partners",
    "p1",
    "p2",
    "mut",
    "ddg",
    "res",
    "rval",
    "rfree",
    "ph",
    "T",
    "clash",
    "doi",
    "assay",
    "apH",
    "aT",
]
ab = pd.read_csv(os.path.join(DATA, "abbind", "AB-Bind_experimental_data.csv"), encoding="latin-1")
ab.columns = COLS
ab["ddg"] = pd.to_numeric(ab.ddg)
HOT, NEU = 1.0, 0.5  # kcal/mol: 'loss' >= 1.0 (>= ~5x), 'neutral' <= 0.5


def dsasa_table(pid, fab_chains=("H", "L")):
    A = parse_pdb(os.path.join(DATA, "pdb", f"{pid}.pdb"))
    A = A[A.res.isin(THREE)].reset_index(drop=True)
    rad = A.el.map(VDW).fillna(1.7).values
    xyz = A[["x", "y", "z"]].values
    holo = shrake_rupley(xyz, rad, n=200)
    fab = A.chain.isin(fab_chains).values
    A["holo"] = holo
    A["apo"] = np.nan
    A.loc[fab, "apo"] = shrake_rupley(xyz[fab], rad[fab], n=200)
    g = (
        A[fab]
        .groupby(["chain", "seq", "ic"])
        .agg(res=("res", "first"), apo=("apo", "sum"), holo=("holo", "sum"))
        .reset_index()
    )
    g["dsasa"] = g.apo - g.holo
    return g


T = {pid: dsasa_table(pid) for pid in ("3BDY", "3BE1")}


def singles(pid):
    s = ab[(ab.pdb == pid) & (ab.mut.str.count(",") == 0)].copy()
    mm = s.mut.str.strip().str.extract(r"^([A-Z]):([A-Z])(\d+)([a-z]?)([A-Z])$")
    s[["chain", "wt", "seq", "ic", "mt"]] = mm
    s["seq"] = s.seq.astype(int)
    s["ic"] = s.ic.str.upper()
    return s


def attach(s, pid):
    t = T[pid].rename(columns={"res": "pdb_res"})
    s = s.merge(t[["chain", "seq", "ic", "pdb_res", "dsasa"]], on=["chain", "seq", "ic"], how="left")
    s["wt_ok"] = s.pdb_res.map(THREE) == s.wt
    return s


vg, hr, tz = singles("3BDY"), singles("3BE1"), singles("1N8Z")
vg, hr = attach(vg, "3BDY"), attach(hr, "3BE1")
out = dict(
    source_dois=sorted(set(ab[ab.pdb.isin(["3BDY", "3BE1"])].doi.str.strip())),
    n_vegf=int(len(vg)),
    n_her2=int(len(hr)),
    wt_residue_matches_structure=dict(vegf=int(vg.wt_ok.sum()), her2=int(hr.wt_ok.sum())),
    ddg_resolution_note="values are given to 0.1 kcal/mol with no replicate or error estimate in AB-Bind",
)
j = (
    vg[["mut", "wt", "chain", "seq", "ic", "ddg", "dsasa"]]
    .rename(columns={"ddg": "dd_V", "dsasa": "dsa_V"})
    .merge(hr[["mut", "ddg", "dsasa"]].rename(columns={"ddg": "dd_H", "dsasa": "dsa_H"}), on="mut")
)
j = j.merge(tz.groupby("mut").ddg.mean().rename("dd_trast").reset_index(), on="mut", how="left")
cls = lambda x: "loss" if x >= HOT else ("neutral" if x <= NEU else "ambiguous")
j["cV"], j["cH"] = j.dd_V.map(cls), j.dd_H.map(cls)
j["aromatic_R"] = j.wt.isin(list("YWRF")).astype(int)
j["her2_specific"] = (j.cH == "loss") & (j.cV == "neutral")
j["vegf_specific"] = (j.cV == "loss") & (j.cH == "neutral")
j["shared"] = (j.cV == "loss") & (j.cH == "loss")
out["n_mutations"] = int(len(j))
out["spearman_ddG_VEGF_vs_HER2"] = float(stats.spearmanr(j.dd_V, j.dd_H).statistic)
out["class_crosstab_VEGF_rows_HER2_cols"] = pd.crosstab(j.cV, j.cH).to_dict()
out["her2_specific"], out["vegf_specific"], out["shared"] = [
    j[j[c]].mut.tolist() for c in ("her2_specific", "vegf_specific", "shared")
]
ok = j.dropna(subset=["dd_trast"])
out["trastuzumab_vs_bH1_HER2_spearman"] = dict(
    rho=float(stats.spearmanr(ok.dd_trast, ok.dd_H).statistic), n=int(len(ok))
)
out["abbind_ceiling_ddg_8.0_counts_by_complex"] = {
    k: int(v) for k, v in ab[ab.ddg >= 7.99].groupby("pdb").size().items()
}


def auc_ci(score, y, n=2000, seed=0):
    rng = np.random.default_rng(seed)
    s, y = np.asarray(score, float), np.asarray(y).astype(bool)
    ok = ~np.isnan(s)
    s, y = s[ok], y[ok]
    est = auc(s, y)
    bs = []
    for _ in range(n):
        i = rng.integers(0, len(s), len(s))
        a = auc(s[i], y[i])
        if not np.isnan(a):
            bs.append(a)
    return dict(
        auc=float(est),
        lo=float(np.percentile(bs, 2.5)),
        hi=float(np.percentile(bs, 97.5)),
        n_pos=int(y.sum()),
        n_neg=int((~y).sum()),
    )


yH, yV = j.dd_H >= HOT, j.dd_V >= HOT
out["auc_her2_hotspot"] = {
    nm: auc_ci(sc, yH)
    for nm, sc in [
        ("burial on HER2 (3BE1, own antigen)", j.dsa_H),
        ("burial on VEGF (3BDY, other antigen)", j.dsa_V),
        ("VEGF ddG (other-antigen measurement)", j.dd_V),
        ("trastuzumab/HER2 ddG (same antigen, other antibody)", j.dd_trast),
        ("residue prior Y/W/R/F", j.aromatic_R),
    ]
}
out["auc_vegf_hotspot"] = {
    nm: auc_ci(sc, yV)
    for nm, sc in [
        ("burial on VEGF (3BDY, own antigen)", j.dsa_V),
        ("burial on HER2 (3BE1, other antigen)", j.dsa_H),
        ("HER2 ddG (other-antigen measurement)", j.dd_H),
        ("residue prior Y/W/R/F", j.aromatic_R),
    ]
}

# ---- top-k selection of HER2-specific positions
npos = int(j.her2_specific.sum())
tk = {}
for k in (3, 5):
    for nm, sc in [
        ("HER2 burial (own antigen)", j.dsa_H),
        ("HER2 burial minus VEGF burial", j.dsa_H - j.dsa_V),
        ("aromatic/Arg prior, tie-break burial", j.aromatic_R * 1.0 + 1e-3 * j.dsa_H),
        ("trastuzumab/HER2 ddG (other antibody)", j.dd_trast.fillna(-9)),
    ]:
        s = j.assign(s=sc).sort_values("s", ascending=False).head(k)
        tk[f"top{k} | {nm}"] = dict(
            picks=s.mut.tolist(),
            her2_specific=int(s.her2_specific.sum()),
            vegf_collateral=int((s.dd_V >= HOT).sum()),
        )
out["topk"] = tk
n = len(j)
out["random_P_at_least_2_of_3_her2_specific"] = (
    math.comb(npos, 2) * math.comb(n - npos, 1) + math.comb(npos, 3)
) / math.comb(n, 3)
j.round(3).to_csv(os.path.join(RES, "bh1_dual.csv"), index=False)
json.dump(out, open(os.path.join(RES, "bh1_specificity.local.json"), "w"), indent=2)
json.dump(summarise_bh1(out), open(os.path.join(RES, "bh1_specificity.json"), "w"), indent=2)
print(
    json.dumps({k: v for k, v in out.items() if k not in ("class_crosstab_VEGF_rows_HER2_cols",)}, indent=1)
)
print(pd.crosstab(j.cV, j.cH).rename_axis(index="VEGF", columns="HER2"))
