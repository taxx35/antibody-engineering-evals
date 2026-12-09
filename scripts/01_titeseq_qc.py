"""Tite-Seq (Adams et al. 2016, eLife) data quality: censoring, replicate noise, orthogonal validation,
validity of the reported fit_KD_sigma, and the amino-acid-level structure of the library."""
import json
import os

import numpy as np
import pandas as pd
from scipy import stats

from common import DATA, HI, LO, RES, load_titeseq_merged

m = load_titeseq_merged()
out = {"n_variants_nt": int(len(m)), "n_missing_in_some_replicate": int(m[["K1", "K2", "K3"]].isna().any(axis=1).sum())}

# ---- library composition: AA changes in CDR1H (d1) and CDR3H (d3)
out["library_classes_d1_d3"] = {f"{a},{b}": int(n) for (a, b), n in m.groupby(["d1", "d3"]).size().items()}

# ---- censoring at the assay window
for i in (1, 2, 3):
    L = m[f"L{i}"].dropna()
    out[f"rep{i}_censoring"] = dict(n=int(len(L)), ceiling=float(np.mean(np.isclose(L, HI, atol=1e-6))),
                                    floor=float(np.mean(np.isclose(L, LO, atol=1e-6))),
                                    interior=float(np.mean((L > LO + 1e-6) & (L < HI - 1e-6))))
Ls = ["L1", "L2", "L3"]
out["n_ceiling_in_all_3_reps"] = int(m[Ls].apply(lambda s: np.isclose(s, HI, atol=1e-6)).all(axis=1).sum())

# ---- noise: synonymous-codon WT variants (identical protein) and replicate disagreement
wt = m[m.dtot == 0]
out["wt_synonymous"] = dict(n=int(len(wt)), mean_log10Kd={c: float(wt[c].mean()) for c in Ls},
                            sd_across_codons={c: float(wt[c].std()) for c in Ls})
inter = m[Ls].apply(lambda s: (s > LO + 1e-6) & (s < HI - 1e-6)).all(axis=1)
ii = m[inter]
sd = ii[Ls].std(axis=1, ddof=1)
out["interior_all3"] = dict(n=int(len(ii)), pearson=ii[Ls].corr().round(3).values.tolist(),
                            replicate_sd_quantiles_10_50_90=[float(x) for x in sd.quantile([.1, .5, .9])])

# ---- is the reported fit_KD_sigma an adequate uncertainty?  (authors' code: SD of ln KD on a bounded grid)
rep_sig = ii[["sl1", "sl2", "sl3"]].mean(axis=1) / 1.0   # already log10 units (sigma_ln / ln 10)
out["reported_sigma_check"] = dict(reported_sigma_log10_q10_50_90=[float(x) for x in rep_sig.quantile([.1, .5, .9])],
                                   median_ratio_empirical_sd_to_reported=float((sd / rep_sig).median()),
                                   spearman=float(stats.spearmanr(rep_sig, sd).statistic))
atc = {}
for i in (1, 2, 3):
    r = pd.read_csv(os.path.join(DATA, "titeseq", f"replicate_{i}.csv"))
    ceil = np.isclose(r.fit_KD, 1e-5, rtol=1e-6)
    atc[f"rep{i}"] = dict(median_sigma_at_ceiling=float(r.fit_KD_sigma[ceil].median()),
                          median_sigma_not_at_ceiling=float(r.fit_KD_sigma[~ceil].median()), n_ceiling=int(ceil.sum()))
out["reported_sigma_at_bounds"] = atc

# ---- orthogonal validation against isolated-clone flow-cytometry titrations
tc = pd.read_csv(os.path.join(DATA, "titeseq", "titration_curves.csv"))
tc.columns = [c.strip() for c in tc.columns]
for c in ["name", "CDR1HAA", "CDR3HAA"]:
    tc[c] = tc[c].astype(str).str.strip()
tc["L"] = np.log10(tc.KD.clip(lower=1e-13))
clone = tc.groupby(["name", "CDR1HAA", "CDR3HAA"]).agg(n_titr=("L", "size"), L_mean=("L", "mean"), L_sd=("L", "std"),
                                                       L_min=("L", "min"), L_max=("L", "max")).reset_index()
inner = clone[(clone.L_max < HI) & (clone.L_min > -10.5) & (clone.n_titr >= 2)]
out["clone_repeatability_median_sd"] = float(inner.L_sd.median())
out["clone_repeatability_n_clones"] = int(len(inner))
aa = m.groupby(["CDR1H_AA", "CDR3H_AA"]).agg(n_codon=("L1", "size"), T1=("L1", "median"), T2=("L2", "median"),
                                              T3=("L3", "median")).reset_index()
aa["Tmean"] = aa[["T1", "T2", "T3"]].mean(axis=1)
cm = clone.merge(aa, left_on=["CDR1HAA", "CDR3HAA"], right_on=["CDR1H_AA", "CDR3H_AA"], how="left")
cm.drop(columns=["CDR1H_AA", "CDR3H_AA"]).round(3).to_csv(os.path.join(RES, "clone_vs_titeseq.csv"), index=False)
ok = cm.dropna(subset=["Tmean"])
ok = ok[ok.name != "delta"].copy()                       # 'delta' = non-binding negative control
ok["clone_L"] = ok.L_mean.clip(upper=HI)                 # non-binders (>10 uM) compared at the ceiling
cmp = {}
for c in ["T1", "T2", "T3", "Tmean"]:
    cmp[c] = dict(spearman=float(stats.spearmanr(ok.clone_L, ok[c]).statistic),
                  pearson=float(stats.pearsonr(ok.clone_L, ok[c])[0]),
                  mean_diff=float(np.mean(ok[c] - ok.clone_L)), sd_diff=float(np.std(ok[c] - ok.clone_L, ddof=1)))
out["clone_vs_titeseq"] = dict(n_clones=int(len(ok)), **cmp)
ow = ok[(ok.clone_L > -9.5) & (ok.clone_L < -5.5)]
out["clone_vs_titeseq_measurable_window"] = dict(n=int(len(ow)), spearman=float(stats.spearmanr(ow.clone_L, ow.Tmean).statistic),
                                                 mean_diff=float(np.mean(ow.Tmean - ow.clone_L)),
                                                 sd_diff=float(np.std(ow.Tmean - ow.clone_L, ddof=1)))
json.dump(out, open(os.path.join(RES, "titeseq_qc.json"), "w"), indent=2)
print(json.dumps(out, indent=2))
