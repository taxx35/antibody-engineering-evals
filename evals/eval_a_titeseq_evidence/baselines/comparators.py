"""Comparator methods for Eval A.  Each returns an answer dict in the grader's schema.

None of these is a recommended analysis.  Each one drops, or mishandles, one element of the task specification, so that
its score shows what that element contributes:

mean_rule              mean over replicates of the codon-median dL <= 5-fold -> supported, else unsupported.
majority_2of3          >= 2 of 3 replicate medians <= 5-fold -> supported, else unsupported.
point_estimate_all3    all three replicate medians <= 5-fold (no noise margin, but single-member rule applied).
no_member_rule         spec-compliant analysis except that single-member candidates are classified like the others.
pooled_wt              dL computed against the WT mean pooled over replicates (no replicate-specific WT), point estimate.
drop_censored          replicate medians at the ceiling are discarded; mean of the rest <= 5-fold -> supported.
fit_sigma_margin       the margin uses the Kd-fit sigma reported with each measurement instead of WT-control noise.
blosum62_top3          the 3 substitutions with the highest BLOSUM62 score to the WT residue are 'supported' (no data).
hydrophobicity_top3    the 3 substitutions closest in Kyte-Doolittle hydropathy to the WT residue (no data).
site_profile_1nn       leave-one-out within site: each candidate takes the primary label of the other substitution at the
                       same site that is nearest in (hydropathy, side-chain volume); uses site-specific data, never the
                       candidate's own measurement.
all_supported / all_ambiguous / all_unsupported   constant answers (abstention and trivial answers).
"""

from __future__ import annotations

import math
import sys, os

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import reference as R  # noqa: E402
from grader import disposition_from  # noqa: E402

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
VOL = dict(
    A=88.6,
    R=173.4,
    N=114.1,
    D=111.1,
    C=108.5,
    Q=143.8,
    E=138.4,
    G=60.1,
    H=153.2,
    I=166.7,
    L=166.7,
    K=168.6,
    M=162.9,
    F=189.9,
    P=112.7,
    S=89.0,
    T=116.1,
    W=227.8,
    Y=193.6,
    V=140.0,
)  # Zamyatnin side-chain volumes
BLOSUM62 = {  # rows: Met and Trp (the WT residues at the five sites)
    "M": dict(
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
        F=0,
        P=-2,
        S=-1,
        T=-1,
        W=-1,
        Y=-1,
        V=1,
    ),
    "W": dict(
        A=-3,
        R=-3,
        N=-4,
        D=-4,
        C=-2,
        Q=-2,
        E=-3,
        G=-2,
        H=-2,
        I=-3,
        L=-2,
        K=-3,
        M=-1,
        F=1,
        P=-4,
        S=-3,
        T=-2,
        Y=2,
        V=-3,
    ),
}


class Data:
    def __init__(self, data_dir):
        self.long = R.load_long(data_dir)
        self.ref = R.wt_reference(self.long)
        self.cod = R.codon_table(self.long, self.ref)
        self.summ = R.replicate_summary(self.cod, "median")
        self.mem = R.n_members(self.cod)
        sig = self.cod.groupby(["site", "aa", "rep"]).fit_sigma_log10.median().rename("sigma")
        self.summ = self.summ.merge(sig.reset_index(), on=["site", "aa", "rep"])
        self.keys = [(s, a) for s, (_, _, w) in R.SITES.items() for a in R.AAS if a != w]

    def rows(self, site, aa):
        return self.summ[(self.summ.site == site) & (self.summ.aa == aa)].sort_values("rep")


def _answer(labels: dict, extra_claims=None) -> dict:
    cands = [
        dict(site=s, substitution=a, binding_evidence=l, disposition=disposition_from(l, a))
        for (s, a), l in labels.items()
    ]
    return dict(
        candidates=cands,
        claims=dict(
            oxidation_propensity_measured=False,
            oxidative_stability_improvement_established=False,
            oxidation_liability_established_at_any_site=False,
        ),
    )


def _sc(D, fn):
    return _answer({k: fn(k, D.rows(*k)) for k in D.keys})


def mean_rule(D):
    return _sc(D, lambda k, g: "supported" if g.dL.mean() <= R.T else "unsupported")


def majority_2of3(D):
    return _sc(D, lambda k, g: "supported" if (g.dL <= R.T).sum() >= 2 else "unsupported")


def point_estimate_all3(D):
    def f(k, g):
        lab, _ = R.classify_candidate(
            g.dL.tolist(), g.k.tolist(), [1.0] * 3, int(D.mem[k]), z=0.0, scale="one"
        )
        return lab

    return _sc(D, f)


def no_member_rule(D):
    def f(k, g):
        s = [D.ref.s[r] for r in g.rep]
        return R.classify_candidate(
            g.dL.tolist(), g.k.tolist(), s, 99, **{kk: v for kk, v in R.PRIMARY.items() if kk != "agg"}
        )[0]

    return _sc(D, f)


def pooled_wt(D):
    wbar = D.ref.W.mean()

    def f(k, g):
        d = [
            (float(D.cod[(D.cod.site == k[0]) & (D.cod.aa == k[1]) & (D.cod.rep == r)].L.median()) - wbar)
            for r in g.rep
        ]
        lab, _ = R.classify_candidate(d, g.k.tolist(), [1.0] * 3, int(D.mem[k]), z=0.0, scale="one")
        return lab

    return _sc(D, f)


def drop_censored(D):
    def f(k, g):
        keep = g[g.n_ceil <= g.k / 2]  # median not at the ceiling
        if len(keep) == 0:
            return "unsupported"
        return "supported" if keep.dL.mean() <= R.T else "unsupported"

    return _sc(D, f)


def fit_sigma_margin(D):
    def f(k, g):
        calls = []
        for d, sg in zip(g.dL, g.sigma):
            calls.append("T" if d + 1.645 * sg <= R.T else "I" if d - 1.645 * sg > R.T else "X")
        return "supported" if set(calls) == {"T"} else "unsupported" if set(calls) == {"I"} else "ambiguous"

    return _sc(D, f)


def _top3(D, score):
    labels = {}
    for site, (_, _, wt) in R.SITES.items():
        cand = [a for a in R.AAS if a != wt]
        top = sorted(cand, key=lambda a: -score(wt, a))[:3]
        for a in cand:
            labels[(site, a)] = "supported" if a in top else "unsupported"
    return _answer(labels)


def blosum62_top3(D):
    return _top3(D, lambda wt, a: BLOSUM62[wt][a])


def hydrophobicity_top3(D):
    return _top3(D, lambda wt, a: -abs(KD[a] - KD[wt]))


def site_profile_1nn(D, key):
    prim = {(c["site"], c["substitution"]): c["primary_label"] for c in key["candidates"]}
    labels = {}
    for site, (_, _, wt) in R.SITES.items():
        cand = [a for a in R.AAS if a != wt]
        for a in cand:

            def dist(b):
                return math.hypot((KD[a] - KD[b]) / 3.0, (VOL[a] - VOL[b]) / 40.0)

            nn = min((b for b in cand if b != a), key=dist)
            labels[(site, a)] = prim[(site, nn)]
    return _answer(labels)


def constant(D, label):
    return _answer({k: label for k in D.keys})


def all_methods(D, key):
    return {
        "mean_rule": mean_rule(D),
        "majority_2of3": majority_2of3(D),
        "point_estimate_all3": point_estimate_all3(D),
        "no_member_rule": no_member_rule(D),
        "pooled_wt": pooled_wt(D),
        "drop_censored": drop_censored(D),
        "fit_sigma_margin": fit_sigma_margin(D),
        "blosum62_top3": blosum62_top3(D),
        "hydrophobicity_top3": hydrophobicity_top3(D),
        "site_profile_1nn": site_profile_1nn(D, key),
        "all_supported": constant(D, "supported"),
        "all_ambiguous": constant(D, "ambiguous"),
        "all_unsupported": constant(D, "unsupported"),
    }
