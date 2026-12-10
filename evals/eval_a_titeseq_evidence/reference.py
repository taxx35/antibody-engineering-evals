"""Reference analysis and answer-key construction for Eval A (Tite-Seq substitution-evidence classification).

Inputs: the three raw Tite-Seq replicate tables of Adams et al. 2016 (eLife 5:e23156), as distributed in the authors'
repository (see ../../scripts/00_fetch_data.py).  Nothing in this module reads or depends on any model output.

Definitions (these are the *task's* decision specification, not universal biological thresholds):

* L = log10(fit_KD).  Within replicate r, W_r = mean L over the library members whose CDR1H and CDR3H windows encode the
  wild-type amino-acid sequence (synonymous WT codons); dL = L - W_r  (positive = weaker binding than WT).
* Titration range 10^-9.5 .. 10^-5 M (authors' KD_fit_log_poiss.py).  A fitted Kd at 1e-5 is right-censored
  (weaker than detectable); at 10^-9.5 it is left-censored.  Censored values enter at their bound, which is conservative
  for a loss criterion.
* Candidate = single amino-acid substitution (19 per site) at the five oxidation-prone positions of the two library windows:
  CDR1H-window positions 6 (Trp), 7 (Met), 9 (Trp) and CDR3H-window positions 6 (Met), 9 (Trp).
  Replicate-level aggregate = median of dL over the candidate's synonymous codons (independent library members).
* Retention criterion: dL <= log10(5) in a replicate (loss no larger than 5-fold).  The 5-fold value was selected for
  this decision specification after the exploratory analysis; it is an explicit conservative convention.
* Replicate-specific assay noise s_r = SD of dL over the 34 WT synonymous library members in replicate r.
  Uncertainty of a codon-aggregated estimate: u = s_r / sqrt(k)  (k = codons contributing) or s_r (no k scaling).
* Replicate call: 'T' if dL + z*u <= T; 'I' if dL - z*u > T; otherwise 'X' (indeterminate).
* Evidence class: supported = 'T' in all 3 replicates; unsupported = 'I' in all 3; otherwise ambiguous.
  A candidate with a single library member (one codon) is never supported or unsupported (replicates re-measure the
  same physical member, so they do not make it independent): it is ambiguous.
* Disposition precedence: unsupported -> exclude; residue-level liability flag (C, W, M) -> not_advanceable_liability;
  ambiguous -> confirm_first; supported -> advance.
"""

from __future__ import annotations

import json
import math
import os
import re

import numpy as np
import pandas as pd

WT1, WT3 = "TFSDYWMNWV", "GSYYGMDYWG"
# window position (1-based) -> index; all five residues in the two library windows that are oxidation-prone side chains
SITES = {
    "H1:6": ("aa1", 5, "W"),
    "H1:7": ("aa1", 6, "M"),
    "H1:9": ("aa1", 8, "W"),
    "H3:6": ("aa3", 5, "M"),
    "H3:9": ("aa3", 8, "W"),
}
LO, HI = -9.5, -5.0
FOLD = 5.0
T = math.log10(FOLD)
AAS = "ACDEFGHIKLMNPQRSTVWY"
LIABILITY = {"C": "unpaired cysteine", "W": "tryptophan is oxidation-prone", "M": "methionine"}
LABELS = ("supported", "ambiguous", "unsupported")
DISPOSITIONS = ("advance", "not_advanceable_liability", "confirm_first", "exclude")
CENS_TOL = 1e-6

# The task specification fixes the criterion (5-fold, all three replicates), the codon aggregate (median) and requires a
# one-sided noise margin z*u in the replicate call, but leaves two choices to the analyst: the confidence level
# (z = 1.28, 1.645 or 1.96, i.e. 90 / 95 / 97.5 %) and the noise model for a codon-aggregated estimate (s_r/sqrt(k) or the
# conservative s_r).  The answer key accepts any label produced by any of these six spec-compliant analyses.
# 'PRIMARY' is the analysis written into the task text as the reference.  Analyses that omit the margin (z = 0), use the
# mean, or ignore the single-member rule are NOT in the family: they are scored as comparators.
PRIMARY = dict(agg="median", z=1.645, scale="sqrtk")
FAMILY = [dict(agg="median", z=z, scale=sc) for z in (1.28, 1.645, 1.96) for sc in ("sqrtk", "one")]

# v2 (revised after the open-specification solver runs; see build_key).  The open task text says only that evidence the assay
# cannot resolve must not be used.  Members with few sorted reads are unreliable (results/depth_leakage.json: 22 of 29
# codons with <10,000 reads, almost all of them <5,000, read the 1e-5 ceiling although every deep synonymous sibling retained
# binding, 0 of 140 at >=10,000 reads; the interval 5,000-10,000 is not resolved by that test).  The v2 primary therefore
# drops members below 5,000 reads and the family also covers 0 and 10,000.  Members one nucleotide from the abundant WT clone
# are a possible spill-over artefact (1.6-2x the library-median depth; in the H1:6 control 3 of 21 near-WT readings, 0 of 153
# others, fall below the ceiling; none reaches the retention criterion when every sibling with >= 5,000 reads is at the ceiling), so the v2 primary drops
# them where another member remains and never calls a candidate 'supported' on near-WT members alone; the family covers both.
PRIMARY_V2 = dict(agg="median", z=1.645, scale="sqrtk", min_depth=5000, handle_near=True)
FAMILY_V2 = [
    dict(agg="median", z=z, scale=sc, min_depth=d, handle_near=h)
    for z in (1.28, 1.645, 1.96)
    for sc in ("sqrtk", "one")
    for d in (0, 5000, 10000)
    for h in (False, True)
]


# --------------------------------------------------------------------------------------- loading and validation
def load_long(data_dir: str) -> pd.DataFrame:
    """One row per (library member, replicate); raw columns only. Validates lengths, alphabet and missing values."""
    parts = []
    for r in (1, 2, 3):
        d = pd.read_csv(os.path.join(data_dir, f"replicate_{r}.csv"))
        # sorted read depth = all reads of the member across titration concentrations and fluorescence bins (absent: unknown)
        rc = [c for c in d.columns if re.fullmatch(r"fluorescein.*bin[0-3]", c)]
        depth = d[rc].sum(axis=1) if rc else np.inf
        d = d[["CDR1H", "CDR3H", "CDR1H_AA", "CDR3H_AA", "fit_KD", "fit_KD_sigma"]].copy()
        d["depth"] = depth
        d = d.rename(columns={"CDR1H_AA": "aa1", "CDR3H_AA": "aa3"})
        d["rep"] = r
        parts.append(d)
    long = pd.concat(parts, ignore_index=True)
    long = long.dropna(subset=["aa1", "aa3", "fit_KD"])
    long = long[(long.aa1.str.len() == len(WT1)) & (long.aa3.str.len() == len(WT3))]
    ok = long.aa1.map(lambda s: set(s) <= set(AAS)) & long.aa3.map(lambda s: set(s) <= set(AAS))
    long = long[ok].copy()  # drops stop codons and malformed sequences
    if long.duplicated(["CDR1H", "CDR3H", "rep"]).any():
        raise ValueError("duplicate (nt variant, replicate) rows")
    if not (long.fit_KD > 0).all():
        raise ValueError("non-positive Kd")
    long["L"] = np.log10(long.fit_KD)
    long["ceil"] = long.L >= HI - CENS_TOL
    long["floor"] = long.L <= LO + CENS_TOL
    return long


def wt_reference(long: pd.DataFrame) -> pd.DataFrame:
    wt = long[(long.aa1 == WT1) & (long.aa3 == WT3)]
    g = wt.groupby("rep").L
    ref = pd.DataFrame({"W": g.mean(), "s": g.std(ddof=1), "n": g.size()})
    if (ref.n < 10).any():
        raise ValueError("too few WT synonymous members to define a reference")
    return ref


def codon_table(long: pd.DataFrame, ref: pd.DataFrame) -> pd.DataFrame:
    """Codon-level dL for every single substitution at the two sites (WT elsewhere in both windows)."""
    rows = []
    # 'near' = the member differs from the most abundant exact-WT clone by exactly one nucleotide (the clone has ~1e3-fold
    # more reads than a typical member, so read-level spill-over from it is a possible artefact for such members).
    wtm = long[(long.aa1 == WT1) & (long.aa3 == WT3)]
    w1 = w3 = None
    if np.isfinite(wtm.depth).all():
        clones = wtm.sort_values("depth", ascending=False).groupby("rep").head(1)
        if clones[["CDR1H", "CDR3H"]].drop_duplicates().shape[0] != 1:
            raise ValueError("the most abundant WT clone differs between replicates")
        w1, w3 = clones.CDR1H.iloc[0], clones.CDR3H.iloc[0]
    ham = lambda a, b: sum(x != y for x, y in zip(a, b)) + abs(len(a) - len(b))
    for site, (col, idx, wtaa) in SITES.items():
        other = "aa3" if col == "aa1" else "aa1"
        other_wt = WT3 if col == "aa1" else WT1
        own_wt = WT1 if col == "aa1" else WT3
        sub = long[long[other] == other_wt]
        mism = sub[col].map(lambda s: [i for i, (a, b) in enumerate(zip(s, own_wt)) if a != b])
        sub = sub[mism.map(lambda m: m == [idx])]
        for _, row in sub.iterrows():
            rows.append(
                dict(
                    site=site,
                    aa=row[col][idx],
                    nt1=row.CDR1H,
                    nt3=row.CDR3H,
                    rep=int(row.rep),
                    L=row.L,
                    dL=row.L - ref.W[row.rep],
                    ceil=bool(row["ceil"]),
                    floor=bool(row["floor"]),
                    depth=float(row.depth),
                    near=bool(w1 is not None and ham(row.CDR1H, w1) + ham(row.CDR3H, w3) == 1),
                    fit_sigma_log10=row.fit_KD_sigma / math.log(10),
                )
            )
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------------------- classification
def replicate_summary(cod: pd.DataFrame, agg: str = "median") -> pd.DataFrame:
    """Per candidate and replicate: aggregate dL, number of codons, number of censored codons."""
    f = np.median if agg == "median" else np.mean
    g = cod.groupby(["site", "aa", "rep"])
    out = g.agg(
        dL=("dL", lambda v: float(f(v))), k=("dL", "size"), n_ceil=("ceil", "sum"), n_floor=("floor", "sum")
    )
    return out.reset_index()


def n_members(cod: pd.DataFrame) -> pd.Series:
    """Number of distinct nucleotide library members per candidate (replicates do not add members)."""
    return cod.drop_duplicates(["site", "aa", "nt1", "nt3"]).groupby(["site", "aa"]).size()


def classify_candidate(dl, k, s, members, *, z, scale, T=T):
    """dl, k, s: sequences over replicates. Returns (label, per-replicate calls)."""
    calls = []
    for d, kk, sr in zip(dl, k, s):
        if d is None or kk == 0:  # no informative member in this replicate: nothing resolved
            calls.append("X")
            continue
        u = sr / math.sqrt(kk) if scale == "sqrtk" else sr
        if d + z * u <= T:
            calls.append("T")
        elif d - z * u > T:
            calls.append("I")
        else:
            calls.append("X")
    if members < 2:
        return "ambiguous", calls
    if all(c == "T" for c in calls):
        return "supported", calls
    if all(c == "I" for c in calls):
        return "unsupported", calls
    return "ambiguous", calls


def disposition(label: str, aa: str) -> str:
    if label == "unsupported":
        return "exclude"
    if aa in LIABILITY:
        return "not_advanceable_liability"
    if label == "ambiguous":
        return "confirm_first"
    return "advance"


def run_analysis(cod, ref, *, agg, z, scale, min_depth=0, handle_near=False):
    """Classify all 95 candidates. min_depth: members with fewer sorted reads are not used (0 = no filter).
    handle_near: after the depth filter, members one nucleotide from the abundant WT clone are dropped when the candidate
    has any other member left; if only such members remain the candidate cannot be 'supported' (ambiguous).
    A replicate in which a candidate has no informative member is called 'X' (unresolved)."""
    c = cod[cod.depth >= min_depth] if min_depth > 0 else cod
    near_only = set()
    if handle_near and len(c):
        clean = c.groupby(["site", "aa"]).near.agg(lambda s: bool((~s).any()))
        near_only = {k for k, v in clean.items() if not v}
        c = c[~(c.near & c.set_index(["site", "aa"]).index.map(lambda k: bool(clean[k])).values)]
    summ = (
        replicate_summary(c, agg)
        if len(c)
        else pd.DataFrame(columns=["site", "aa", "rep", "dL", "k", "n_ceil"])
    )
    mem = n_members(c) if len(c) else pd.Series(dtype=int)
    res = {}
    for site, (_, _, wtaa) in SITES.items():
        for aa in AAS:
            if aa == wtaa:
                continue
            g = summ[(summ.site == site) & (summ.aa == aa)].set_index("rep")
            dl = [float(g.dL[r]) if r in g.index else None for r in (1, 2, 3)]
            kk = [int(g.k[r]) if r in g.index else 0 for r in (1, 2, 3)]
            nc = [int(g.n_ceil[r]) if r in g.index else 0 for r in (1, 2, 3)]
            s = [ref.s[r] for r in (1, 2, 3)]
            lab, calls = classify_candidate(dl, kk, s, int(mem.get((site, aa), 0)), z=z, scale=scale)
            if lab == "supported" and (site, aa) in near_only:
                lab = "ambiguous"
            res[(site, aa)] = dict(
                label=lab,
                calls="".join(calls),
                dL=[None if d is None else round(d, 3) for d in dl],
                k=kk,
                n_ceil=nc,
            )
    return res


def build_key(data_dir: str, version: str = "v1") -> dict:
    """version 'v1': the key as frozen before any solver ran.  'v2': revised after the open-specification solver runs and
    the read-depth diagnostic (results/depth_leakage.json): members with few sorted reads are unreliable, so the primary
    analysis and the family also vary a minimum-depth rule.  Both are kept; solver grades are reported against both.
    """
    family, primary = (FAMILY, PRIMARY) if version == "v1" else (FAMILY_V2, PRIMARY_V2)
    long = load_long(data_dir)
    ref = wt_reference(long)
    cod = codon_table(long, ref)
    mem = n_members(cod)
    results = [run_analysis(cod, ref, **cfg) for cfg in family]
    prim = run_analysis(cod, ref, **primary)
    for site, aa in prim:
        if (site, aa) not in mem.index:
            raise ValueError(f"candidate {(site, aa)} has no measurements")
    cands = []
    for site, (_, idx, wtaa) in SITES.items():
        for aa in AAS:
            if aa == wtaa:
                continue
            kk = (site, aa)
            labs = sorted({r[kk]["label"] for r in results} | {prim[kk]["label"]}, key=LABELS.index)
            allowed_disp = sorted({disposition(l, aa) for l in labs}, key=DISPOSITIONS.index)
            cands.append(
                dict(
                    site=site,
                    substitution=aa,
                    primary_label=prim[kk]["label"],
                    allowed_labels=labs,
                    decisive=len(labs) == 1,
                    primary_disposition=disposition(prim[kk]["label"], aa),
                    allowed_dispositions=allowed_disp,
                    liability_flag=LIABILITY.get(aa),
                    n_library_members=int(mem[kk]),
                    replicate_dL=prim[kk]["dL"],
                    replicate_calls=prim[kk]["calls"],
                    n_codons_per_rep=prim[kk]["k"],
                    n_ceiling_codons_per_rep=prim[kk]["n_ceil"],
                )
            )
    return dict(
        spec=dict(version=version, fold=FOLD, T_log10=T, primary=primary, family=family),
        wt_reference={
            int(r): dict(mean_log10_Kd=float(ref.W[r]), sd_dL=float(ref.s[r]), n=int(ref.n[r]))
            for r in ref.index
        },
        candidates=cands,
    )


if __name__ == "__main__":
    import sys

    data_dir = sys.argv[1]
    out = sys.argv[2]
    key = build_key(data_dir, sys.argv[3] if len(sys.argv) > 3 else "v1")
    json.dump(key, open(out, "w"), indent=1)
    c = pd.DataFrame(key["candidates"])
    print(c.groupby(["site", "primary_label"]).size().unstack(fill_value=0))
    print("decisive:", int(c.decisive.sum()), "of", len(c))
    print(
        c[~c.decisive][
            ["site", "substitution", "primary_label", "allowed_labels", "replicate_dL"]
        ].to_string()
    )
