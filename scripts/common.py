"""Shared loaders for the antibody-engineering feasibility analyses.

Data are NOT stored in this package. 00_fetch_data.py downloads them from their primary
hosts into ../data/ and verifies SHA-256 checksums.

Conventions
-----------
* Kd is in molar. L = log10(Kd). D = L - L_WT (per replicate, WT = mean of the 34
  synonymous-codon WT variants), so D > 0 means weaker binding than WT.
* The titration series spans 10^-9.5 .. 10^-5 M antigen (array `fl` in the authors' KD_fit_log_poiss.py, line 365),
  so fits reported at exactly 1e-5 are treated as right-censored (>= 10 uM, "no detectable binding") and fits at
  10^-9.5 as left-censored.  This reading of the bounds is mine (inferred from the code and the value pile-ups,
  see results/titeseq_qc.json); it has not been confirmed with the authors.
* Library windows: CDR1H = TFSDYWMNWV (PDB 1FLR heavy-chain residues 28-37),
  CDR3H = GSYYGMDYWG (PDB 1FLR heavy-chain residues 100-109; sequential numbering).
"""
import os
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data")
RES = os.path.join(ROOT, "results")
os.makedirs(RES, exist_ok=True)

WT1, WT3 = "TFSDYWMNWV", "GSYYGMDYWG"
LO, HI = -9.5, -5.0


def load_titeseq_merged():
    """Merge the three Tite-Seq replicates on the (CDR1H, CDR3H) nucleotide pair."""
    parts = []
    for i in (1, 2, 3):
        d = pd.read_csv(os.path.join(DATA, "titeseq", f"replicate_{i}.csv"))
        p = d[["CDR1H", "CDR3H", "CDR1H_AA", "CDR3H_AA", "fit_KD", "fit_KD_sigma", "expression"]].copy()
        p["rep"] = i
        parts.append(p)
    long = pd.concat(parts, ignore_index=True)
    aa = long.groupby(["CDR1H", "CDR3H"])[["CDR1H_AA", "CDR3H_AA"]].agg(
        lambda s: s.dropna().iloc[0] if s.notna().any() else np.nan)
    piv = lambda col, pre: long.pivot(index=["CDR1H", "CDR3H"], columns="rep", values=col).add_prefix(pre)
    m = aa.join(piv("fit_KD", "K")).join(piv("fit_KD_sigma", "S")).join(piv("expression", "E")).reset_index()
    m = m.dropna(subset=["CDR1H_AA", "CDR3H_AA"]).copy()
    for i in (1, 2, 3):
        m[f"L{i}"] = np.log10(m[f"K{i}"])
    m["d1"] = [sum(a != b for a, b in zip(s, WT1)) for s in m.CDR1H_AA]
    m["d3"] = [sum(a != b for a, b in zip(s, WT3)) for s in m.CDR3H_AA]
    m["dtot"] = m.d1 + m.d3
    wt = m[m.dtot == 0]
    for i in (1, 2, 3):
        m[f"En{i}"] = m[f"E{i}"] / wt[f"E{i}"].median()       # display, WT = 1 within replicate
        m[f"D{i}"] = m[f"L{i}"] - wt[f"L{i}"].mean()
        m[f"sl{i}"] = m[f"S{i}"] / np.log(10)                  # fit_KD_sigma is an SD of ln(KD)
    m["En"] = m[["En1", "En2", "En3"]].mean(axis=1)
    return m


def wt_logK(m):
    wt = m[m.dtot == 0]
    return {i: wt[f"L{i}"].mean() for i in (1, 2, 3)}


def mut_labels(cdr1_aa, cdr3_aa):
    out = []
    for cdr, s, w in (("H1", cdr1_aa, WT1), ("H3", cdr3_aa, WT3)):
        out += [f"{cdr}:{i + 1}:{a}" for i, (a, b) in enumerate(zip(s, w)) if a != b]
    return out


def aa_level(m):
    """Collapse synonymous codons to amino-acid variants (median over codons, per replicate)."""
    g = m.groupby(["CDR1H_AA", "CDR3H_AA"])
    aa = g.agg(n_codon=("D1", "size"), d1=("d1", "first"), d3=("d3", "first"), En=("En", "median"),
               **{f"D{i}": (f"D{i}", "median") for i in (1, 2, 3)},
               **{f"En{i}": (f"En{i}", "median") for i in (1, 2, 3)},
               **{f"sl{i}": (f"sl{i}", "median") for i in (1, 2, 3)}).reset_index()
    aa["Dm"] = aa[["D1", "D2", "D3"]].mean(axis=1)
    aa["lnEn"] = np.log(aa.En.clip(lower=0.02))
    aa["muts"] = [mut_labels(a, b) for a, b in zip(aa.CDR1H_AA, aa.CDR3H_AA)]
    return aa


def singles_table(aa):
    s = aa[aa.muts.str.len() == 1].copy()
    s["key"] = s.muts.str[0]
    s = s.drop_duplicates("key")
    s[["cdr", "pos", "aa"]] = pd.DataFrame(s.key.str.split(":").tolist(), index=s.index)
    s["pos"] = s.pos.astype(int)
    return s


def auc(score, positive):
    """Mann-Whitney AUC: probability a random positive scores higher than a random negative."""
    from scipy import stats
    s = np.asarray(score, float)
    y = np.asarray(positive).astype(bool)
    ok = ~np.isnan(s)
    s, y = s[ok], y[ok]
    if y.sum() == 0 or (~y).sum() == 0:
        return np.nan
    return stats.mannwhitneyu(s[y], s[~y]).statistic / (y.sum() * (~y).sum())
