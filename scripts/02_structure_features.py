"""Map the two 10-residue Tite-Seq windows onto the 4-4-20 Fab-fluorescein crystal structures (PDB 1FLR, 1.85 A;
PDB 4FAB, 2.7 A) and compute distance to fluorescein, burial, and pairwise side-chain distances."""
import os

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from common import DATA, RES, WT1, WT3
from structure import MAXASA, THREE, VDW, parse_pdb, shrake_rupley

for pid in ["1FLR", "4FAB"]:
    A = parse_pdb(os.path.join(DATA, "pdb", f"{pid}.pdb"))
    prot = A[(A.rec == "ATOM") & (A.res.isin(THREE))].copy()
    lig = A[A.res == "FLU"]
    H = prot[prot.chain == "H"]
    resid = H.drop_duplicates(["seq", "ic"])[["seq", "ic", "res"]].reset_index(drop=True)
    resid["aa"] = resid.res.map(THREE)
    s = "".join(resid.aa)
    out = []
    for cdr, wt in (("H1", WT1), ("H3", WT3)):
        k = s.find(wt)
        assert k >= 0 and s.find(wt, k + 1) < 0, f"{pid} {cdr}: window not uniquely found"
        out += [(cdr, p + 1, wt[p], resid.seq[k + p], resid.ic[k + p]) for p in range(10)]
    pos = pd.DataFrame(out, columns=["cdr", "pos", "wt", "pdb_seq", "ic"])

    P = prot.reset_index(drop=True)
    xyz = P[["x", "y", "z"]].values
    rad = P.el.map(VDW).fillna(1.7).values
    Ls = lig[["x", "y", "z"]].values
    Lrad = lig.el.map(VDW).fillna(1.7).values
    P["sa_apo"] = shrake_rupley(xyz, rad, n=300)
    P["sa_holo"] = shrake_rupley(np.vstack([xyz, Ls]), np.r_[rad, Lrad], n=300)[:len(P)]
    ltree = cKDTree(Ls)
    rows = []
    for _, r in pos.iterrows():
        sel = P[(P.chain == "H") & (P.seq == r.pdb_seq) & (P.ic == r.ic)]
        sc = sel[~sel.name.isin(["N", "C", "O", "CA"])] if r.wt != "G" else sel[sel.name == "CA"]
        d_all = ltree.query(sel[["x", "y", "z"]].values)[0].min()
        d_sc = ltree.query(sc[["x", "y", "z"]].values)[0].min() if len(sc) else np.nan
        rows.append(dict(r, d_lig=d_all, d_lig_sc=d_sc, rsa_apo=sel.sa_apo.sum() / MAXASA[r.wt],
                         dSASA_lig=(sel.sa_apo - sel.sa_holo).sum()))
    pd.DataFrame(rows).round(3).to_csv(os.path.join(RES, f"structure_residue_{pid}.csv"), index=False)

    heavy = P[P.chain == "H"]

    def scxyz(rr):
        sel = heavy[(heavy.seq == rr.pdb_seq) & (heavy.ic == rr.ic)]
        t = sel[~sel.name.isin(["N", "C", "O", "CA"])] if rr.wt != "G" else sel[sel.name == "CA"]
        return t[["x", "y", "z"]].values if len(t) else sel[sel.name == "CA"][["x", "y", "z"]].values

    pr = []
    for cdr in ("H1", "H3"):
        q = pos[pos.cdr == cdr]
        for _, a in q.iterrows():
            for _, b in q.iterrows():
                if a.pos < b.pos:
                    xa, xb = scxyz(a), scxyz(b)
                    pr.append(dict(cdr=cdr, pi=a.pos, pj=b.pos,
                                   pair_d=np.linalg.norm(xa[:, None] - xb[None], axis=2).min()))
    pd.DataFrame(pr).round(3).to_csv(os.path.join(RES, f"structure_pairs_{pid}.csv"), index=False)
    print(pid, "windows mapped (PDB residues H%d-%d and H%d-%d); ligand heavy atoms %d" % (
        pos.pdb_seq[0], pos.pdb_seq[9], pos.pdb_seq[10], pos.pdb_seq[19], len(lig)))
