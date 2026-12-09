"""Kabat (and IMGT) numbering of the 4-4-20 heavy chain in PDB 1FLR and 4FAB with ANARCI, to express the Tite-Seq library windows in a
standard antibody numbering instead of PDB sequential numbering.  Needs ANARCI + HMMER (separate conda environment).
Writes results/kabat_mapping.csv: one row per window residue with PDB number, Kabat and IMGT numbers and residue identity.
"""
import os
import sys

import pandas as pd
from anarci import anarci

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import DATA, RES, WT1, WT3
from structure import THREE, parse_pdb

rows = []
for pid in ("1FLR", "4FAB"):
    A = parse_pdb(os.path.join(DATA, "pdb", f"{pid}.pdb"))
    H = A[(A.rec == "ATOM") & (A.chain == "H") & A.res.isin(THREE)].drop_duplicates(["seq", "ic"]).reset_index(drop=True)
    seq = "".join(H.res.map(THREE))
    nums = {}
    for scheme in ("kabat", "imgt"):
        res, det, _ = anarci([("H", seq)], scheme=scheme, output=False)
        assert res[0] is not None, f"{pid}: ANARCI could not number the heavy chain"
        numbering, start, end = res[0][0]
        idx = start
        m = {}
        for (pos, ins), aa in numbering:
            if aa == "-":
                continue
            assert seq[idx] == aa, f"{pid} {scheme}: numbering misaligned at {idx}"
            m[idx] = f"{pos}{ins.strip()}"
            idx += 1
        nums[scheme] = m
    for cdr, wt in (("H1", WT1), ("H3", WT3)):
        k = seq.find(wt)
        assert k >= 0 and seq.find(wt, k + 1) < 0
        for p in range(10):
            rows.append(dict(pdb=pid, window=cdr, window_pos=p + 1, aa=wt[p], pdb_seq=int(H.seq[k + p]), pdb_ic=H.ic[k + p],
                             kabat=nums["kabat"].get(k + p), imgt=nums["imgt"].get(k + p), chain_type_scheme="H"))
out = pd.DataFrame(rows)
out.to_csv(os.path.join(RES, "kabat_mapping.csv"), index=False)
print(out[out.pdb == "1FLR"].to_string(index=False))
print("same Kabat numbers in 1FLR and 4FAB:", bool((out[out.pdb == "1FLR"].kabat.values == out[out.pdb == "4FAB"].kabat.values).all()))
