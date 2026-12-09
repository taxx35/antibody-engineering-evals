"""Validate the structure handling used for the 4-4-20 analysis (PDB 1FLR, 4FAB).

1. Content of each file: chains, residue counts, hetero groups, alternate locations, insertion codes, occupancy and missing
   residues (REMARK 465) in the two library windows, biological assembly (REMARK 350).
2. Residue identity: the 10-residue library windows map uniquely and contiguously onto heavy-chain residues.
3. Solvent accessibility: the package's Shrake-Rupley implementation (structure.py) against Biopython's ShrakeRupley
   (independent implementation and radii table) on the same atoms, at several point densities.
FreeSASA could not be installed in the workspace (no wheel for this Python), so Biopython is the reference.
Writes results/structure_validation.json.
"""
import json
import os
import re
import sys
import warnings

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import DATA, RES, WT1, WT3
from structure import MAXASA, THREE, VDW, parse_pdb, shrake_rupley
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley

out = {}
for pid in ("1FLR", "4FAB"):
    path = os.path.join(DATA, "pdb", f"{pid}.pdb")
    lines = open(path).read().splitlines()
    rec = {}
    A = parse_pdb(path)
    prot = A[(A.rec == "ATOM") & A.res.isin(THREE)]
    rec["chains"] = {c: int(prot[prot.chain == c].drop_duplicates(["seq", "ic"]).shape[0]) for c in sorted(prot.chain.unique())}
    rec["hetero_groups"] = A[A.rec == "HETATM"].groupby("res").size().to_dict()
    rec["altloc_atom_lines"] = sum(1 for l in lines if l[:6] in ("ATOM  ", "HETATM") and l[16] not in (" ",))
    rec["remark_350"] = [l[10:].strip() for l in lines if l.startswith("REMARK 350") and ("BIOMOLECULE" in l or "APPLY THE FOLLOWING TO CHAINS" in l or "AUTHOR DETERMINED" in l or "SOFTWARE DETERMINED" in l)]
    rec["remark_465_missing_heavy_chain_residues"] = len([l for l in lines if l.startswith("REMARK 465") and re.match(r"REMARK 465\s+\w{3}\s+H\s", l)])
    H = prot[prot.chain == "H"].drop_duplicates(["seq", "ic"]).reset_index(drop=True)
    seq = "".join(H.res.map(THREE))
    win = {}
    for cdr, wt in (("H1", WT1), ("H3", WT3)):
        k = seq.find(wt)
        unique = k >= 0 and seq.find(wt, k + 1) < 0
        r = H.iloc[k:k + 10]
        win[cdr] = dict(unique=bool(unique), first=f"{r.seq.iloc[0]}{r.ic.iloc[0]}", last=f"{r.seq.iloc[-1]}{r.ic.iloc[-1]}",
                        contiguous_numbering=bool((np.diff(r.seq.values) == 1).all() and not r.ic.astype(bool).any()),
                        insertion_codes=sorted(set(r.ic) - {""}))
        occ = [float(l[54:60]) for l in lines if l[:6] == "ATOM  " and l[21] == "H" and int(l[22:26]) in set(r.seq) and l[26].strip() == ""]
        win[cdr]["min_occupancy"] = min(occ) if occ else None
    rec["windows"] = win

    # SASA: own implementation vs Biopython on identical atoms (protein heavy atoms of the first altloc)
    P = prot.reset_index(drop=True)
    xyz = P[["x", "y", "z"]].values
    rad = P.el.map(VDW).fillna(1.7).values
    own = {n: shrake_rupley(xyz, rad, n=n) for n in (100, 300, 960)}
    # identical input for both implementations: standard-residue ATOM lines, first alternate location only, no waters or ligands
    tmp = os.path.join(os.environ.get("TMPDIR", "/tmp"), f"{pid}_protein_only.pdb")
    keep = [(l[:16] + " " + l[17:]) for l in lines if l[:6] == "ATOM  " and l[17:20].strip() in THREE and l[16] in (" ", "A")
            and (l[76:78].strip() or l[12:16].strip()[0]).upper() != "H"]
    open(tmp, "w").write("\n".join(keep) + "\nEND\n")
    bp = {}
    for n in (100, 300, 960):
        s = PDBParser(QUIET=True).get_structure(pid, tmp)
        ShrakeRupley(probe_radius=1.4, n_points=n).compute(s, level="A")
        key = {}
        for a in s[0].get_atoms():
            res = a.get_parent()
            key[(res.get_parent().id, res.id[1], res.id[2].strip().upper(), a.get_id())] = a.sasa
        bp[n] = np.array([key.get((r.chain, r.seq, r.ic, r["name"]), np.nan) for _, r in P.iterrows()])
    # holo state (protein + fluorescein) for the burial-by-ligand quantity used downstream
    lig = A[A.res == "FLU"]
    holo_lines = keep + [l for l in lines if l[:6] == "HETATM" and l[17:20].strip() == "FLU" and l[16] in (" ", "A")]
    tmp2 = os.path.join(os.environ.get("TMPDIR", "/tmp"), f"{pid}_holo.pdb")
    open(tmp2, "w").write("\n".join(holo_lines) + "\nEND\n")
    s = PDBParser(QUIET=True).get_structure(pid, tmp2)
    ShrakeRupley(probe_radius=1.4, n_points=960).compute(s, level="A")
    keyh = {(a.get_parent().get_parent().id, a.get_parent().id[1], a.get_parent().id[2].strip().upper(), a.get_id()): a.sasa for a in s[0].get_atoms() if a.get_parent().id[0] == " "}
    P["bp_holo960"] = [keyh.get((r.chain, r.seq, r.ic, r["name"]), np.nan) for _, r in P.iterrows()]
    own_holo = shrake_rupley(np.vstack([xyz, lig[["x", "y", "z"]].values]), np.r_[rad, lig.el.map(VDW).fillna(1.7).values], n=300)[:len(P)]
    P["own_holo300"] = own_holo
    P["own300"] = own[300]
    P["bp960"] = bp[960]
    ok = P.bp960.notna()
    res_tab = P[ok].groupby(["chain", "seq", "ic", "res"]).agg(own=("own300", "sum"), bp=("bp960", "sum")).reset_index()
    res_tab["rsa_own"] = res_tab.own / res_tab.res.map(THREE).map(MAXASA)
    res_tab["rsa_bp"] = res_tab.bp / res_tab.res.map(THREE).map(MAXASA)
    sa = dict(n_atoms=int(len(P)), atoms_unmatched=int((~ok).sum()),
              atom_corr_own300_vs_bp960=float(np.corrcoef(P.own300[ok], P.bp960[ok])[0, 1]),
              residue_corr=float(np.corrcoef(res_tab.own, res_tab.bp)[0, 1]),
              residue_max_abs_diff_A2=float((res_tab.own - res_tab.bp).abs().max()),
              residue_median_abs_diff_A2=float((res_tab.own - res_tab.bp).abs().median()),
              total_sasa_own300=float(res_tab.own.sum()), total_sasa_bp960=float(res_tab.bp.sum()),
              own_100_vs_960_total=float(own[100].sum() / own[960].sum()), bp_100_vs_960_total=float(np.nansum(bp[100]) / np.nansum(bp[960])))
    # classification used downstream: RSA < 0.20 = buried
    both = (res_tab.rsa_own < 0.2) == (res_tab.rsa_bp < 0.2)
    sa["buried_class_agreement_rsa_lt_0.2"] = float(both.mean())
    # ligand-burial quantity (apo - holo per residue) used in the burial analysis
    P["dsasa_own"] = P.own300 - P.own_holo300
    P["dsasa_bp"] = P.bp960 - P.bp_holo960
    dt = P.groupby(["chain", "seq", "ic"]).agg(own=("dsasa_own", "sum"), bp=("dsasa_bp", "sum")).reset_index()
    sa["ligand_burial_residue_corr"] = float(np.corrcoef(dt.own, dt.bp)[0, 1])
    sa["ligand_burial_max_abs_diff_A2"] = float((dt.own - dt.bp).abs().max())
    sa["ligand_burial_residues_gt_5A2_own_vs_bp"] = [int((dt.own > 5).sum()), int((dt.bp > 5).sum()), int(((dt.own > 5) & (dt.bp > 5)).sum())]
    k1 = H.seq[H.res.map(THREE) == "M"]
    focus = res_tab[(res_tab.chain == "H") & (res_tab.res == "MET") & res_tab.seq.isin([34, 105])]
    sa["met_residues"] = focus.round(3).to_dict("records")
    rec["sasa_validation"] = sa
    out[pid] = rec
    print(pid, json.dumps({k: rec[k] for k in ("chains", "hetero_groups", "altloc_atom_lines", "remark_350", "remark_465_missing_heavy_chain_residues", "windows")}, default=str))
    print(pid, "SASA:", json.dumps(sa, default=str))
json.dump(out, open(os.path.join(RES, "structure_validation.json"), "w"), indent=1, default=str)
