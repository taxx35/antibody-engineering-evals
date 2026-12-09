"""bH1 checks requested at the review: (1) biological assembly and partner chains, residue identity and insertion codes of the
AB-Bind mutation positions in 3BDY (VEGF complex) and 3BE1 (HER2 complex); (2) whether completing the 3BDY assembly with the
symmetry-generated VEGF protomer (REMARK 350, biomolecule 2) changes the burial values; (3) a paired bootstrap of the AUC difference
between burial on the antigen and the residue-type prior, resampling the 34 mutations.

Burial here is a structural contact measure (loss of side-chain-plus-backbone solvent accessibility on complex formation).  It is not
a measured or computed energetic contribution to binding; the ddG values are the energetic readout.
Writes results/bh1_assembly_check.json and results/bh1_paired_auc.json.
"""
import json
import os
import re

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from common import DATA, RES, auc
from structure import THREE, VDW, parse_pdb, shrake_rupley

j = pd.read_csv(os.path.join(RES, "bh1_dual.csv"))
out = {}


def biomt(path, biomolecule, chain):
    """Rotation/translation operators of REMARK 350 for one biomolecule, listed for a chain."""
    lines = [l.rstrip("\n") for l in open(path) if l.startswith("REMARK 350")]
    ops, cur_bm, cur_chains, rows = [], None, [], {}
    for l in lines:
        t = l[10:].strip()
        m = re.match(r"BIOMOLECULE:\s*(\d+)", t)
        if m:
            cur_bm, cur_chains = int(m.group(1)), []
        m = re.match(r"APPLY THE FOLLOWING TO CHAINS:\s*(.*)", t)
        if m:
            cur_chains = [c.strip() for c in m.group(1).replace("AND", ",").split(",") if c.strip()]
        m = re.match(r"BIOMT([123])\s+(\d+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)", t)
        if m and cur_bm == biomolecule and chain in cur_chains:
            rows.setdefault(int(m.group(2)), {})[int(m.group(1))] = [float(m.group(i)) for i in (3, 4, 5, 6)]
    for k in sorted(rows):
        M = np.array([rows[k][1], rows[k][2], rows[k][3]])
        ops.append((k, M[:, :3], M[:, 3]))
    return ops


def residue_dsasa(A, fab, partner_xyz=None, partner_rad=None):
    """Per-residue (chain, seq, ic) loss of Fab solvent accessibility on binding the partner atoms."""
    xyz, rad = A[["x", "y", "z"]].values, A.el.map(VDW).fillna(1.7).values
    f = A.chain.isin(fab).values
    apo = shrake_rupley(xyz[f], rad[f], n=200)
    allx = np.vstack([xyz[f], partner_xyz]) if partner_xyz is not None else xyz[f]
    allr = np.concatenate([rad[f], partner_rad]) if partner_xyz is not None else rad[f]
    holo = shrake_rupley(allx, allr, n=200)[: f.sum()]
    t = A[f].assign(apo=apo, holo=holo)
    g = t.groupby(["chain", "seq", "ic"]).agg(apo=("apo", "sum"), holo=("holo", "sum")).reset_index()
    g["dsasa"] = g.apo - g.holo
    return g


for pid, ag in (("3BDY", "V"), ("3BE1", "A")):
    path = os.path.join(DATA, "pdb", f"{pid}.pdb")
    A = parse_pdb(path)
    prot = A[(A.rec == "ATOM") & A.res.isin(THREE)].reset_index(drop=True)
    rec = {"chains_protein_residues": {c: int(prot[prot.chain == c].drop_duplicates(["seq", "ic"]).shape[0]) for c in sorted(prot.chain.unique())},
           "partner_chain_used_for_burial": ag, "fab_chains": ["H", "L"],
           "insertion_codes_present": sorted({f"{c}{s}{i}" for c, s, i in prot[prot.ic != ""][["chain", "seq", "ic"]].drop_duplicates().itertuples(index=False)})[:40]}
    sub = prot
    fab = ["H", "L"]
    if pid == "3BDY":
        ops = biomt(path, 2, "V")
        rec["remark350_biomolecule2_operators_for_V"] = [k for k, _, _ in ops]
        V = sub[sub.chain == "V"]
        Vp = sub[sub.chain == "V"]
        base = residue_dsasa(sub[sub.chain.isin(fab)], fab, Vp[["x", "y", "z"]].values, Vp.el.map(VDW).fillna(1.7).values)   # asymmetric unit only
        mates = []
        for k, R, t in ops:
            if k == 1:
                continue
            xyz = V[["x", "y", "z"]].values @ R.T + t
            mates.append((xyz, V.el.map(VDW).fillna(1.7).values))
        Fx = sub[sub.chain.isin(fab)][["x", "y", "z"]].values
        for k, (xyz, rad) in zip([k for k, _, _ in ops if k != 1], mates):
            d = cKDTree(xyz).query(Fx)[0]
            rec[f"fab_atoms_within_4A_of_symmetry_VEGF_protomer_op{k}"] = int((d < 4.0).sum())
            rec[f"min_distance_fab_to_symmetry_VEGF_protomer_op{k}_A"] = round(float(d.min()), 2)
        px = np.vstack([V[["x", "y", "z"]].values] + [m[0] for m in mates])
        pr = np.concatenate([V.el.map(VDW).fillna(1.7).values] + [m[1] for m in mates])
        done = residue_dsasa(sub[sub.chain.isin(fab)], fab, px, pr)
        a = base.merge(done, on=["chain", "seq", "ic"], suffixes=("_asu", "_assembly"))
        rec["dsasa_asu_vs_assembly_pearson"] = round(float(np.corrcoef(a.dsasa_asu, a.dsasa_assembly)[0, 1]), 4)
        rec["dsasa_max_abs_change_A2"] = round(float((a.dsasa_asu - a.dsasa_assembly).abs().max()), 2)
        rec["n_fab_residues_with_change_over_1A2"] = int(((a.dsasa_asu - a.dsasa_assembly).abs() > 1).sum())
        a.to_csv(os.path.join(RES, "structure_residue_3BDY_assembly.csv"), index=False)
        lut0 = {(c, int(s_), i): v for c, s_, i, v in zip(a.chain, a.seq, a.ic.fillna(""), a.dsasa_asu)}
        mine = np.array([lut0[(c, int(s_), i)] for c, s_, i in zip(j.chain, j.seq, j.ic.fillna(""))])
        rec["asu_only_dsasa_vs_05_script_max_abs_diff_A2_at_34_positions"] = round(float(np.abs(mine - j.dsa_V.values).max()), 3)
        pos = {(c, int(s_), i) for c, s_, i in zip(j.chain, j.seq, j.ic.fillna(""))}
        sel = a[[(c, int(s_), i) in pos for c, s_, i in zip(a.chain, a.seq, a.ic.fillna(""))]]
        rec["at_34_mutation_positions"] = dict(max_abs_change_A2=round(float((sel.dsasa_asu - sel.dsasa_assembly).abs().max()), 2),
                                               n_positions_changed_over_1A2=int(((sel.dsasa_asu - sel.dsasa_assembly).abs() > 1).sum()),
                                               pearson=round(float(np.corrcoef(sel.dsasa_asu, sel.dsasa_assembly)[0, 1]), 4))
    else:
        Ap = sub[sub.chain == "A"]
        base = residue_dsasa(sub[sub.chain.isin(fab)], fab, Ap[["x", "y", "z"]].values, Ap.el.map(VDW).fillna(1.7).values)
        rec["remark350_note"] = "author-determined unit A+H+L (identity operator): the asymmetric unit already holds the full Fab-HER2 complex"
    # residue identity of every mutation position (wild type in AB-Bind vs the structure)
    chk = j[["mut", "wt", "chain", "seq", "ic"]].copy()
    names = prot.drop_duplicates(["chain", "seq", "ic"]).set_index(["chain", "seq", "ic"]).res
    chk["struct_res"] = [THREE.get(names.get((c, s, i)), None) for c, s, i in zip(chk.chain, chk.seq, chk.ic.fillna(""))]
    rec["mutation_positions"] = int(len(chk))
    rec["wt_identity_matches"] = int((chk.struct_res == chk.wt).sum())
    rec["positions_with_insertion_code"] = chk[chk.ic.fillna("") != ""].mut.tolist()
    out[pid] = rec

json.dump(out, open(os.path.join(RES, "bh1_assembly_check.json"), "w"), indent=1)
print(json.dumps(out, indent=1))

# ---------- paired bootstrap of AUC differences (resampling the 34 mutations, same resample for both predictors)
def paired(score_a, score_b, y, B=10000, seed=0):
    sa, sb, y = np.asarray(score_a, float), np.asarray(score_b, float), np.asarray(y).astype(bool)
    rng = np.random.default_rng(seed)
    est = auc(sa, y) - auc(sb, y)
    d, skipped = [], 0
    for _ in range(B):
        i = rng.integers(0, len(y), len(y))
        if y[i].all() or (~y[i]).all():
            skipped += 1
            continue
        d.append(auc(sa[i], y[i]) - auc(sb[i], y[i]))
    d = np.array(d)
    return dict(auc_a=round(float(auc(sa, y)), 4), auc_b=round(float(auc(sb, y)), 4), diff=round(float(est), 4),
                lo=round(float(np.percentile(d, 2.5)), 4), hi=round(float(np.percentile(d, 97.5)), 4),
                frac_resamples_diff_positive=round(float((d > 0).mean()), 3), n=int(len(y)), n_pos=int(y.sum()), B=B, skipped=skipped, seed=seed)


pa = {}
for hot in (0.8, 1.0, 1.2, 1.5):
    y = j.dd_H >= hot
    pa[f"HER2 hotspot, ddG >= {hot}: burial on HER2 minus residue prior Y/W/R/F"] = paired(j.dsa_H, j.aromatic_R, y)
    pa[f"HER2 hotspot, ddG >= {hot}: burial on HER2 minus residue prior (tie-broken by burial)"] = paired(j.dsa_H, j.aromatic_R + 1e-3 * j.dsa_H, y) if hot == 1.0 else None
pa = {k: v for k, v in pa.items() if v}
pa["VEGF hotspot, ddG >= 1.0: burial on VEGF minus residue prior"] = paired(j.dsa_V, j.aromatic_R, j.dd_V >= 1.0)
# assembly-completed 3BDY burial (needs the CSV written above)
a3 = pd.read_csv(os.path.join(RES, "structure_residue_3BDY_assembly.csv")).fillna({"ic": ""})
lut = {(c, int(s), i): v for c, s, i, v in zip(a3.chain, a3.seq, a3.ic, a3.dsasa_assembly)}
dsa_V_asm = np.array([lut.get((c, int(s), i), np.nan) for c, s, i in zip(j.chain, j.seq, j.ic.fillna(""))])
pa["VEGF hotspot, ddG >= 1.0: assembly-completed burial on VEGF minus residue prior"] = paired(dsa_V_asm, j.aromatic_R, j.dd_V >= 1.0)
pa["AUC with assembly-completed VEGF burial, VEGF hotspot ddG >= 1.0"] = round(float(auc(dsa_V_asm, j.dd_V >= 1.0)), 4)
pa["AUC with ASU-only VEGF burial (as in 05_bh1_specificity.py), VEGF hotspot ddG >= 1.0"] = round(float(auc(j.dsa_V.values, j.dd_V >= 1.0)), 4)
pa["n_positions_without_assembly_value"] = int(np.isnan(dsa_V_asm).sum())
json.dump(pa, open(os.path.join(RES, "bh1_paired_auc.json"), "w"), indent=1)
print(json.dumps(pa, indent=1))
