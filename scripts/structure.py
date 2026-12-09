"""Minimal PDB parsing and Shrake-Rupley solvent accessibility (no Biopython dependency)."""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

THREE = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H",
         "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
         "TYR": "Y", "VAL": "V"}
VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80}
# Theoretical maximum residue ASA (Tien et al. 2013, Gly-X-Gly), A^2
MAXASA = dict(A=129, R=274, N=195, D=193, C=167, Q=225, E=223, G=104, H=224, I=197, L=201, K=236, M=224, F=240,
              P=159, S=155, T=172, W=285, Y=263, V=174)


def parse_pdb(path):
    rows = []
    for ln in open(path):
        if ln[:6] not in ("ATOM  ", "HETATM"):
            continue
        if ln[16] not in (" ", "A"):          # first alternate location only
            continue
        el = (ln[76:78].strip() or ln[12:16].strip()[0]).upper()
        if el == "H":
            continue
        rows.append(dict(rec=ln[:6].strip(), name=ln[12:16].strip(), res=ln[17:20].strip(), chain=ln[21],
                         seq=int(ln[22:26]), ic=ln[26].strip().upper(), x=float(ln[30:38]), y=float(ln[38:46]),
                         z=float(ln[46:54]), el=el))
    return pd.DataFrame(rows)


def shrake_rupley(xyz, radii, n=300, probe=1.4):
    """Per-atom SASA (A^2), golden-spiral sphere points."""
    i = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * i / n)
    th = np.pi * (1 + 5 ** 0.5) * i
    pts = np.c_[np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)]
    R = radii + probe
    tree = cKDTree(xyz)
    out = np.zeros(len(xyz))
    for a in range(len(xyz)):
        sp = xyz[a] + R[a] * pts
        nb = [j for j in tree.query_ball_point(xyz[a], R[a] + R.max()) if j != a]
        if not nb:
            out[a] = 4 * np.pi * R[a] ** 2
            continue
        d = np.linalg.norm(sp[:, None, :] - xyz[nb][None, :, :], axis=2)
        free = (d >= R[nb][None, :]).all(axis=1)
        out[a] = free.mean() * 4 * np.pi * R[a] ** 2
    return out
