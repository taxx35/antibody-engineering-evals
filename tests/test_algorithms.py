"""Unit tests of the algorithms in scripts/structure.py and scripts/common.py (synthetic inputs with analytic answers)."""
import math
import os
import sys

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "scripts"))
import common  # noqa: E402
import structure as S  # noqa: E402


# ------------------------------------------------------------------ Shrake-Rupley SASA
def test_isolated_atom_area_is_the_probe_inflated_sphere():
    a = S.shrake_rupley(np.zeros((1, 3)), np.array([1.7]), n=300)[0]
    assert a == pytest.approx(4 * math.pi * (1.7 + 1.4) ** 2)


def test_two_touching_spheres_match_the_analytic_cap_removal():
    d, r = 3.0, 1.7
    R = r + 1.4
    h = R - d / 2                                    # height of the cap of each inflated sphere that lies inside the other
    expect = 2 * (4 * math.pi * R ** 2 - 2 * math.pi * R * h)
    got = S.shrake_rupley(np.array([[0, 0, 0], [d, 0, 0.0]]), np.array([r, r]), n=2000).sum()
    assert got == pytest.approx(expect, rel=0.01)


def test_fully_enclosed_atom_has_zero_area():
    rng = np.random.default_rng(0)
    shell = rng.normal(size=(200, 3))
    shell = 1.5 * shell / np.linalg.norm(shell, axis=1)[:, None]
    xyz = np.vstack([[0, 0, 0], shell])
    a = S.shrake_rupley(xyz, np.full(len(xyz), 1.7), n=300)
    assert a[0] == pytest.approx(0.0, abs=1e-9)


def test_area_is_invariant_to_translation_and_rotation_within_sampling_error():
    rng = np.random.default_rng(1)
    xyz = rng.uniform(0, 8, size=(40, 3))
    rad = rng.choice([1.55, 1.7, 1.8], 40)
    base = S.shrake_rupley(xyz, rad, n=960).sum()
    th = 0.7
    rot = np.array([[math.cos(th), -math.sin(th), 0], [math.sin(th), math.cos(th), 0], [0, 0, 1]])
    assert S.shrake_rupley(xyz @ rot.T + 5.0, rad, n=960).sum() == pytest.approx(base, rel=0.01)


def test_adding_neighbours_never_increases_the_area_of_an_atom():
    xyz = np.array([[0, 0, 0], [3.2, 0, 0], [0, 3.2, 0.0]])
    rad = np.full(3, 1.7)
    alone = S.shrake_rupley(xyz[:1], rad[:1])[0]
    with_two = S.shrake_rupley(xyz, rad)[0]
    assert with_two < alone


def test_max_asa_table_covers_all_twenty_residues_and_gly_is_smallest():
    assert set(S.MAXASA) == set(S.THREE.values()) and len(S.MAXASA) == 20
    assert min(S.MAXASA, key=S.MAXASA.get) == "G" and max(S.MAXASA, key=S.MAXASA.get) == "W"


# ------------------------------------------------------------------ PDB parsing
def atom(serial, name, res, chain, seq, x, el, rec="ATOM  ", alt=" ", ic=" "):
    return (f"{rec}{serial:5d} {name:<4s}{alt}{res:>3s} {chain}{seq:4d}{ic}   {x:8.3f}{0:8.3f}{0:8.3f}  1.00 20.00          {el:>2s}")


def test_parse_pdb_skips_hydrogens_and_second_altlocs_and_keeps_insertion_codes(tmp_path):
    lines = [atom(1, "N", "ALA", "H", 10, 0.0, "N"), atom(2, "CA", "ALA", "H", 10, 1.5, "C"),
             atom(3, "HA", "ALA", "H", 10, 2.0, "H"), atom(4, "CB", "ALA", "H", 10, 3.0, "C", alt="A"),
             atom(5, "CB", "ALA", "H", 10, 3.4, "C", alt="B"), atom(6, "CA", "SER", "H", 52, 5.0, "C", ic="A"),
             atom(7, "O", "HOH", "H", 301, 9.0, "O", rec="HETATM")]
    p = tmp_path / "t.pdb"
    p.write_text("\n".join(lines) + "\n")
    d = S.parse_pdb(str(p))
    assert len(d) == 5                                              # H and altloc B dropped
    assert sorted(d.name) == ["CA", "CA", "CB", "N", "O"]            # N, CA, CB(altloc A), SER CA, water O
    assert d[d.res == "SER"].ic.iloc[0] == "A" and d[d.res == "SER"].seq.iloc[0] == 52
    assert d[d.rec == "HETATM"].shape[0] == 1


# ------------------------------------------------------------------ common helpers
def test_auc_known_values():
    assert common.auc([1, 2, 3, 4], [0, 0, 1, 1]) == 1.0
    assert common.auc([4, 3, 2, 1], [0, 0, 1, 1]) == 0.0
    assert common.auc([1, 1, 1, 1], [0, 0, 1, 1]) == 0.5
    assert np.isnan(common.auc([1, 2, 3], [1, 1, 1]))                # one class only
    assert common.auc([1, np.nan, 3, 4], [0, 0, 1, 1]) == 1.0        # NaN scores dropped


def test_mut_labels_report_only_changed_positions():
    wt1, wt3 = common.WT1, common.WT3
    assert common.mut_labels(wt1, wt3) == []
    m = wt1[:6] + "L" + wt1[7:]
    assert common.mut_labels(m, wt3) == ["H1:7:L"]
    assert common.mut_labels(m, wt3[:5] + "A" + wt3[6:]) == ["H1:7:L", "H3:6:A"]


def test_wt_windows_have_expected_length_and_composition():
    assert len(common.WT1) == len(common.WT3) == 10
    assert common.WT1[6] == "M" and common.WT3[5] == "M" and common.WT1[5] == "W"
    assert common.LO == -9.5 and common.HI == -5.0
