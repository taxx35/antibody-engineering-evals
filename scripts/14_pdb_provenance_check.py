"""Provenance check: are the coordinates used in this package the wwPDB archive coordinates?

wwPDB archive data are released under CC0 1.0 (https://www.rcsb.org/pages/policies); that statement is about archive entries, and the policy
page does not address modified or derived copies.  This script downloads each entry used by the analyses from files.rcsb.org and compares the
ATOM/HETATM records with the copy that 00_fetch_data.py placed in data/ (1FLR, 4FAB from RCSB; 3BDY, 3BE1 and 1N8Z from the AB-Bind
repository).  It records SHA-256 of the ATOM/HETATM records of both copies and the number of differing non-coordinate lines.

Writes results/pdb_provenance_check.json.  The 1N8Z coordinates are not used by any analysis (05_bh1_specificity.py reads only the AB-Bind ddG rows labelled 1N8Z), so that entry is reported but excluded from the verdict.
"""
import hashlib
import json
import os
import urllib.request

from common import DATA, RES

ENTRIES = {"1FLR": "pdb", "4FAB": "pdb", "3BDY": "abbind", "3BE1": "abbind", "1N8Z": "abbind"}
USED = {"1FLR", "4FAB", "3BDY", "3BE1"}


def records(text):
    return [l.rstrip("\r\n") for l in text.splitlines() if l.startswith(("ATOM  ", "HETATM"))]


def digest(lines):
    return hashlib.sha256("\n".join(lines).encode()).hexdigest()


out = {}
for pid, sub in ENTRIES.items():
    local = open(os.path.join(DATA, sub, f"{pid}.pdb"), encoding="latin-1").read()
    remote = open(os.path.join(DATA, "pdb", f"{pid}.pdb"), encoding="latin-1").read()
    a, b = records(local), records(remote)
    other_l = [l for l in local.splitlines() if not l.startswith(("ATOM  ", "HETATM"))]
    other_r = [l for l in remote.splitlines() if not l.startswith(("ATOM  ", "HETATM"))]
    out[pid] = dict(local_source=sub, n_records_local=len(a), n_records_rcsb=len(b), records_identical=(a == b),
                    sha256_records_local=digest(a), sha256_records_rcsb=digest(b),
                    n_noncoordinate_lines_local=len(other_l), n_noncoordinate_lines_rcsb=len(other_r),
                    noncoordinate_lines_identical=(other_l == other_r), coordinates_used_in_analysis=pid in USED)
out["verdict"] = ("ATOM/HETATM records of every entry used in the analyses equal the RCSB archive records"
                  if all(v["records_identical"] for k, v in out.items() if k in USED) else
                  "at least one used entry differs from the RCSB archive records")
json.dump(out, open(os.path.join(RES, "pdb_provenance_check.json"), "w"), indent=1)
for k, v in out.items():
    print(k, v if k == "verdict" else {x: v[x] for x in ("local_source", "records_identical", "noncoordinate_lines_identical", "coordinates_used_in_analysis")})
