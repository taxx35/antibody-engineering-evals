"""Download every input from its primary host into ../data and verify SHA-256. Fails closed.

No third-party data are redistributed with this package; the licences of the Tite-Seq and AB-Bind data are unverified
(see PROVENANCE.md).  GitHub sources are pinned to commit ids, not branches.  A checksum mismatch deletes the file and
exits non-zero: no analysis is run on unverified data.   Run:  python scripts/00_fetch_data.py
"""
import datetime
import hashlib
import json
import os
import sys
import urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data")
GH = "https://raw.githubusercontent.com"
TITESEQ = "54130c8fc6081bbfa8301c41e1afcfa6a5d79590"     # jbkinney/16_titeseq (HEAD when the analysis was run)
ABBIND = "f5af13df80000ad9e438a6ccf1147bd5f9d55dba"      # sarahsirin/AB-Bind-Database (HEAD when the analysis was run)

# relative path -> (url, sha256 at time of analysis)
SOURCES = {
    "titeseq/replicate_1.csv": (f"{GH}/jbkinney/16_titeseq/{TITESEQ}/data/replicate_1.csv", "e28733dc879de5092976c06a192fb4a1196b5b5ac7d15743b9119dc8f0e8d856"),
    "titeseq/replicate_2.csv": (f"{GH}/jbkinney/16_titeseq/{TITESEQ}/data/replicate_2.csv", "0eb6b74c880b242f1404e28f6898170aeea288d5e757e6295fb44b59b3941807"),
    "titeseq/replicate_3.csv": (f"{GH}/jbkinney/16_titeseq/{TITESEQ}/data/replicate_3.csv", "1f224bb421656d1b00760a6fb7d10736427d21378a20f3fd1afc63da3a7e5ec6"),
    "titeseq/titration_curves.csv": (f"{GH}/jbkinney/16_titeseq/{TITESEQ}/data/titration_curves.csv", "eb2687f449e4360829ea0b3af74bfacc25ad42de9240a6409d16ce42a2e0a29d"),
    "titeseq/KD_fit_log_poiss.py": (f"{GH}/jbkinney/16_titeseq/{TITESEQ}/KD_fit_log_poiss.py", "046617d27b076dca69ce0a31048b53f269505c92f97ded27bfcae9693815b89b"),
    "abbind/AB-Bind_experimental_data.csv": (f"{GH}/sarahsirin/AB-Bind-Database/{ABBIND}/AB-Bind_experimental_data.csv", "078ab9b5c64459d5aa2e39cfdfbabdedcd946fa6bccfb49d81f59df2e175e29f"),
    "abbind/3BDY.pdb": (f"{GH}/sarahsirin/AB-Bind-Database/{ABBIND}/3BDY.pdb", "9da251b6de49c8a0ab223a53651f576d8dc7b8156a978bf27aab41341bd80efe"),
    "abbind/3BE1.pdb": (f"{GH}/sarahsirin/AB-Bind-Database/{ABBIND}/3BE1.pdb", "8f9116037ccef4544d1148fd1aab991dbc4a8ccbc170b0a0413dcd1703fc48dc"),
    "abbind/1N8Z.pdb": (f"{GH}/sarahsirin/AB-Bind-Database/{ABBIND}/1N8Z.pdb", "6625bbb89c4a39a6dd47f12a101c18afd4fdde35003959219b45f9447ac5f182"),
    "pdb/3BDY.pdb": ("https://files.rcsb.org/download/3BDY.pdb", "d17c808e9e905669e67b7b874a19f161155dc575924d98defb253e6d038e417a"),
    "pdb/3BE1.pdb": ("https://files.rcsb.org/download/3BE1.pdb", "48c0131e460e6f3b3078b8ce81443db0a3a60386f753f841d74004020ea39dd2"),
    "pdb/1N8Z.pdb": ("https://files.rcsb.org/download/1N8Z.pdb", "ed934d36503335c6764b08880f9e50933d99eb13b9bf145339cfcaee150eb21e"),
    # original wwPDB coordinate files (wwPDB releases the original PDB archive data under CC0; this does not cover the
    # AB-Bind copies above, which are third-party processed files)
    "pdb/1FLR.pdb": ("https://files.rcsb.org/download/1FLR.pdb", "90359cf6c4ad24cf071f5190a1ba47fdee81baaf3ef1c25376cd563a2ede2076"),
    "pdb/4FAB.pdb": ("https://files.rcsb.org/download/4FAB.pdb", "f42adf4109168582fb0939e6a73cfc395daa2f8a8b9fc80a089540d8b91c8c5b"),
}


def main():
    manifest, bad = {}, []
    for rel, (url, expected) in SOURCES.items():
        path = os.path.join(DATA, rel)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        if not os.path.exists(path):
            req = urllib.request.Request(url, headers={"User-Agent": "antibody-feasibility-fetch/1.0"})
            with urllib.request.urlopen(req, timeout=120) as r, open(path, "wb") as f:
                f.write(r.read())
        h = hashlib.sha256(open(path, "rb").read()).hexdigest()
        if h != expected:
            os.remove(path)                                          # never keep unverified bytes
            bad.append(f"{rel}: sha256 {h} != recorded {expected}")
            continue
        manifest[rel] = dict(url=url, bytes=os.path.getsize(path), sha256=h, status="ok",
                             verified_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"))
        print(f"ok  {rel}")
    if bad:
        sys.exit("CHECKSUM MISMATCH (files deleted, nothing verified was changed):\n  " + "\n  ".join(bad))
    with open(os.path.join(DATA, "MANIFEST.json"), "w") as f:
        json.dump(manifest, f, indent=2)


if __name__ == "__main__":
    main()
