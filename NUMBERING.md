# Numbering environment

Python 3.12.16; ANARCI 2026.2.13.2 (PyPI distribution); HMMER 3.4 (external hmmscan executable on PATH). This is separate from the modelling environment. HMMER and ANARCI are not redistributed.

    python -m venv .numbering
    .numbering/bin/pip install -r requirements-numbering.txt
    hmmscan -h
    .numbering/bin/python scripts/verify_numbering_environment.py

Install HMMER 3.4 via your operating system or an environment manager; for example bioconda hmmer=3.4. The executed run used the Debian hmmer_3.4+dfsg-2_amd64 package extracted locally. The numberer's bundled ALL.hmm and pressed database files have the SHA-256 values checked by verify_numbering_environment.py. ANARCI and its germline assignments are version-dependent. No downloaded HMM database is silently substituted.
