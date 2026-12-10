# Numbering environment

Numbering uses Python 3.12.16, ANARCI 2026.2.13.2 and HMMER 3.4. Install HMMER 3.4 via an operating-system package or an environment manager (e.g. bioconda) and ensure that `hmmscan` is on PATH.

```bash
python -m venv .numbering
.numbering/bin/pip install -r requirements-numbering.txt
hmmscan -h
.numbering/bin/python scripts/verify_numbering_environment.py
```

The verification script checks SHA-256 values for ANARCI's bundled ALL.hmm and pressed database files. Germline assignments and residue numbering are version-dependent.
