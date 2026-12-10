# Reproduction

Python 3.12.16 with [pinned dependencies](requirements.txt); numbering uses [ANARCI and HMMER](NUMBERING.md). Input locations and checksums are documented in [DATA_SOURCES.md](DATA_SOURCES.md).

```bash
python -m venv .venv
.venv/bin/pip install -r requirements.txt
# Set up .numbering as described in NUMBERING.md
PYTHON=.venv/bin/python NUMBERING_PYTHON=.numbering/bin/python bash scripts/reproduce.sh
```

The workflow acquires source files, verifies checksums, computes assay and structure statistics, generates reference keys, comparator outputs and figures, and runs tests. Use a separate local checkout for detailed results subject to data-use restrictions. The individual analysis components were executed using the pinned environments.

| Scope | Test results |
|---|---|
| With acquired inputs | 84 passed |
| Source-free repository | 81 passed, 3 input-dependent tests skipped |

Source-free tests cover aggregate regression values, synthetic cases and graders. The retained Tite-Seq grade values reproduce as described in [SOLVER_TESTS.md](evals/eval_a_titeseq_evidence/SOLVER_TESTS.md). The pair-additivity structure-only AUCs are 0.449 and 0.464 for 1FLR and 4FAB; an earlier software environment yielded 0.464 and 0.498. Additive binding AUC remains approximately 0.84.
