# Reproduction and numerical checks

The analyses were executed in Python 3.12.16 using [requirements.txt](requirements.txt). Numbering used ANARCI 2026.2.13.2 and HMMER 3.4. The pinned source checksums, acquisition code and aggregate results are included.

- **Emibetuzumab:** the publisher workbook and the author CSV agreed across 96 records and seven shared columns. The 95-mutant retrospective screen and deterministic grader were executed.
- **Tite-Seq:** both retained answer keys and comparator outputs were regenerated as identical JSON values; all twelve historical solver grades were reproduced. The pre-test v1 file is unavailable, so this establishes functional grade equivalence, not byte identity. The depth and WT-neighbor diagnostics reproduced their reported counts. The structured grader is tested separately and was not used for historical runs.
- **Structural checks:** Kabat mapping and coordinate/assembly comparisons were executed. The bH1 paired AUC difference was +0.0667 (95% bootstrap interval −0.0871 to +0.2381). The current pair-additivity structure-only AUCs are 0.449 and 0.464 (1FLR and 4FAB); another environment gave 0.464 and 0.498. The cause of this version-dependent difference was not isolated, and neither result establishes substantial structure-only discrimination. Additive binding AUC remains about 0.84.

The component commands in [scripts/reproduce.sh](scripts/reproduce.sh) were executed, including acquisition and numbering. The combined wrapper invokes those components; it was not independently executed on another computer. Eighty-four tests passed with acquired source data; 81 passed and three explicitly skipped in the source-free repository. These tests include aggregate regression checks and synthetic cases. Reproduction requires access to cited sources; full response transcripts, candidate keys and row-level experimental outputs are not distributed.

The analyses are retrospective and do not establish prospective difficulty, clinical utility or experimental validation of new designs.
