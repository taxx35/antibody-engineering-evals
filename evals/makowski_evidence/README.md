# Emibetuzumab: evidence across assay formats

Makowski et al. screened emibetuzumab mutants as yeast-displayed single-chain Fabs and characterised selected soluble IgGs. The publisher's Source Data workbook contains 4,000 binary sort labels, 126 individual display records and 96 IgG records (including WT). The seven shared columns agree exactly with the author repository CSV; the workbook population exceeds the 70 IgGs discussed in Figure 6.

## Binding and selection

The retrospective screen requires ANT (antigen binding) ≥ WT, OVA (ovalbumin binding) ≤ half WT and SMP (soluble membrane protein binding) ≤ half WT, incorporating a one-SD descriptive margin on ANT and OVA. Ten of 95 non-WT IgGs meet the rule, four are borderline and 81 fail. Zero- and two-SD margins leave 13 and nine supported IgGs. SMP lacks replicate SD.

The two-endpoint point-estimate rule selects 26 IgGs; adding SMP leaves 13. Ten candidates satisfy the full rule. Of the ten highest-ranked candidates under single-metric rankings, lowest VH pI retrieves two supported IgGs, highest ANT zero, lowest OVA one and lowest SMP one. Ties are resolved by sample identifier.

For the 15 non-WT sequences measured in both formats, ANT rank correlation is 0.605; 11 cross the WT binding reference. OVA correlation is −0.275. Yeast display measures binding normalised by expression and display WT, while bead-captured IgG binding is normalised to control IgGs. These single-point measurements differ from equilibrium Kd. The paired subset is small and selected.

The authors separately characterised EM1 and EM2: apparent EC50 values of 2.6 ± 0.2 and 2.4 ± 0.3 nM versus 4.4 ± 0.8 nM for WT, lower polyspecificity signals and preserved cell-proliferation activity. They also reported favourable CS-SINS and melting-temperature measurements. EM1 and EM2 have SMP values of 0.73 and 0.60 in the workbook, above the specified half-WT limit. This retrospective rule captures a particular assay-selection profile, distinct from the broader lead characterisation. Figure 6 follow-up curves are reported in the paper; raw curve values are absent from the workbook.

## Evaluation

[Task specification](TASK.md) · [Reference](reference.py) · [Grader](grader.py)

```bash
python evals/makowski_evidence/reference.py
python evals/makowski_evidence/grader.py ANSWER.json results/makowski_key.local.json
```

The candidate key is generated locally. The evaluation has not undergone solver trials.
