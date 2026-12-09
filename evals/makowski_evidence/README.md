# Soluble IgG evidence differs from display evidence

Makowski et al. used yeast-displayed single-chain Fabs to screen emibetuzumab mutants and subsequently characterized selected soluble IgGs. The publisher's Source Data workbook contains 4,000 binary sort labels, 126 individual display records and 96 IgG records (including WT). All seven shared columns agree exactly with the 96-row author repository CSV. Figure 6 discusses 70 IgGs; the present analysis uses the larger worksheet population without silently assigning undocumented generation labels.

The screen requires ANT >= WT, OVA <= half WT, and SMP <= half WT, with a one-reported-SD margin on the first two assays. Ten of 95 non-WT IgGs meet this rule, four are borderline, and 81 fail. At zero and two SD the number supported is 13 and 9. SMP has no replicate SD in the workbook; the rule cannot establish viscosity, oxidation, cellular potency or an equilibrium Kd.

A two-endpoint point-estimate rule gives 26 hits, only 10 of which satisfy the full screen. Restricting that rule to SMP <= 0.5 gives 13 hits, 10 satisfying the full rule. Selecting the ten lowest estimated VH pI values retrieves two of the ten; ranking by ANT alone retrieves none, OVA and SMP alone one each. Equal-score ties are broken by sample identifier and reported by the code. These are decision-yield comparators, not prospective prediction experiments.

In 15 non-WT sequences measured in both formats, ANT rank correlation is 0.605 but 11 cross WT when moving between formats. The OVA correlation is -0.275. A display signal divided by expression and normalized to display WT differs from bead-captured soluble IgG signal normalized to control IgGs. Neither is an equilibrium dissociation constant. The overlapping subset is small and selected, so this is evidence of discordance in the paired subset.

The authors separately characterized EM1 and EM2: apparent EC50 of 2.6 ± 0.2 and 2.4 ± 0.3 nM versus 4.4 ± 0.8 nM for WT; lower polyspecificity signals and preserved activity in a cell-proliferation assay. They also reported favorable CS-SINS and melting-temperature measurements. The paper's WT comparison supports the lead conclusions; it does not guarantee a half-WT SMP reduction by the present criterion. The workbook EM1 record (43.06) has SMP 0.73 and EM2 (R2N20) 0.60. Both fail this different, more restrictive screen despite useful follow-up. Do not reinterpret this as evidence that they are inferior clinical candidates. Figure 6 follow-up curves are discussed from the paper; the workbook does not contain their raw values.

Reproduce from the repository root:
    python evals/makowski_evidence/reference.py
    python evals/makowski_evidence/grader.py ANSWER.json results/makowski_key.local.json

The key is generated locally. The task was not tested with human or AI solvers.
