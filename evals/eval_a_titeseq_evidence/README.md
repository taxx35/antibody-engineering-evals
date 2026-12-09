# Binding retention and scientific answer-key adjudication

The anti-fluorescein 4-4-20 scFv was measured by Tite-Seq in three experiments (Adams et al., eLife 2016). The task covers 95 single substitutions at three tryptophans and two methionines in the HCDR library windows. PDB numbering maps Met34 to Kabat H34 and Met105 to H99.

For each replicate the loss is log10(Kd mutant) minus the mean log10(Kd) of synonymous WT members. Collapse candidate codons by median. At the ceiling and floor, a fitted Kd is a bound, not a precise estimate. The five-fold retention limit is a conservative convention selected after inspection, not a clinically validated limit. Call a replicate retained or lost only beyond the stated WT-noise margin. Require all three calls to support either conclusion; incomplete or conflicting evidence is ambiguous. The single-library-member rule avoids counting repeated measurements of the same member as independent sequence support.

The historical v1 family varies margin and codon-count scaling (six methods); v2 adds read-depth and WT-neighbor filtering (36). Primary v1 labels: 12 supported, 23 ambiguous, 60 unsupported. Primary v2: 11, 39, 45. Accepted-label set sizes for v1: 86 singletons, 9 pairs. For v2: 61 singletons, 33 pairs, one triple. A larger union is less discriminating and can accept combinations of labels not produced by any coherent analysis.

Three separate prescriptive solver contexts passed both historical keys. One of three open runs passed v1 and all passed v2. These were the same model family and shared a filesystem; they were not fully isolated. The original pre-test v1 file is unavailable. Historical grades were reproduced functionally, and retained key and comparator results regenerated as identical JSON values. Open runs' best whole-method match counts were 75/67/90 against v1 and 91/89/90 against v2. Prescriptive runs matched 95/95 in each case. These diagnostics cannot establish difficulty or prospective validation.

The depth diagnostic can be regenerated with depth_diagnostics.py. It excludes WT-adjacent members when testing shallow-read dropout. Among tested members with deep synonymous siblings retaining binding, 22/29 below 10,000 reads reach the ceiling versus 0/140 above. This association does not establish independent-observation significance: members are related by amino-acid sequence and replicate. The WT-neighbor control gives 3/21 versus 0/153 sub-ceiling readings but no retention calls. Conditional curve-fitting sigma captures uncertainty under a fitted curve model; it cannot substitute for repeatability across experiments or library-member artifacts.

The structured exercise (task/TASK_structured.md) requires a globally chosen method and reports replicate loss, counts and calls; grade_structured verifies all of them. No historical solver was retested under that exercise. The historical grading thresholds remain unchanged. Only aggregate solver outcomes are distributed. The field method_notes was ungraded in the original version.

Cys/Trp/Met flags are explicit advancement conventions for the task, not universal exclusions in antibody design. No oxidation measurement is available. Binding retention does not establish mitigation of an oxidation liability. The detailed Met figure uses v1 evidence classes and is generated locally from the source data.

## Run

From the repository root:
    python evals/eval_a_titeseq_evidence/run_comparators.py data/titeseq evals/eval_a_titeseq_evidence/results v1
    python evals/eval_a_titeseq_evidence/run_comparators.py data/titeseq evals/eval_a_titeseq_evidence/results v2
    python evals/eval_a_titeseq_evidence/depth_diagnostics.py data/titeseq
    python evals/eval_a_titeseq_evidence/consistency.py data/titeseq evals/eval_a_titeseq_evidence/results/key_v2.json --answer STRUCTURED.json

See the historical comparator and solver summary tables in results/. Candidate-level keys are regenerated locally.
