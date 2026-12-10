# Binding retention and reference adjudication

Three Tite-Seq experiments on the anti-fluorescein 4-4-20 scFv (Adams et al., eLife 2016) measure binding across synonymous library members. The evaluation covers 95 substitutions at three tryptophans and two methionines. PDB numbering maps Met34 to Kabat H34 and Met105 to H99.

## Evidence classification

Within each replicate, calculate log10 Kd loss relative to the mean wild-type synonymous member and summarise each candidate by its synonymous-codon median. The criterion is at most fivefold binding loss. Fitted estimates at assay limits represent bounds. Calls account for WT noise, concordance across all three replicates and physical library-member support. A single library member cannot yield a decisive call.

The six-method v1 reference varies the confidence margin and codon-count scaling. The 36-method v2 reference adds minimum read depth and WT-neighbour handling.

| Reference | Primary supported | Ambiguous | Unsupported | Decisive across reference family |
|---|---:|---:|---:|---:|
| v1 | 12 | 23 | 60 | 86 |
| v2 | 11 | 39 | 45 | 61 |

In v1, 86 candidates have one admissible label and nine have two. In v2, 61 have one, 33 have two and one has three. Per-candidate unions can admit combinations of labels absent from any single coherent method.

## Read-depth diagnostics

Among synonymous members with deep siblings retaining binding, 22/29 with fewer than 10,000 reads reach the assay ceiling, versus 0/140 deeper members. The comparison excludes WT-adjacent members. The WT-neighbour control yields 3/21 versus 0/153 sub-ceiling readings, with no retention calls. Dependence among observations limits interpretation of Fisher p-values. Curve-fitting sigma describes model-conditional uncertainty; replicate measurements and member concordance capture additional assay variation.

## Evaluation and scoring

The historical prescriptive and open specifications are preserved in [task/TASK.md](task/TASK.md) and [task/TASK_open.md](task/TASK_open.md). The [structured task](task/TASK_structured.md) additionally checks evidence against one globally chosen reference method. Cys/Trp/Met advancement flags and the fivefold loss threshold are stipulated decision conventions. The experiment measures binding; oxidation propensity and oxidative stability require separate measurements.

Passing requires a valid complete candidate set, correct claims, zero critical unsupported advancement calls, zero inconsistent dispositions, macro recall of decisive classes ≥ 0.85 and admissible-label accuracy ≥ 0.90. These thresholds were fixed before the historical solver trials. The [solver results](SOLVER_TESTS.md) report the reference-version comparisons.

```bash
python evals/eval_a_titeseq_evidence/run_comparators.py data/titeseq evals/eval_a_titeseq_evidence/results v1
python evals/eval_a_titeseq_evidence/run_comparators.py data/titeseq evals/eval_a_titeseq_evidence/results v2
python evals/eval_a_titeseq_evidence/depth_diagnostics.py data/titeseq
python evals/eval_a_titeseq_evidence/consistency.py data/titeseq evals/eval_a_titeseq_evidence/results/key_v2.json --answer STRUCTURED.json
```

Candidate-level keys are regenerated from the source data.
