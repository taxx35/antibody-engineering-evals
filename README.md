# Experimental evidence in antibody engineering

[![Tests](https://github.com/taxx35/antibody-engineering-evals/actions/workflows/tests.yml/badge.svg)](https://github.com/taxx35/antibody-engineering-evals/actions/workflows/tests.yml) [![Licence: MIT](https://img.shields.io/badge/licence-MIT-blue.svg)](LICENSE) [![81 passed, 3 skipped](https://img.shields.io/badge/CI%20tests-81%20passed%2C%203%20skipped-brightgreen)](https://github.com/taxx35/antibody-engineering-evals/actions/runs/50782057657) ![Python 3.12](https://img.shields.io/badge/python-3.12-blue.svg)

Reproducible reference analyses for antibody binding evidence, assay interpretation and scientific evaluation. The public demonstration is synthetic; the published studies are retained as retrospective research.

## Public demonstration

[Worked example report](examples/binding-evidence/report.md) · [Printable HTML report](examples/binding-evidence/report.html) · [Synthetic task input](examples/binding-evidence/prompt.md)

The example illustrates deterministic evidence adjudication, uncertainty and unsupported-claim checks for eight simulated substitutions. It is separate from private held-out evaluation cases. No commercial rights to the underlying published research datasets are implied.

| Research system | Question | Principal finding |
|---|---|---|
| 4-4-20 (Tite-Seq) | Which substitutions retain binding across replicate experiments? | 61/95 candidates have decisive labels across the expanded reference family. |
| bH1 | How well does structure identify antigen-specific hotspots? | HER2 burial AUC 0.863; residue-type prior AUC 0.796. Paired difference +0.067 (95% interval −0.087 to +0.238). |

## 1. Tite-Seq: uncertainty in mutational measurements

Three 4-4-20 scFv titration-library experiments provide replicate binding measurements for 95 substitutions at five Met/Trp sites. Synonymous library members give an internal measure of assay variability. Among members with deep synonymous siblings that retain binding, 22/29 below 10,000 reads reach the assay ceiling, compared with 0/140 at greater depth. Members share sequences and replicates, so these counts are descriptive.

The reference combines binding loss, replicate agreement, library-member support and a fivefold retention criterion. Expanding the six-method family (v1) to 36 methods (v2), including depth and WT-neighbour handling, reduces decisive labels from 86 to 61 of 95.

![Tite-Seq reference adjudication](figures/aggregate/titeseq_key_adjudication.png)

*Panel a: numbers of candidates by accepted-label set size. Panel b: best agreement across all 95 candidates with any single reference method, for the six historical solver responses. The expanded v2 family was defined after the open-specification trials.*

[Evidence methods](evals/eval_a_titeseq_evidence/README.md) · [Solver results](evals/eval_a_titeseq_evidence/SOLVER_TESTS.md) · [Structured task](evals/eval_a_titeseq_evidence/task/TASK_structured.md)

## 2. bH1: antigen-specific energetics

Among 34 paired alanine substitutions, six of ten HER2 hotspots and seven of ten VEGF hotspots show binding loss ≤ 0.5 kcal/mol for the other antigen. Two are hotspots on both antigens (loss ≥ 1 kcal/mol). Own-antigen burial distinguishes HER2 hotspots with AUC 0.863 versus 0.796 for a Y/W/R/F residue-type prior. The paired bootstrap interval for the difference spans zero.

![bH1 energetic specificity and AUC comparisons](figures/aggregate/bh1_aggregate.png)

*Panel a: antigen-specific hotspots among ten hotspots per antigen. Panel b: AUCs with 95% mutation-bootstrap intervals. Trastuzumab/HER2 is evaluated on the 18 shared substitutions; all other comparisons use 34. Panel c: paired AUC difference for HER2 burial minus the residue-type prior (34 mutations).*

[Aggregate results](results/bh1_specificity.json) · [Paired AUC estimates](results/bh1_paired_auc.json) · [Supplementary analyses](SUPPLEMENTARY.md)

> **Research archive only.** The emibetuzumab material below is a retrospective study of published measurements. It is excluded from client-facing benchmark samples, commercial tasksets and paid deliverables unless all required rights are established.

## 3. Historical research: emibetuzumab multi-assay selection

Makowski et al. (2022) characterised 95 mutant soluble IgGs in the source workbook. Of these, 26 have antigen binding at least that of wild type (WT) and ovalbumin binding at most half WT. Adding a half-WT soluble membrane protein criterion leaves 13; including one reported standard deviation as a descriptive margin on the antigen and ovalbumin measurements leaves ten. VH pI ranking recovers two of these ten in a ten-candidate shortlist.

![Emibetuzumab screen and shortlist yield](figures/aggregate/makowski_decision_yield.png)

*ANT: antigen binding; OVA: ovalbumin binding; SMP: soluble membrane protein binding. Panel b shows recovery of the ten screen-supported IgGs; the dashed line marks maximum possible recovery.*

Eleven of 15 non-WT sequences measured as both yeast-displayed scFabs and soluble IgGs change sides of the WT antigen-binding reference. The display assay normalises binding by expression and display WT, whereas the soluble assay measures bead-captured IgG relative to control IgGs. Construct format and normalisation therefore matter for comparing binding evidence. SMP lacks a replicate SD in the workbook. The thresholds define a retrospective selection exercise.

[Analysis and assay interpretation](evals/makowski_evidence/README.md) · [Historical research task](evals/makowski_evidence/TASK.md)

## Reproduction

```bash
python -m venv .venv
.venv/bin/pip install -r requirements.txt
.venv/bin/python -m pytest -q tests evals/eval_a_titeseq_evidence/tests
```

Or in a container: `docker build -t antibody-engineering-evals . && docker run --rm antibody-engineering-evals`.

[Full reproduction](REPRODUCTION.md) includes source acquisition and the separate [numbering environment](NUMBERING.md). [Data sources](DATA_SOURCES.md) describes the original measurements.

## Related work

- [Synthetic example](examples/binding-evidence/report.md): an illustrative public evidence-adjudication case, separate from proprietary and held-out evaluation material.
- [antibody-developability-analysis](https://github.com/taxx35/antibody-developability-analysis): sequence descriptors and experimental antibody developability across the Jain panels.

## Licence

Original code and associated documentation are licensed under [MIT](LICENSE). External materials are subject to their respective [data licences](DATA_LICENSES.md).
