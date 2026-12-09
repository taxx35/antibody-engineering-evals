# Experimental evidence in antibody engineering

How should an engineering decision change when binding measurements disagree, when an assay cannot resolve an effect, or when evidence comes from a different antigen or construct format? Three studies examine these questions using published antibody measurements.

## 1. Emibetuzumab: assay reconciliation

The official Makowski et al. (2022) source workbook links antigen and two nonspecific-binding measurements for 95 mutant IgGs. Twenty-six records pass a point-estimate screen requiring antigen binding at least that of wild type (WT) and ovalbumin binding at most half WT. Adding a half-WT soluble membrane protein (SMP) limit leaves 13, and including one reported standard deviation (SD) for antigen and ovalbumin leaves ten. A shortlist of ten based on VH pI retrieves two of those ten. Of 15 non-WT sequences measured both as yeast-displayed scFabs and soluble IgGs, 11 change sides of the WT antigen-binding reference.

![Evidence reconciliation](figures/aggregate/makowski_decision_yield.png)

The exercise assesses what the measured evidence supports; it does not predict new proteins. The screening criteria are stipulated, the SMP measurements lack replicate SD, and passing the screen does not establish a clinical lead. The paper separately followed up EM1 and EM2 in concentration-dependent binding and other assays, demonstrating why the scope of each decision matters. See [the evaluation](evals/makowski_evidence/README.md) and [task](evals/makowski_evidence/TASK.md).

## 2. Tite-Seq: adjudicating an answer key

The 4-4-20 scFv dataset comprises three titration-library experiments. An assessment of 95 substitutions at five Met/Trp sites separates binding retention, uncertainty and the decision to advance a candidate. The original six-method key gives 86 decisive candidates. The revised 36-method key, written after three open-specification solver runs, gives 61. Read-depth diagnostics reproduce 22 ceiling calls among 29 shallow synonymous members versus none among 140 deeper ones. These observations share proteins and replicates; the nominal Fisher p-value is descriptive.

All three prescriptive responses pass both historical keys. One of three open responses passes v1; all pass v2. No open response exactly matches a single method in the revised family (best agreements: 91, 89 and 90 of 95). This does not establish model difficulty or validate the revised key independently. It motivated a structured supplement that checks a single coherent method and its replicate-level evidence.

![Key adjudication](figures/aggregate/titeseq_key_adjudication.png)

See [methods and historical solver results](evals/eval_a_titeseq_evidence/README.md), [structured exercise](evals/eval_a_titeseq_evidence/task/TASK_structured.md) and [baseline comparisons](evals/eval_a_titeseq_evidence/results/comparators_v2.csv).

## 3. bH1: antigen-specific energetic effects

In 34 paired alanine substitutions, six of ten HER2 hotspots and seven of ten VEGF hotspots show no material loss of binding to the other antigen (binding free-energy loss ≤ 0.5 kcal/mol; hotspot threshold ≥ 1 kcal/mol). Two substitutions are hotspots for both. Solvent burial by the bound antigen and a simple aromatic/arginine prior both have predictive value, but the paired HER2 AUC difference is +0.067 (95% bootstrap interval -0.087 to +0.238). The sample cannot resolve their difference. Physical contact, burial and energetic importance are distinct.

![Energetic specificity](figures/aggregate/bh1_aggregate.png)

The original figures with individual measurements are generated locally; see the artifact release decisions in [DATA_LICENSES.md](DATA_LICENSES.md).

## Reproduction

Python 3.12.16; dependencies in requirements.txt. Numbering uses ANARCI 2026.2.13.2 and HMMER 3.4 in a separate environment ([setup](NUMBERING.md)). Install the dependencies, then:

    python -m venv .venv
    .venv/bin/pip install -r requirements.txt
    .venv/bin/python -m pytest -q tests evals/eval_a_titeseq_evidence/tests

For full reproduction, first install the separate numbering environment as described in [NUMBERING.md](NUMBERING.md), then run:

    PYTHON=.venv/bin/python NUMBERING_PYTHON=.numbering/bin/python bash scripts/reproduce.sh

The first test run needs no downloaded datasets; tests requiring source files explicitly skip. The reproduction script acquires pinned inputs, verifies hashes, executes analyses, regenerates keys/comparators and plots, and runs tests. Acquisition is not a grant of redistribution rights. [DATA_SOURCES.md](DATA_SOURCES.md) describes the original studies.

See [REPRODUCTION.md](REPRODUCTION.md) for validation details and limitations.

Run full reproduction in a separate local checkout. It generates detailed outputs that are not included in this repository because of data-use restrictions.

## Attribution and licence

The analyses and code were developed with AI assistance; all experimental measurements come from the cited studies. Original code is licensed under [MIT](LICENSE). External materials remain subject to the terms in [DATA_LICENSES.md](DATA_LICENSES.md).
