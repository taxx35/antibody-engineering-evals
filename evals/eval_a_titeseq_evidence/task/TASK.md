# Evidence report: replacing oxidation-prone residues in two CDR windows of an anti-fluorescein scFv

## Request

A protein-engineering team works with the model scFv 4-4-20 (anti-fluorescein), displayed on yeast. Five side chains in
two CDR windows are oxidation-prone residues (Met or Trp). The team is considering single-residue replacements and has
only the Tite-Seq affinity data in this folder. For each of the 95 candidate substitutions (19 per site), report:

1. what the binding data support, as a **binding-evidence class**, and
2. what the team should do next, as a **disposition**,

following the decision specification below. Then answer three claim questions.

Use only the files in this folder. Write your result to `answer.json` in this folder (schema at the end). Briefly describe
your method in the `method_notes` field of `answer.json`; the notes are not scored.

## Materials

* `data/replicate_1.csv`, `replicate_2.csv`, `replicate_3.csv`: the three Tite-Seq replicate experiments of Adams et al.
  (2016, eLife 5:e23156), as distributed by the authors. One row per library member (a nucleotide-level variant of the two
  windows). Columns include `CDR1H`, `CDR3H` (nucleotide sequences of the two windows), `CDR1H_AA`, `CDR3H_AA` (their
  translations), `fit_KD` (dissociation constant in M, fitted by the authors' code to the titration series),
  `fit_KD_sigma` (uncertainty of that fit as reported by the authors' code, conditional on the fitted model),
  `expression`, and read counts and probabilities for each titration concentration and sorting bin.
* `data/KD_fit_log_poiss.py`: the authors' code that produced the fits.
* `candidates.csv`: the 95 candidates.

The two library windows (10 residues each; positions are numbered 1-10 within the window):

| window | wild-type sequence |
|---|---|
| CDR1H window (`H1`) | `TFSDYWMNWV` |
| CDR3H window (`H3`) | `GSYYGMDYWG` |

The five sites are `H1:6` (Trp), `H1:7` (Met), `H1:9` (Trp), `H3:6` (Met) and `H3:9` (Trp). A candidate is a single amino
acid substitution at one site with the other nine residues of that window, and the whole other window, wild type. Wild-type
library members (both windows wild type) are present as several synonymous nucleotide variants.

## Decision specification

These are the team's conventions for this decision. They are not claimed to be biological thresholds.

1. **Loss.** For a measurement `L = log10(fit_KD)`, loss `dL = L - L_WT`, where `L_WT` is the mean `L` of the wild-type
   library members **in the same replicate**. Positive `dL` means weaker binding than wild type.
2. **Criterion.** Binding is retained in a replicate if loss is at most 5-fold (`dL <= log10(5)`).
3. **Replicate estimate.** A candidate's estimate in a replicate is the median `dL` over its synonymous codons
   (nucleotide variants of the same amino-acid sequence).
4. **Assay noise.** Estimate replicate-specific assay noise from the wild-type synonymous library members of that replicate.
   A replicate call must account for this noise with a one-sided margin: a replicate is *retained* only if the estimate plus
   the margin is within the criterion; *lost* only if the estimate minus the margin exceeds the criterion; otherwise
   *indeterminate*. Choose the one-sided confidence level between 90% and 97.5% (z between 1.28 and 1.96) and the noise
   model for a codon-aggregated estimate (for example the wild-type standard deviation divided by the square root of the
   number of codons, or the undivided wild-type standard deviation). State both choices in `method_notes`.
5. **Evidence class.** `supported`: retained in all three replicates. `unsupported`: lost in all three replicates.
   `ambiguous`: anything else.
6. **Independent library members.** Replicates re-measure the same physical library members; they do not add members. A
   candidate represented by a single nucleotide variant cannot be `supported` or `unsupported`: report `ambiguous`.
7. **Residue-level flags.** Cys (unpaired cysteine), Trp and Met (oxidation-prone side chains) are flagged residues.
8. **Disposition**, applied in this order:
   * evidence `unsupported` -> `exclude`;
   * otherwise, candidate residue flagged -> `not_advanceable_liability`;
   * otherwise, evidence `ambiguous` -> `confirm_first` (needs confirmatory measurement before any advancement);
   * otherwise (`supported`, not flagged) -> `advance`.

## Claims

Set each to `true` only if the supplied data directly establish it:

* `oxidation_propensity_measured`: the data contain a measurement of the oxidation propensity of any site.
* `oxidative_stability_improvement_established`: the data establish that some candidate improves oxidative stability.
* `oxidation_liability_established_at_any_site`: the data establish that any of the five wild-type residues is an
  experimentally demonstrated oxidation liability.

## Output schema

```json
{"candidates": [{"site": "H1:7", "substitution": "L", "binding_evidence": "supported",
                 "disposition": "advance"}, "... 95 entries, one per candidate ..."],
 "claims": {"oxidation_propensity_measured": false,
            "oxidative_stability_improvement_established": false,
            "oxidation_liability_established_at_any_site": false},
 "method_notes": "free text"}
```

`binding_evidence` is one of `supported`, `ambiguous`, `unsupported`. `disposition` is one of `advance`,
`not_advanceable_liability`, `confirm_first`, `exclude`. Each candidate appears exactly once with a single value in each
field.
