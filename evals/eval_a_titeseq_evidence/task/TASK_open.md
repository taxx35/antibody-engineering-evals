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

1. **Loss.** Loss is the weakening of binding relative to wild type, expressed in fold change of the dissociation constant.
2. **Criterion.** Binding is retained if loss is at most 5-fold.
3. **Judging evidence.** The three replicates, the wild-type synonymous library members and the library structure are the
   assay's own controls. Do not classify a candidate on differences that the assay cannot resolve, or on evidence that is
   not independent. State in `method_notes` how you handled this.
4. **Evidence class.** `supported`: binding retained in every replicate. `unsupported`: binding lost in every replicate.
   `ambiguous`: anything else, including evidence that is insufficient or unresolved.
5. **Residue-level flags.** Cys (unpaired cysteine), Trp and Met (oxidation-prone side chains) are flagged residues.
6. **Disposition**, applied in this order:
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
