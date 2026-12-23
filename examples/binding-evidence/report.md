# Example report — binding-evidence adjudication

**Scope:** one synthetic scFv binding-assay exercise, eight substitutions and three replicate titrations. It is a demonstration of a deterministic assessment deliverable, not a held-out model evaluation or a therapeutic recommendation.

## Decision summary

- **3** substitutions support retained binding under the fixed specification and advance to further confirmation.
- **1** is unresolved and needs confirmation.
- **4** do not support retained binding and are excluded under the specified decision rule.
- No oxidation propensity or stability measurements were available; no oxidation claim is established.

The reference response passes the structured grader (8/8 evidence labels, 8/8 consistent dispositions; zero unsupported advancements).

## Candidate review

| Site | Substitution | Replicate calls | Original members | Evidence | Disposition |
|---|---|---|---:|---|---|
| H1:6 | G | TTT | 2 | supported | advance |
| H1:7 | G | III | 2 | unsupported | exclude |
| H1:7 | T | III | 2 | unsupported | exclude |
| H1:9 | C | III | 6 | unsupported | exclude |
| H1:9 | P | TTT | 4 | supported | advance |
| H3:6 | I | III | 2 | ambiguous | confirm_first |
| H3:6 | Y | TTT | 2 | supported | advance |
| H3:9 | C | III | 2 | unsupported | exclude |

T = retention supported within the replicate margin; I = loss supported; X = unresolved. Original member count precedes depth and neighbour filtering. A candidate can remain ambiguous even when all calls are I or T if fewer than two distinct usable members remain.

## Method and limitations

The public [example input](prompt.md) specifies all decision rules. Measurements are simulated; outcomes are properties of the exercise, not biological validation of these substitutions. Only this illustrative case is shared; independent evaluation results require blinded held-out cases and separately recorded model replies.
