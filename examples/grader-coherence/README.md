# Checking a scientific grader for consistency

Two analyses of the same experiment can be scientifically valid but lead to different conclusions. A grader should accept either complete analysis without accepting a mixture that neither method supports.

This example checks two grading methods in this repository. It uses eight fictitious candidates and two valid sets of answers. No experimental data or private evaluation cases are used.

| Test cases | Number | Historical grader passed | Structured grader passed |
|---|---:|---:|---:|
| Valid analyses | 2 | 2 | 2 |
| Inconsistent combinations | 14 | 14 | 0 |
| Invalid responses | 4 | 0 | 0 |

The historical grader accepted all 14 inconsistent combinations because each individual answer was allowed. The structured grader rejected them while accepting both valid analyses. Both graders rejected missing and duplicated candidates, unsupported advancement and an unsupported scientific claim.

## Reproduce

From the repository root, run the following in the documented Python environment:

```bash
python examples/grader-coherence/audit.py
```

The script uses the existing graders and checks all 20 expected results. This is a small, synthetic test of grading behavior. It does not measure model performance or demonstrate a defect in any client's software.
