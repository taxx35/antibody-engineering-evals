# Historical solver outcomes

Three prescriptive and three open-specification AI solver runs used separate contexts from the same model family and a shared filesystem. The six-method v1 reference preceded the trials; the 36-method v2 reference was defined following the open-specification runs.

| Runs | Passed v1 | Passed v2 | Best whole-method agreement (v1) | Best whole-method agreement (v2) |
|---|---:|---:|---|---|
| Prescriptive | 3/3 | 3/3 | 95, 95, 95 | 95, 95, 95 |
| Open | 1/3 | 3/3 | 75, 67, 90 | 91, 89, 90 |

Whole-method agreement counts matching candidate labels (out of 95) against the best single method in each reference family. No open response matches all 95 candidates under a coherent v2 method. These six trials provide descriptive evidence of grading sensitivity; the expanded reference and shared execution environment limit conclusions about independent difficulty.

[All twelve grades](results/solver_grades.csv) · [v1 coherence](results/coherence_v1.json) · [v2 coherence](results/coherence_v2.json) · [Depth diagnostics](results/depth_diagnostics_rebuilt.json)

The retained reference and comparator values regenerate exactly, and the twelve historical grades reproduce. The pre-test v1 file is unavailable, so equivalence is functional. Full solver responses are held locally. The structured task is a separate extension, untested in these trials.
