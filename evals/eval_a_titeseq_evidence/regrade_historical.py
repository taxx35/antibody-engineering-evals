"""Regrade six saved responses with both regenerated keys; verify historical summary."""

import json
from pathlib import Path
import pandas as pd
from grader import grade


def main():
    root = Path(__file__).resolve().parents[2]
    r = Path(__file__).resolve().parent / "results"
    rows = []
    for kind, dirname in [("prescriptive", "eval_a_run"), ("open", "eval_a_open_run")]:
        for i in (1, 2, 3):
            a = json.load(open(root / "solver_runs" / (dirname + str(i)) / "answer.json"))
            for v, n in [("v1", "key.json"), ("v2", "key_v2.json")]:
                k = json.load(open(r / n))
                g = grade(a, k)
                rec = g["decisive_recall"]
                rows.append(
                    dict(
                        run=f"{kind} {i}",
                        key=v,
                        passed=g["passed"],
                        ev_acc=round(g["evidence_acc_allowed"], 3),
                        macro_recall=round(g["macro_recall"], 3),
                        rec_supp=round(rec["supported"], 3),
                        rec_amb=round(rec["ambiguous"], 3),
                        rec_uns=round(rec["unsupported"], 3),
                        disp_acc=round(g["disposition_acc_allowed"], 3),
                        critical=len(g["critical_errors"]),
                        inconsistent=len(g["inconsistent"]),
                        claims_ok=g["claims_ok"],
                        outside_allowed=round((1 - g["evidence_acc_allowed"]) * g["n_candidates"]),
                    )
                )
    d = pd.DataFrame(rows)
    pd.testing.assert_frame_equal(d, pd.read_csv(r / "solver_grades.csv"), check_dtype=False)
    d.to_csv(r / "solver_grades_reproduced.csv", index=False)
    print("All 12 historical solver grades reproduced")


if __name__ == "__main__":
    main()
