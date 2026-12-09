"""Assemble the solver-visible folder for Eval A: task text, candidate list and the raw public input files only.

The bundle contains no reference code, key, grader, comparator results or earlier analysis.
Usage: python build_solver_bundle.py DATA_DIR OUT_DIR [TASK_FILE]
"""
import csv
import hashlib
import json
import os
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import reference as R  # noqa: E402

DATA_FILES = ["replicate_1.csv", "replicate_2.csv", "replicate_3.csv"]


def main(data_dir, out, task="TASK.md"):
    os.makedirs(os.path.join(out, "data"), exist_ok=True)
    shutil.copy(os.path.join(HERE, "task", task), os.path.join(out, "TASK.md"))
    for f in DATA_FILES:
        shutil.copy(os.path.join(data_dir, f), os.path.join(out, "data", f))
    with open(os.path.join(out, "candidates.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["site", "substitution"])
        for site, (_, _, wt) in R.SITES.items():
            for a in R.AAS:
                if a != wt:
                    w.writerow([site, a])
    manifest = {}
    for root, _, files in os.walk(out):
        for f in files:
            p = os.path.join(root, f)
            manifest[os.path.relpath(p, out)] = hashlib.sha256(open(p, "rb").read()).hexdigest()
    return manifest


if __name__ == "__main__":
    print(json.dumps(main(sys.argv[1], sys.argv[2], *(sys.argv[3:4])), indent=1))
