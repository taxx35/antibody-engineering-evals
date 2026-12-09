"""Build the key, score every comparator and every member of the spec-compliant family, write results/comparators.json."""
import json
import os
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import reference as R  # noqa: E402
from baselines import comparators as C  # noqa: E402
from grader import grade  # noqa: E402


def main(data_dir, out_dir, version="v1"):
    key = R.build_key(data_dir, version)
    D = C.Data(data_dir)
    sfx = "" if version == "v1" else f"_{version}"        # v1 outputs keep their original file names
    json.dump(key, open(os.path.join(out_dir, f"key{sfx}.json"), "w"), indent=1)
    rows = {}
    # members of the spec-compliant family and the primary analysis (must all pass: consistency check of the key)
    primary, family = (R.PRIMARY, R.FAMILY) if version == "v1" else (R.PRIMARY_V2, R.FAMILY_V2)
    for cfg in [primary] + family:
        res = R.run_analysis(D.cod, D.ref, **cfg)
        ans = C._answer({k: res[k]["label"] for k in D.keys})
        tag = f"family z={cfg['z']} {cfg['scale']}" + (f" depth>={cfg['min_depth']} near={int(cfg['handle_near'])}" if version != "v1" else "")
        rows[tag] = grade(ans, key)
    for name, ans in C.all_methods(D, key).items():
        rows[name] = grade(ans, key)
    tab = pd.DataFrame({k: dict(passed=v["passed"], evidence_acc_allowed=round(v["evidence_acc_allowed"], 3),
                                macro_recall=round(v["macro_recall"], 3),
                                recall_supported=v["decisive_recall"]["supported"],
                                recall_ambiguous=v["decisive_recall"]["ambiguous"],
                                recall_unsupported=v["decisive_recall"]["unsupported"],
                                disposition_acc_allowed=round(v["disposition_acc_allowed"], 3),
                                n_critical=len(v["critical_errors"]), n_inconsistent=len(v["inconsistent"]),
                                claims_ok=v["claims_ok"]) for k, v in rows.items()}).T
    tab.to_csv(os.path.join(out_dir, f"comparators{sfx}.csv"))
    json.dump(rows, open(os.path.join(out_dir, f"comparators{sfx}.json"), "w"), indent=1, default=str)
    return key, tab, rows


if __name__ == "__main__":
    k, tab, _ = main(sys.argv[1], sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else "v1")
    pd.set_option("display.width", 250)
    print(tab.to_string())
    c = pd.DataFrame(k["candidates"])
    print("\nlabels (primary):", c.primary_label.value_counts().to_dict(), "| decisive:", int(c.decisive.sum()), "of", len(c))
    print("decisive by class:", c[c.decisive].primary_label.value_counts().to_dict())
