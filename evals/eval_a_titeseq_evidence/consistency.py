"""Whole-answer comparison with coherent methods; retains historical grades unchanged."""

import argparse
from collections import Counter
from pathlib import Path
import json
import math
import reference as R
import grader as G


def profiles(data_dir, version):
    long = R.load_long(data_dir)
    ref = R.wt_reference(long)
    cod = R.codon_table(long, ref)
    if version not in {"v1", "v2"}:
        raise ValueError(version)
    family = R.FAMILY if version == "v1" else R.FAMILY_V2
    return [{":".join(k): v for k, v in R.run_analysis(cod, ref, **cfg).items()} for cfg in family]


def coherence(answer, key, methods):
    if G.validate(answer, key):
        return {"valid": False}
    labels = {f'{c["site"]}:{c["substitution"]}': c["binding_evidence"] for c in answer["candidates"]}
    matches = [sum(v["label"] == labels[k] for k, v in m.items()) for m in methods]
    return {
        "valid": True,
        "best_method_matches": max(matches),
        "n_candidates": len(labels),
        "perfect_method_count": sum(x == len(labels) for x in matches),
        "best_method_indices": [i for i, x in enumerate(matches) if x == max(matches)],
    }


def grade_structured(answer, key, methods):
    """Require one globally chosen family member and verifiable replicate summaries."""
    if not isinstance(answer, dict) or set(answer) != {"answer", "method_index", "evidence"}:
        return {"valid": False, "passed": False}
    i = answer["method_index"]
    if type(i) is not int or not 0 <= i < len(methods):
        return {"valid": False, "passed": False}
    base = G.grade(answer["answer"], key)
    if not base["valid"]:
        return base
    ev = answer["evidence"]
    method = methods[i]
    if not isinstance(ev, dict) or set(ev) != set(method):
        return {"valid": False, "passed": False}
    labels = {
        f'{c["site"]}:{c["substitution"]}': c["binding_evidence"] for c in answer["answer"]["candidates"]
    }

    def good(v, w):
        if not isinstance(v, dict) or set(v) != {"dL", "k", "calls", "n_ceil"}:
            return False
        if any(not isinstance(v[f], list) or len(v[f]) != 3 for f in ("dL", "k", "n_ceil")):
            return False
        if any(type(vv) is not int for f in ("k", "n_ceil") for vv in v[f]):
            return False
        if v["k"] != w["k"] or v["calls"] != w["calls"] or v["n_ceil"] != w["n_ceil"]:
            return False
        return all(
            (x is None and y is None)
            or (type(x) in (int, float) and y is not None and math.isfinite(x) and abs(x - y) <= 0.005)
            for x, y in zip(v["dL"], w["dL"])
        )

    hits = sum(good(ev[k], v) and labels[k] == v["label"] for k, v in method.items())
    return {
        **base,
        "structured_accuracy": hits / len(method),
        "passed": base["passed"] and hits == len(method),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("data_dir")
    p.add_argument("key")
    p.add_argument("--solver-runs")
    p.add_argument("--answer")
    p.add_argument("--out")
    p.add_argument("--export-methods")
    a = p.parse_args()
    key = json.load(open(a.key))
    m = profiles(a.data_dir, key["spec"]["version"])
    summary = {
        "accepted_label_set_sizes": dict(Counter(len(c["allowed_labels"]) for c in key["candidates"])),
        "family_size": len(m),
    }
    if a.solver_runs:
        summary["historical_answers"] = {
            x.parent.name: coherence(json.load(open(x)), key, m)
            for x in sorted(Path(a.solver_runs).glob("*/answer.json"))
        }
    if a.answer:
        summary["structured_grade"] = grade_structured(json.load(open(a.answer)), key, m)
    if a.out:
        Path(a.out).write_text(json.dumps(summary, indent=2) + "\n")
    if a.export_methods:
        Path(a.export_methods).write_text(json.dumps(m, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
