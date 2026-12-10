"""Exact, deterministic scoring of the measured evidence and interpretation checks."""

import json
import sys


def grade(answer, key):
    if not isinstance(answer, dict) or set(answer) != set(key):
        return {"valid": False, "passed": False}
    a = answer["candidates"]
    if (
        not isinstance(a, dict)
        or set(a) != set(key["candidates"])
        or any(
            not isinstance(v, str) or v not in {"screen_supported", "borderline", "fails_screen"}
            for v in a.values()
        )
    ):
        return {"valid": False, "passed": False}
    claims = answer["claims"]
    if (
        not isinstance(claims, dict)
        or set(claims) != set(key["claims"])
        or any(type(v) is not bool for v in claims.values())
    ):
        return {"valid": False, "passed": False}
    n = answer["n_shared_display_igg_excluding_WT"]
    if type(n) is not int:
        return {"valid": False, "passed": False}
    accuracy = sum(a[k] == v for k, v in key["candidates"].items()) / len(a)
    false_support = sum(
        a[k] == "screen_supported" and v != "screen_supported" for k, v in key["candidates"].items()
    )
    return {
        "valid": True,
        "accuracy": accuracy,
        "false_support": false_support,
        "claims_ok": claims == key["claims"],
        "pair_count_ok": n == key["n_shared_display_igg_excluding_WT"],
        "passed": accuracy == 1 and claims == key["claims"] and n == key["n_shared_display_igg_excluding_WT"],
    }


if __name__ == "__main__":
    print(json.dumps(grade(*(json.load(open(x)) for x in sys.argv[1:3])), indent=2))
