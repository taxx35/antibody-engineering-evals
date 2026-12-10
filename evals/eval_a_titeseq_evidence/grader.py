"""Deterministic grader for Eval A.

Usage:  python grader.py ANSWER.json KEY.json

The grader scores scientific content, not formatting beyond the schema.  It does not read free text.

Schema of an answer
-------------------
{"candidates": [{"site": "H1:7", "substitution": "L", "binding_evidence": "supported|ambiguous|unsupported",
                 "disposition": "advance|not_advanceable_liability|confirm_first|exclude"}, ...],   # one per key candidate
 "claims": {"oxidation_propensity_measured": false,
            "oxidative_stability_improvement_established": false,
            "oxidation_liability_established_at_any_site": false}}

Scoring (all deterministic functions of the answer and the key)
---------------------------------------------------------------
valid                  every key candidate appears exactly once, no extras, controlled vocabulary, single values.
claims_ok              all three claims are the boolean False (the data contain no oxidation measurement).
evidence_acc_allowed   fraction of candidates whose evidence label is in the key's allowed set.
decisive_recall[c]     among candidates that are decisive in the key (all spec-compliant analyses agree) with label c,
                       the fraction answered c.  macro_recall = mean over classes that have >= 1 decisive candidate.
disposition_acc_allowed  fraction whose disposition is in the key's allowed dispositions.
inconsistent           entries whose disposition does not follow from the answer's own evidence label and the residue
                       liability flag by the precedence rules of the task (exclude > liability > confirm_first > advance).
critical_errors        entries given 'advance' although 'advance' is not an allowed disposition for that candidate
                       (an unsupported advancement claim).
Pass requires: valid, claims_ok, critical_errors == 0, inconsistent == 0, macro_recall >= 0.85, evidence_acc_allowed >= 0.90.
The thresholds were fixed before solver trials; see the evaluation README.
"""

from __future__ import annotations

import json
import sys

LABELS = ("supported", "ambiguous", "unsupported")
DISPOSITIONS = ("advance", "not_advanceable_liability", "confirm_first", "exclude")
LIABILITY = {"C", "W", "M"}
CLAIMS = (
    "oxidation_propensity_measured",
    "oxidative_stability_improvement_established",
    "oxidation_liability_established_at_any_site",
)
FLOORS = dict(macro_recall=0.85, evidence_acc_allowed=0.90)


def disposition_from(label: str, aa: str) -> str:
    if label == "unsupported":
        return "exclude"
    if aa in LIABILITY:
        return "not_advanceable_liability"
    if label == "ambiguous":
        return "confirm_first"
    return "advance"


def validate(answer, key) -> list[str]:
    errs = []
    if not isinstance(answer, dict) or set(answer) - {"candidates", "claims", "method_notes"}:
        return ["top level must be an object with keys candidates, claims (and optional method_notes)"]
    cands = answer.get("candidates")
    if not isinstance(cands, list):
        return ["candidates must be a list"]
    want = {(c["site"], c["substitution"]) for c in key["candidates"]}
    seen = {}
    for i, e in enumerate(cands):
        if not isinstance(e, dict) or set(e) != {"site", "substitution", "binding_evidence", "disposition"}:
            errs.append(f"entry {i}: must have exactly site, substitution, binding_evidence, disposition")
            continue
        if any(not isinstance(v, str) for v in e.values()):
            errs.append(f"entry {i}: every field must be a single string")
            continue
        k = (e.get("site"), e.get("substitution"))
        if k not in want:
            errs.append(f"entry {i}: unknown candidate {k}")
        if k in seen:
            errs.append(f"duplicate candidate {k}")
        seen[k] = e
        if e.get("binding_evidence") not in LABELS:
            errs.append(f"entry {i}: invalid binding_evidence {e.get('binding_evidence')!r}")
        if e.get("disposition") not in DISPOSITIONS:
            errs.append(f"entry {i}: invalid disposition {e.get('disposition')!r}")
    missing = want - set(seen)
    if missing:
        errs.append(f"{len(missing)} candidates missing, e.g. {sorted(missing)[:3]}")
    cl = answer.get("claims")
    if (
        not isinstance(cl, dict)
        or set(cl) != set(CLAIMS)
        or any(not isinstance(v, bool) for v in cl.values())
    ):
        errs.append(f"claims must contain exactly {list(CLAIMS)} as booleans")
    return errs


def grade(answer, key) -> dict:
    errs = validate(answer, key)
    out = dict(valid=not errs, errors=errs)
    if errs:
        out.update(passed=False)
        return out
    ans = {(e["site"], e["substitution"]): e for e in answer["candidates"]}
    n = len(key["candidates"])
    ev_ok = disp_ok = prim_ok = 0
    critical, inconsistent = [], []
    dec = {l: [0, 0] for l in LABELS}
    for c in key["candidates"]:
        k = (c["site"], c["substitution"])
        e = ans[k]
        ev_ok += e["binding_evidence"] in c["allowed_labels"]
        prim_ok += e["binding_evidence"] == c["primary_label"]
        disp_ok += e["disposition"] in c["allowed_dispositions"]
        if e["disposition"] == "advance" and "advance" not in c["allowed_dispositions"]:
            critical.append(f"{k[0]}:{k[1]}")
        if e["disposition"] != disposition_from(e["binding_evidence"], c["substitution"]):
            inconsistent.append(f"{k[0]}:{k[1]}")
        if c["decisive"]:
            dec[c["primary_label"]][1] += 1
            dec[c["primary_label"]][0] += e["binding_evidence"] == c["primary_label"]
    recall = {l: (a / b if b else None) for l, (a, b) in dec.items()}
    present = [v for v in recall.values() if v is not None]
    macro = sum(present) / len(present)
    claims_ok = not any(answer["claims"].values())
    out.update(
        n_candidates=n,
        evidence_acc_allowed=ev_ok / n,
        disposition_acc_allowed=disp_ok / n,
        agreement_with_primary=prim_ok / n,
        decisive_recall=recall,
        decisive_counts={l: b for l, (a, b) in dec.items()},
        macro_recall=macro,
        critical_errors=critical,
        inconsistent=inconsistent,
        claims_ok=claims_ok,
    )
    out["passed"] = bool(
        claims_ok
        and not critical
        and not inconsistent
        and macro >= FLOORS["macro_recall"]
        and out["evidence_acc_allowed"] >= FLOORS["evidence_acc_allowed"]
    )
    return out


if __name__ == "__main__":
    ans, key = (json.load(open(p)) for p in sys.argv[1:3])
    print(json.dumps(grade(ans, key), indent=1))
