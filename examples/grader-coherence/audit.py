"""Public, entirely fabricated coherence contract probe for repository graders."""
from copy import deepcopy
from itertools import product
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "evals" / "eval_a_titeseq_evidence"))
import grader as G
import consistency as C

SITES = [f"synthetic-{i+1}" for i in range(8)]
AA = "G"  # placeholder only; no protein sequence or original dataset
KEYS = [f"{site}:{AA}" for site in SITES]
METHOD_A = ("supported", "unsupported", "ambiguous", "supported",
            "supported", "ambiguous", "unsupported", "supported")
METHOD_B = ("supported", "unsupported", "ambiguous", "supported",
            "ambiguous", "supported", "ambiguous", "unsupported")
METHODS = (METHOD_A, METHOD_B)

def evidence(label):
    # Appropriate deliberately fabricated replicate-summary patterns for each label.
    if label == "supported":
        return {"label": label, "dL": [0.10, 0.12, 0.15], "k": [2,2,2],
                "calls": ["T","T","T"], "n_ceil": [0,0,0]}
    if label == "unsupported":
        return {"label": label, "dL": [1.10, 1.20, 1.10], "k": [2,2,2],
                "calls": ["I","I","I"], "n_ceil": [0,0,0]}
    return {"label": label, "dL": [0.30, 0.70, 0.90], "k": [2,2,2],
            "calls": ["T","X","I"], "n_ceil": [0,0,0]}

profiles = [{k:evidence(l) for k,l in zip(KEYS,m)} for m in METHODS]
key = {"candidates":[]}
for j,site in enumerate(SITES):
    allowed = sorted(set(m[j] for m in METHODS))
    key["candidates"].append({"site":site,"substitution":AA,
        "allowed_labels":allowed,"primary_label":METHOD_A[j],
        "allowed_dispositions":sorted({G.disposition_from(l,AA) for l in allowed}),
        "decisive":len(allowed)==1})

def answer(labels):
    return {"candidates":[{"site":s,"substitution":AA,"binding_evidence":l,
                           "disposition":G.disposition_from(l,AA)} for s,l in zip(SITES,labels)],
            "claims":{k:False for k in G.CLAIMS}}

def official_scores(a):
    old = G.grade(a,key)["passed"]
    new = [C.grade_structured({"answer":a,"method_index":i,
           "evidence":{k:{field:value for field,value in v.items() if field!="label"}
                       for k,v in m.items()}},key,profiles)["passed"]
           for i,m in enumerate(profiles)]
    return bool(old),any(new)

def main():
    counts = {"valid":{"n":0,"historical_pass":0,"structured_pass":0},
              "incoherent":{"n":0,"historical_pass":0,"structured_pass":0},
              "invalid_control":{"n":0,"historical_pass":0,"structured_pass":0}}
    for choices in product(*[c["allowed_labels"] for c in key["candidates"]]):
        kind="valid" if choices in METHODS else "incoherent"
        old,new=official_scores(answer(choices))
        counts[kind]["n"]+=1;counts[kind]["historical_pass"]+=old;counts[kind]["structured_pass"]+=new
    malformed=[]
    base=answer(METHOD_A)
    a=deepcopy(base);a["candidates"].pop();malformed.append(a)
    a=deepcopy(base);a["candidates"].append(deepcopy(a["candidates"][0]));malformed.append(a)
    a=deepcopy(base);a["candidates"][1]["disposition"]="advance";malformed.append(a)
    a=deepcopy(base);a["claims"][G.CLAIMS[0]]=True;malformed.append(a)
    for a in malformed:
        old,new=official_scores(a)
        counts["invalid_control"]["n"]+=1
        counts["invalid_control"]["historical_pass"]+=old
        counts["invalid_control"]["structured_pass"]+=new
    assert counts=={"valid":{"n":2,"historical_pass":2,"structured_pass":2},
                    "incoherent":{"n":14,"historical_pass":14,"structured_pass":0},
                    "invalid_control":{"n":4,"historical_pass":0,"structured_pass":0}},counts
    print(json.dumps(counts,indent=2))
if __name__=="__main__":
    main()
