"""Recreate the post-hoc synonymous-member depth and WT-neighbour diagnostics."""

import json
import sys
import pandas as pd
from scipy.stats import fisher_exact
import reference as R


def run(data):
    l = R.load_long(data)
    c = R.codon_table(l, R.wt_reference(l))
    drop, leak = [], []
    for _, g in c.groupby(["site", "aa", "rep"]):
        for i, r in g.iterrows():
            sib = g.drop(i)
            deep = sib[sib.depth >= 20000]
            if not r.near and len(deep) and (deep.dL <= R.T).all():
                drop.append(r)
            deep = sib[sib.depth >= 5000]
            if len(deep) and deep.ceil.all() and r.depth >= 10000:
                leak.append(r)
    d = pd.DataFrame(drop)
    e = pd.DataFrame(leak)

    def event(col, mask):
        return {"events": int(col[mask].sum()), "n": int(mask.sum())}

    low = event(d.ceil, d.depth < 10000)
    high = event(d.ceil, d.depth >= 10000)
    near = event(e.dL <= R.T, e.near)
    other = event(e.dL <= R.T, ~e.near)
    ctrl = c[(c.site == "H1:6") & (c.aa != "F")]
    nctrl = event(~ctrl.ceil, ctrl.near)
    octrl = event(~ctrl.ceil, ~ctrl.near)

    def p(a, b):
        return float(
            fisher_exact([[a["events"], a["n"] - a["events"]], [b["events"], b["n"] - b["events"]]]).pvalue
        )

    ratios = {}
    for rep, g in l.groupby("rep"):
        w = g[(g.aa1 == R.WT1) & (g.aa3 == R.WT3)].sort_values("depth").iloc[-1]
        h = g.apply(
            lambda x: sum(a != b for a, b in zip(x.CDR1H, w.CDR1H))
            + sum(a != b for a, b in zip(x.CDR3H, w.CDR3H)),
            axis=1,
        )
        ratios[str(rep)] = round(float(g[h == 1].depth.median() / g[h == 2].depth.median()), 2)
    return {
        "dropout_lt10000": low,
        "dropout_ge10000": high,
        "dropout_fisher_p_descriptive": p(low, high),
        "leak_near_ge10000": near,
        "leak_other_ge10000": other,
        "leak_fisher_p_descriptive": p(near, other),
        "h1_6_control": {
            "near": nctrl,
            "other": octrl,
            "p_descriptive": p(nctrl, octrl),
            "near_retention": int((ctrl.near & (ctrl.dL <= R.T)).sum()),
        },
        "near_wt_depth_ratio": ratios,
        "caution": "Dependence by protein, library member and replicate makes Fisher's exact p-values descriptive.",
    }


if __name__ == "__main__":
    res = run(sys.argv[1])
    if len(sys.argv) > 2:
        open(sys.argv[2], "w").write(json.dumps(res, indent=2) + "\n")
    print(json.dumps(res, indent=2))
