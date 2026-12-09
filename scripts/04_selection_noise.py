"""Does the choice of selection rule matter under replicate noise?  Leave-one-replicate-out test.

Select the K tightest binders from two replicates, then ask whether the held-out third replicate confirms them
(<= 2x WT loss).  Rules compared: single replicate, two-replicate mean, 'trust the reported sigma', and a
consensus rule with interior/display filters.  Result in this data set: all rules confirm >= 80%, so the
top-K selection decision is NOT discriminating (reported as a negative result)."""
import json
import os

import numpy as np
import pandas as pd

from common import RES, load_titeseq_merged, wt_logK

m = load_titeseq_merged()
aa = (m[m.dtot > 0].groupby(["CDR1H_AA", "CDR3H_AA"])
      .agg(n_codon=("D1", "size"), **{f"D{i}": (f"D{i}", "median") for i in (1, 2, 3)},
           **{f"sl{i}": (f"sl{i}", "median") for i in (1, 2, 3)}, **{f"En{i}": (f"En{i}", "median") for i in (1, 2, 3)})
      .reset_index())
aa = aa[aa.D1.notna() & aa.D2.notna() & aa.D3.notna()]
K, THR = 20, 0.3
rows = []
for h in (1, 2, 3):
    a, b = [i for i in (1, 2, 3) if i != h]
    t = aa.copy()
    t["truth"] = t[f"D{h}"]
    rules = {"R1 single replicate, tightest fit_KD": t[f"D{a}"],
             "R2 2-replicate mean, tightest": (t[f"D{a}"] + t[f"D{b}"]) / 2,
             "R3 trust reported sigma (z = dL / sigma)": ((t[f"D{a}"] + t[f"D{b}"]) / 2) / ((t[f"sl{a}"] + t[f"sl{b}"]) / 2).clip(lower=1e-3),
             "R4 consensus + both reps interior + display>=0.8": None}
    for name, sc in rules.items():
        if name.startswith("R4"):
            ok = ((t[[f"D{a}", f"D{b}"]].lt(3.8).all(axis=1)) & (t[[f"D{a}", f"D{b}"]].gt(-0.55).all(axis=1))
                  & ((t[f"En{a}"] + t[f"En{b}"]) / 2 >= 0.8))
            sel = t[ok].assign(sc=(t[f"D{a}"] + t[f"D{b}"]) / 2).nsmallest(K, "sc")
        else:
            sel = t.assign(sc=sc).nsmallest(K, "sc")
        rows.append(dict(heldout=h, rule=name, confirmed=(sel.truth <= THR).mean(), median_truth=sel.truth.median(),
                         frac_at_ceiling_heldout=(sel.truth >= 3.8).mean(), n=len(sel)))
r = pd.DataFrame(rows)
base = float(np.mean([(aa[f"D{h}"] <= THR).mean() for h in (1, 2, 3)]))
summary = r.groupby("rule").agg(confirmed=("confirmed", "mean"), median_heldout_dlog10Kd=("median_truth", "mean"),
                                frac_at_ceiling_heldout=("frac_at_ceiling_heldout", "mean")).round(3)
per = r.pivot(index="rule", columns="heldout", values="confirmed").round(2)
r.round(4).to_csv(os.path.join(RES, "selection_noise.csv"), index=False)
json.dump(dict(pool_size=int(len(aa)), base_rate=base, K=K, threshold_dlog10=THR, summary=summary.to_dict("index"),
               per_heldout=per.to_dict("index")), open(os.path.join(RES, "selection_noise.json"), "w"), indent=2)
print("pool", len(aa), "base rate %.3f" % base)
print(summary)
print(per)
