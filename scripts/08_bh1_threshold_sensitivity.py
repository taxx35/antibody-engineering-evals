"""How much do the bH1 class counts and the AUCs depend on the hotspot/neutral thresholds?
AB-Bind gives ddG to 0.1 kcal/mol with no error estimate, so thresholds are a modelling choice, not a measured quantity."""
import json
import os
import itertools

import numpy as np
import pandas as pd

from common import RES, auc

j = pd.read_csv(os.path.join(RES, "bh1_dual.csv"))
rows = []
for hot, neu in itertools.product((0.8, 1.0, 1.2, 1.5), (0.3, 0.5, 0.7)):
    if neu >= hot:
        continue
    her2_sp = (j.dd_H >= hot) & (j.dd_V <= neu)
    vegf_sp = (j.dd_V >= hot) & (j.dd_H <= neu)
    shared = (j.dd_V >= hot) & (j.dd_H >= hot)
    row = dict(hot=hot, neutral=neu, n_her2_specific=int(her2_sp.sum()), n_vegf_specific=int(vegf_sp.sum()), n_shared=int(shared.sum()))
    for nm, sc in (("burial_own_HER2", j.dsa_H), ("burial_HER2_minus_VEGF", j.dsa_H - j.dsa_V), ("residue_prior", j.aromatic_R)):
        row[f"auc_her2_specific_{nm}"] = round(float(auc(sc, her2_sp)), 3) if her2_sp.sum() else np.nan
    for nm, sc in (("burial_own_VEGF", j.dsa_V), ("burial_VEGF_minus_HER2", j.dsa_V - j.dsa_H), ("residue_prior", j.aromatic_R)):
        row[f"auc_vegf_specific_{nm}"] = round(float(auc(sc, vegf_sp)), 3) if vegf_sp.sum() else np.nan
    rows.append(row)
t = pd.DataFrame(rows)
t.to_csv(os.path.join(RES, "bh1_threshold_sensitivity.csv"), index=False)
print(t.to_string(index=False))
