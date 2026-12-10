"""Adjudicate already-characterized emibetuzumab IgGs from the publisher source data."""

from pathlib import Path
import hashlib
import json
import urllib.request
import sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from Bio.SeqUtils.ProtParam import ProteinAnalysis

URL = "https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-022-31457-3/MediaObjects/41467_2022_31457_MOESM3_ESM.xlsx"
SHA = "f82c52fcf7a24b2a620018a78f15806b3be487486654be9b12346164aa9f4b05"
ROOT = Path(__file__).resolve().parents[2]
COLS = ["ANT Binding", "OVA Binding", "ANT STDEV", "OVA STDEV", "SMP Binding"]


def load(path):
    if hashlib.sha256(Path(path).read_bytes()).hexdigest() != SHA:
        raise ValueError("Publisher workbook checksum mismatch")
    a, b, c = pd.read_excel(path, sheet_name=None).values()
    if tuple(map(len, (a, b, c))) != (4000, 126, 96) or c["VH Sequence"].duplicated().any():
        raise ValueError("Unexpected source table")
    c["Sample"] = c["Sample"].astype(str)
    if c.Sample.duplicated().any() or (c.Sample == "WT").sum() != 1 or not np.isfinite(c[COLS]).all().all():
        raise ValueError("Invalid IgG data")
    return a, b, c


def acquire(path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if not path.exists():
        with urllib.request.urlopen(URL, timeout=120) as r:
            data = r.read()
        if hashlib.sha256(data).hexdigest() != SHA:
            raise ValueError("Publisher workbook checksum mismatch")
        path.write_bytes(data)
    return load(path)


def call(row, margin=1):
    # SD is a descriptive repeat-spread margin, not a confidence interval.
    a, o, sa, so, smp = (float(row[k]) for k in COLS)
    if a - margin * sa >= 1 and o + margin * so <= 0.5 and smp <= 0.5:
        return "screen_supported"
    if a + margin * sa < 1 or o - margin * so > 0.5 or smp > 0.5:
        return "fails_screen"
    return "borderline"


def analyze(a, b, c):
    d = c[c.Sample != "WT"].copy()
    d["class"] = d.apply(call, axis=1)
    supported = set(d.loc[d["class"] == "screen_supported", "Sample"])
    k = len(supported)
    # Use deterministic sample-ID tie breaking, and show the ambiguity at the rank boundary.
    d["VH_pI"] = d["VH Sequence"].map(lambda x: ProteinAnalysis(x).isoelectric_point())
    d["two_endpoint"] = (d["ANT Binding"] >= 1) & (d["OVA Binding"] <= 0.5)
    d["three_point"] = d.two_endpoint & (d["SMP Binding"] <= 0.5)

    def shortlist(col, asc):
        ranked = d.sort_values([col, "Sample"], ascending=[asc, True])
        front = ranked.head(k)
        cut = front[col].iloc[-1]
        return dict(
            hits=int(front.Sample.isin(supported).sum()), size=k, tied_at_cut=int((ranked[col] == cut).sum())
        )

    o = b.merge(c, on="VH Sequence", suffixes=("_scFab", "_IgG"))
    o = o[o.Sample_IgG != "WT"]
    overlap = {}
    for endpoint in ("ANT Binding", "OVA Binding"):
        x, y = o[endpoint + "_scFab"], o[endpoint + "_IgG"]
        overlap[endpoint] = dict(
            rho=float(spearmanr(x, y).statistic),
            n=len(o),
            opposite_sides_WT=int(((x - 1) * (y - 1) < 0).sum()),
        )
    out = dict(
        workbook_sha256=SHA,
        source_rows=[len(a), len(b), len(c)],
        n_non_WT=len(d),
        n_shared_display_igg_excluding_WT=len(o),
        paired_display_igg=overlap,
        class_counts=d["class"].value_counts().to_dict(),
        margin_sensitivity={
            str(m): int((d.apply(lambda r: call(r, m), axis=1) == "screen_supported").sum())
            for m in (0, 1, 2)
        },
        two_endpoint_point_n=int(d.two_endpoint.sum()),
        three_endpoint_point_n=int(d.three_point.sum()),
        base_rate=k / len(d),
        comparator_top_k={
            col: shortlist(col, asc)
            for col, asc in (
                ("VH_pI", True),
                ("ANT Binding", False),
                ("OVA Binding", True),
                ("SMP Binding", True),
            )
        },
        two_endpoint_point_supported=int(d.loc[d.two_endpoint, "Sample"].isin(supported).sum()),
        three_endpoint_point_supported=int(d.loc[d.three_point, "Sample"].isin(supported).sum()),
    )
    key = {
        "candidates": {str(r.Sample): r["class"] for _, r in d.iterrows()},
        "claims": {
            "smp_repeat_uncertainty_available": False,
            "single_point_ant_is_kd": False,
            "display_and_igg_interchangeable": False,
            "all_screen_supported_followup_validated": False,
        },
        "n_shared_display_igg_excluding_WT": len(o),
    }
    return out, key


if __name__ == "__main__":
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "data/makowski/source.xlsx"
    summary, key = analyze(*acquire(path))
    result = ROOT / "results"
    result.mkdir(exist_ok=True)
    (result / "makowski_evidence.json").write_text(json.dumps(summary, indent=2) + "\n")
    # Candidate-level key is generated locally from the source workbook.
    (result / "makowski_key.local.json").write_text(json.dumps(key, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
