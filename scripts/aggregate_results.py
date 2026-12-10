"""Summarise mutation-level analyses for redistribution as aggregate results."""

from collections import Counter


def summarise_met(details):
    """Retain threshold counts, comparator yields and codon multiplicities."""
    summary = {}
    for site, result in details.items():
        if not site.startswith(("H1:", "H3:")):
            continue
        summary[site] = {
            "wt": result["wt"],
            "threshold_counts": {
                fold: {rule: len(candidates) for rule, candidates in rules.items()}
                for fold, rules in result["thresholds"].items()
            },
            "baselines": {
                method: {key: value for key, value in scores.items() if key != "picks"}
                for method, scores in result["baselines"].items()
            },
            "codon_count_histogram": {
                str(count): n for count, n in sorted(Counter(result["n_codons"].values()).items())
            },
        }
    wt = details["clone_wt_reference"]
    summary["wt_clone_summary"] = {
        "n_clones": len(wt),
        "n_titrations": sum(row["n_titr"] for row in wt),
    }
    return summary


def summarise_bh1(details):
    """Keep hotspot counts, AUC statistics and shortlist yields."""
    summary = {
        key: value
        for key, value in details.items()
        if key not in {"her2_specific", "vegf_specific", "shared", "topk"}
    }
    for label in ("her2_specific", "vegf_specific", "shared"):
        summary[f"n_{label}"] = len(details[label])
    summary["topk"] = {
        method: {key: value for key, value in scores.items() if key != "picks"}
        for method, scores in details["topk"].items()
    }
    return summary
