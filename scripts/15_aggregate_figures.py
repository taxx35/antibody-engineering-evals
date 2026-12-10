"""Figures for the aggregate antibody-engineering analyses."""

import json
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "figures/aggregate"
OUT.mkdir(parents=True, exist_ok=True)
plt.rcParams.update(
    {
        "font.size": 11,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.titleweight": "normal",
        "pdf.fonttype": 42,
        "savefig.facecolor": "white",
    }
)
BLUE = "#19536b"
ORANGE = "#bc6b23"
GRAY = "#a8afb2"
DARK = "#303f45"


def load(path):
    return json.loads((ROOT / path).read_text())


def save(fig, name):
    for suffix in ("png", "pdf"):
        fig.savefig(OUT / f"{name}.{suffix}", dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_makowski():
    m = load("results/makowski_evidence.json")
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.1), layout="constrained")
    counts = [
        m["two_endpoint_point_n"],
        m["three_endpoint_point_n"],
        m["class_counts"]["screen_supported"],
    ]
    ax = axes[0]
    bars = ax.barh([2, 1, 0], counts, color=[GRAY, ORANGE, BLUE])
    ax.bar_label(bars, padding=3)
    ax.set_yticks(
        [2, 1, 0], ["ANT + OVA\npoint estimates", "Add SMP\npoint estimate", "Add ANT/OVA\n1-SD margins"]
    )
    ax.set_xlim(0, 31)
    ax.set_xlabel("IgGs satisfying screen (of 95)")
    ax.set_title("a  Measured screen", loc="left")

    ax = axes[1]
    labels = ["Lowest VH pI", "Highest ANT", "Lowest OVA", "Lowest SMP"]
    keys = ["VH_pI", "ANT Binding", "OVA Binding", "SMP Binding"]
    hits = [m["comparator_top_k"][key]["hits"] for key in keys]
    bars = ax.barh([3, 2, 1, 0], hits, color=BLUE)
    ax.bar_label(bars, padding=3)
    ax.set_yticks([3, 2, 1, 0], labels)
    ax.set_xlim(0, 10.7)
    ax.set_xlabel("Screen-supported IgGs among top 10")
    ax.axvline(10, color=GRAY, ls="--", label="Maximum recovery")
    ax.legend(loc="lower right", frameon=False, fontsize=9)
    ax.set_title("b  Single-metric shortlists", loc="left")
    fig.suptitle("Emibetuzumab: multi-assay selection")
    save(fig, "makowski_decision_yield")


def solver_sort_key(identifier):
    """Order historical runs by specification and run number."""
    match = re.fullmatch(r"eval_a_(open_)?run(\d+)", identifier)
    if match is None:
        raise ValueError(f"Unexpected historical solver identifier: {identifier}")
    return (0 if match.group(1) else 1, int(match.group(2)))


def solver_label(identifier):
    group, run = solver_sort_key(identifier)
    return f"{'Open' if group == 0 else 'Prescriptive'} {run}"


def plot_titeseq():
    prefix = "evals/eval_a_titeseq_evidence/results"
    refs = [load(f"{prefix}/coherence_{version}.json") for version in ("v1", "v2")]
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.9), layout="constrained")
    ax = axes[0]
    positions = np.arange(2)
    bottom = np.zeros(2)
    for size, color in [(1, BLUE), (2, GRAY), (3, ORANGE)]:
        counts = [ref["accepted_label_set_sizes"].get(str(size), 0) for ref in refs]
        bars = ax.bar(
            positions,
            counts,
            bottom=bottom,
            color=color,
            width=0.58,
            label=f"{size} label" + ("s" if size > 1 else ""),
        )
        for bar, count, base in zip(bars, counts, bottom):
            if count >= 5:
                ax.text(
                    bar.get_x() + bar.get_width() / 2,
                    base + count / 2,
                    str(count),
                    ha="center",
                    va="center",
                    color="white" if size == 1 else DARK,
                )
            elif count:
                ax.text(
                    bar.get_x() + bar.get_width() / 2,
                    base + count + 1.0,
                    str(count),
                    ha="center",
                    va="bottom",
                    color=ORANGE,
                )
        bottom += counts
    ax.set_xticks(positions, [f"v{i+1} ({ref['family_size']} methods)" for i, ref in enumerate(refs)])
    ax.set_ylim(0, 106)
    ax.set_ylabel("Candidates (of 95)")
    ax.set_title("a  Admissible evidence labels", loc="left")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=3, frameon=False, fontsize=9)

    ax = axes[1]
    names = sorted(refs[0]["historical_answers"], key=solver_sort_key)
    if set(names) != set(refs[1]["historical_answers"]):
        raise ValueError("Historical solver identifiers differ between reference versions")
    y = np.arange(len(names))
    for ref, color, shift, label, marker in [
        (refs[0], GRAY, -0.12, "v1", "o"),
        (refs[1], BLUE, 0.12, "v2", "D"),
    ]:
        matches = [ref["historical_answers"][name]["best_method_matches"] for name in names]
        ax.scatter(matches, y + shift, s=36, color=color, marker=marker, label=label)
    ax.set_yticks(y, [solver_label(name) for name in names])
    ax.invert_yaxis()
    ax.axvline(95, color=GRAY, ls="--")
    ax.set_xlim(62, 98)
    ax.set_xlabel("Best single-method agreement (of 95)")
    ax.set_title("b  Historical solver responses", loc="left")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=2, frameon=False, fontsize=9)
    fig.suptitle("Tite-Seq: reference adjudication")
    save(fig, "titeseq_key_adjudication")


def plot_bh1():
    b = load("results/bh1_specificity.json")
    p = load("results/bh1_paired_auc.json")[
        "HER2 hotspot, ddG >= 1.0: burial on HER2 minus residue prior Y/W/R/F"
    ]
    fig = plt.figure(figsize=(12.6, 6.6), layout="constrained")
    grid = fig.add_gridspec(2, 2, width_ratios=[1, 1.8], height_ratios=[1, 1])
    a = fig.add_subplot(grid[0, 0])
    c = fig.add_subplot(grid[1, 0])
    ax = fig.add_subplot(grid[:, 1])

    counts = [b["n_her2_specific"], b["n_vegf_specific"]]
    bars = a.barh([1, 0], counts, color=[ORANGE, BLUE], height=0.52)
    a.bar_label(bars, labels=[f"{n}/10" for n in counts], padding=4)
    a.set_xlim(0, 11.2)
    a.set_yticks([1, 0], ["HER2", "VEGF"])
    a.set_xlabel("Hotspots neutral for other antigen")
    a.set_title("a  Antigen-specific hotspots", loc="left")

    # AUCs from matched substitutions; the trastuzumab comparator has a smaller cohort.
    series = [
        (
            "HER2",
            ORANGE,
            b["auc_her2_hotspot"],
            [
                ("HER2 burial", "burial on HER2 (3BE1, own antigen)"),
                ("Y/W/R/F prior", "residue prior Y/W/R/F"),
                ("VEGF burial", "burial on VEGF (3BDY, other antigen)"),
                ("VEGF ΔΔG", "VEGF ddG (other-antigen measurement)"),
                ("Trastuzumab ΔΔG", "trastuzumab/HER2 ddG (same antigen, other antibody)"),
            ],
        ),
        (
            "VEGF",
            BLUE,
            b["auc_vegf_hotspot"],
            [
                ("VEGF burial", "burial on VEGF (3BDY, own antigen)"),
                ("Y/W/R/F prior", "residue prior Y/W/R/F"),
                ("HER2 burial", "burial on HER2 (3BE1, other antigen)"),
                ("HER2 ΔΔG", "HER2 ddG (other-antigen measurement)"),
            ],
        ),
    ]
    labels, rows = [], []
    y = 0
    for target, color, values, methods in series:
        for label, key in methods:
            v = values[key]
            n = v["n_pos"] + v["n_neg"]
            rows.append(y)
            labels.append(f"{target}: {label} (n={n})")
            ax.hlines(y, v["lo"], v["hi"], lw=1.7, color=color)
            ax.scatter(v["auc"], y, color=color, s=36, marker="D" if n == 18 else "o", zorder=3)
            y += 1
        y += 0.55
    ax.set_yticks(rows, labels, fontsize=9)
    ax.invert_yaxis()
    ax.axvline(0.5, color=GRAY, ls="--", lw=1)
    ax.set_xlim(0.15, 1.03)
    ax.set_xlabel("Hotspot AUC (95% bootstrap interval)")
    ax.set_title("b  Structural and energetic comparisons", loc="left")

    c.axvline(0, color=GRAY, ls="--", lw=1)
    c.hlines(0, p["lo"], p["hi"], color=ORANGE, lw=2)
    c.scatter(p["diff"], 0, color=ORANGE, s=46, zorder=3)
    c.set_xlim(-0.15, 0.3)
    c.set_ylim(-0.45, 0.45)
    c.set_yticks([])
    c.set_xlabel("AUC difference: HER2 burial − prior")
    c.set_title("c  Paired difference (n=34)", loc="left")
    c.text(
        0.5, 0.78, f"{p['diff']:+.3f}  ({p['lo']:+.3f}, {p['hi']:+.3f})", transform=c.transAxes, ha="center"
    )
    fig.suptitle("bH1: antigen-dependent binding energetics")
    save(fig, "bh1_aggregate")


if __name__ == "__main__":
    plot_makowski()
    plot_titeseq()
    plot_bh1()
