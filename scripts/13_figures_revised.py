"""Detailed figures generated locally from the acquired experimental data.

fig_titeseq_met   Tite-Seq binding after substitution at the two Met sites of 4-4-20: individual synonymous codons, the per-replicate
                  median over codons, assay-ceiling (right-censored) values drawn open, and the evidence class of the frozen key v1
                  with its non-decisive candidates hatched.  Data show binding only, not oxidation.
fig_bh1_revised   bH1 alanine scan: hotspot (>= 1.0) and neutral (<= 0.5) thresholds, n and cohort per method, and the paired
                  difference between burial and the residue-type prior (no claim of equivalence or of superiority).
"""
import json
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle

from common import DATA, HI, RES

HERE = os.path.dirname(os.path.abspath(__file__))
EVAL = os.path.join(os.path.dirname(HERE), "evals", "eval_a_titeseq_evidence")
sys.path.insert(0, EVAL)
import reference as R  # noqa: E402

BLUE, VERM, AMBER, GREY, BLACK, LIGHT = "#0072B2", "#D55E00", "#E69F00", "#8A8A8A", "#222222", "#C9C9C9"
CLASS_COL = dict(supported=BLUE, ambiguous=AMBER, unsupported="#BDBDBD")


def fig_titeseq_met(figsize=(7.2, 5.5)):
    key = json.load(open(os.path.join(EVAL, "results", "key.json")))
    kc = {(c["site"], c["substitution"]): c for c in key["candidates"]}
    long = R.load_long(os.path.join(DATA, "titeseq"))
    ref = R.wt_reference(long)
    cod = R.codon_table(long, ref)
    rs = R.replicate_summary(cod, "median")
    ceil_dl = {r: HI - float(ref.W[r]) for r in (1, 2, 3)}          # assay ceiling expressed as loss against that replicate's wild type
    panels = [("H1:7", "Met34 in CDR-H1 (PDB H34, Kabat H34)"), ("H3:6", "Met105 in CDR-H3 (PDB H105, Kabat H99)")]
    fig, axes = plt.subplots(2, 1, figsize=figsize, sharey=True)
    thr = np.log10(R.FOLD)
    off = {1: -0.27, 2: 0.0, 3: 0.27}
    ymin = min(cod.dL.min(), rs.dL.min())
    ylo, yhi = ymin - 0.62, max(ceil_dl.values()) + 0.35
    for ax, (site, name) in zip(axes, panels):
        s = rs[rs.site == site]
        order = s.groupby("aa").dL.mean().sort_values().index.tolist()
        ax.axhspan(min(ceil_dl.values()), max(ceil_dl.values()), color="#EDEDED", lw=0, zorder=0)
        ax.axhline(thr, color=GREY, lw=0.8, ls="--", zorder=1)
        counts = {"supported": 0, "ambiguous": 0, "unsupported": 0}
        for i, aa in enumerate(order):
            c = kc[(site, aa)]
            counts[c["primary_label"]] += 1
            for r in (1, 2, 3):
                cc = cod[(cod.site == site) & (cod.aa == aa) & (cod.rep == r)]
                k = len(cc)
                xs = i + off[r] + (np.linspace(-0.085, 0.085, k) if k > 1 else np.zeros(1))
                ceil = cc.ceil.values
                ax.scatter(xs[~ceil], cc.dL.values[~ceil], s=5, color=GREY, lw=0, alpha=0.8, zorder=2)
                ax.scatter(xs[ceil], cc.dL.values[ceil], s=6, facecolors="none", edgecolors=GREY, lw=0.5, zorder=2)
                m = float(s[(s.aa == aa) & (s.rep == r)].dL.iloc[0])
                censored = m >= ceil_dl[r] - 1e-6
                ax.scatter([i + off[r]], [m], s=17, facecolors="white" if censored else BLACK, edgecolors=BLACK, lw=0.9, zorder=4)
            col = CLASS_COL[c["primary_label"]]
            ax.add_patch(Rectangle((i - 0.42, ylo + 0.1), 0.84, 0.26, facecolor=col, edgecolor=BLACK if not c["decisive"] else col,
                                   hatch=None if c["decisive"] else "//////", lw=0.4, zorder=3))
        ax.set_xticks(range(len(order)))
        ax.set_xticklabels([a + ("†" if a in "CW" else "") for a in order])
        ax.set_xlim(-0.7, len(order) - 0.3)
        ax.set_ylim(ylo, yhi)
        ax.set_title(f"{name}: {counts['supported']} supported, {counts['ambiguous']} ambiguous, {counts['unsupported']} unsupported", loc="left")
        ax.set_xlabel("Substitution for Met (ordered by mean loss over replicates)")
        ax.text(len(order) - 0.45, thr + 0.07, "5-fold weaker", ha="right", va="bottom", color=GREY)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        ax.set_yticks([0, 1, 2, 3, 4])
    axes[0].set_ylabel("Loss of binding vs wild type,\n" + r"$\Delta\log_{10}K_{\mathrm{d}}$ (higher = weaker)")
    axes[1].set_ylabel("Loss of binding vs wild type,\n" + r"$\Delta\log_{10}K_{\mathrm{d}}$ (higher = weaker)")
    h1 = [Line2D([], [], marker="o", ls="", color=BLACK, ms=4.2, label="replicate median over synonymous codons"),
          Line2D([], [], marker="o", ls="", mfc="white", mec=BLACK, ms=4.2, label="median at assay ceiling (right-censored)"),
          Line2D([], [], marker="o", ls="", color=GREY, ms=2.4, label="one synonymous codon (open: at ceiling)"),
          Patch(facecolor="#EDEDED", label="assay ceiling (range over the 3 replicates)"),
          Line2D([], [], ls="", label="three replicates per substitution, left to right")]
    h2 = [Patch(facecolor=CLASS_COL["supported"], label="supported"), Patch(facecolor=CLASS_COL["ambiguous"], label="ambiguous"),
          Patch(facecolor=CLASS_COL["unsupported"], label="unsupported"),
          Patch(facecolor="white", edgecolor=BLACK, hatch="//////", lw=0.4, label="not decisive"),
          Line2D([], [], ls="", label="† Cys or Trp: flagged residue")]
    fig.legend(handles=h1, loc="upper left", bbox_to_anchor=(0.08, 1.01), ncol=2, frameon=False, handletextpad=0.3, columnspacing=1.2)
    fig.legend(handles=h2, loc="lower center", bbox_to_anchor=(0.55, -0.02), ncol=5, frameon=False, handletextpad=0.4, columnspacing=1.2,
               title="Evidence class (frozen key v1; each bar sits under its substitution)", title_fontsize=None, alignment="left")
    fig.tight_layout(rect=(0, 0.08, 1, 0.88))
    return fig


def fig_bh1_revised(figsize=(7.2, 5.0)):
    j = pd.read_csv(os.path.join(RES, "bh1_dual.csv"))
    sp = json.load(open(os.path.join(RES, "bh1_specificity.json")))
    pa = json.load(open(os.path.join(RES, "bh1_paired_auc.json")))
    HOT, NEU = 1.0, 0.5
    fig = plt.figure(figsize=figsize)
    gs = fig.add_gridspec(2, 2, width_ratios=[1.0, 1.28], hspace=0.78, wspace=0.95)
    a, b, c = fig.add_subplot(gs[:, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, 1])
    other = ~(j.her2_specific | j.vegf_specific | j.shared)
    xlo, xhi, ylo, yhi = -1.3, 2.3, -1.0, 3.0
    a.add_patch(Rectangle((xlo, HOT), NEU - xlo, yhi - HOT, facecolor=VERM, alpha=0.07, lw=0, zorder=0))       # HER2 >= 1.0, VEGF <= 0.5
    a.add_patch(Rectangle((HOT, ylo), xhi - HOT, NEU - ylo, facecolor=BLUE, alpha=0.07, lw=0, zorder=0))       # VEGF >= 1.0, HER2 <= 0.5
    for v in (HOT,):
        a.axvline(v, color=GREY, lw=0.8, ls="--", zorder=1)
        a.axhline(v, color=GREY, lw=0.8, ls="--", zorder=1)
    for v in (NEU,):
        a.axvline(v, color=GREY, lw=0.8, ls=":", zorder=1)
        a.axhline(v, color=GREY, lw=0.8, ls=":", zorder=1)
    a.scatter(j.dd_V[other], j.dd_H[other], s=16, color=LIGHT, marker="o", lw=0, zorder=2)
    a.scatter(j.dd_V[j.vegf_specific], j.dd_H[j.vegf_specific], s=22, color=BLUE, marker="s", lw=0, zorder=3)
    a.scatter(j.dd_V[j.her2_specific], j.dd_H[j.her2_specific], s=26, color=VERM, marker="^", lw=0, zorder=3)
    a.scatter(j.dd_V[j.shared], j.dd_H[j.shared], s=22, color=BLACK, marker="D", lw=0, zorder=3)
    off = {"H:R58A": (-2, 10, "center"), "H:R50A": (-2, -11, "center"), "H:Y33A": (8, 3, "left"), "H:Y56A": (-8, 3, "right"),
           "L:T94A": (-8, -2, "right"), "H:Y100aA": (-8, -7, "right"), "H:W95A": (-4, 14, "right"), "L:W50A": (8, -3, "left")}
    for _, r in j.iterrows():
        if r.mut in off:
            dx, dy, ha = off[r.mut]
            a.annotate(r.mut.replace(":", " "), (r.dd_V, r.dd_H), xytext=(dx, dy), textcoords="offset points", ha=ha, va="center",
                       color=VERM if r.her2_specific else BLACK, arrowprops=dict(arrowstyle="-", color=GREY, lw=0.5, shrinkA=0, shrinkB=2))
    a.set_xlim(xlo, xhi)
    a.set_ylim(ylo, yhi)
    a.set_xlabel(r"Loss of VEGF binding, $\Delta\Delta G$ (kcal/mol)")
    a.set_ylabel(r"Loss of HER2 binding, $\Delta\Delta G$ (kcal/mol)")
    n_h, n_v = int((j.dd_H >= HOT).sum()), int((j.dd_V >= HOT).sum())
    a.set_title(f"{int(j.her2_specific.sum())} of {n_h} HER2 hotspots and {int(j.vegf_specific.sum())} of {n_v} VEGF\nhotspots are neutral for the other antigen", loc="left")
    all_light = bool((j[j.vegf_specific].chain == "L").all())
    hs = [Line2D([], [], ls="", marker="^", color=VERM, ms=4.5, label=f"HER2-specific (n = {int(j.her2_specific.sum())})"),
          Line2D([], [], ls="", marker="s", color=BLUE, ms=4, label=f"VEGF-specific (n = {int(j.vegf_specific.sum())}" + (", all light chain)" if all_light else ")")),
          Line2D([], [], ls="", marker="D", color=BLACK, ms=3.8, label=f"hotspot for both (n = {int(j.shared.sum())})"),
          Line2D([], [], ls="", marker="o", color=LIGHT, ms=4, label=f"other (n = {int(other.sum())})"),
          Line2D([], [], ls="--", color=GREY, lw=0.9, label=r"hotspot: $\Delta\Delta G \geq 1.0$"),
          Line2D([], [], ls=":", color=GREY, lw=0.9, label=r"neutral: $\Delta\Delta G \leq 0.5$")]
    a.legend(handles=hs, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2, frameon=False, handletextpad=0.3, columnspacing=1.0)

    # panel b: AUC for ranking HER2 hotspots, 95% bootstrap interval, n and cohort per method
    items = [("burial on HER2 (own antigen)", "burial on HER2 (3BE1, own antigen)", True),
             ("residue-type prior Y/W/R/F", "residue prior Y/W/R/F", True),
             ("trastuzumab/HER2 ΔΔG", "trastuzumab/HER2 ddG (same antigen, other antibody)", False),
             ("burial on VEGF (other antigen)", "burial on VEGF (3BDY, other antigen)", False),
             ("VEGF ΔΔG (other antigen)", "VEGF ddG (other-antigen measurement)", False)]
    for i, (lab, k, focal) in enumerate(items[::-1]):
        d = sp["auc_her2_hotspot"][k]
        col = BLACK if focal else GREY
        b.plot([d["lo"], d["hi"]], [i, i], color=col, lw=1.3, zorder=2)
        b.scatter([d["auc"]], [i], s=22, color=col, zorder=3, lw=0)
    b.axvline(0.5, color=LIGHT, lw=0.8, ls="--", zorder=1)
    b.set_yticks(range(len(items)))
    b.set_yticklabels([f"{x[0]}\nn = {sp['auc_her2_hotspot'][x[1]]['n_pos'] + sp['auc_her2_hotspot'][x[1]]['n_neg']} ({sp['auc_her2_hotspot'][x[1]]['n_pos']} hotspots)" for x in items[::-1]])
    b.set_xlim(0.1, 1.0)
    b.set_ylim(-0.6, len(items) - 0.4)
    b.set_xlabel("AUC for HER2 hotspots (95% interval)")
    b.set_title("Intervals are wide for every method", loc="left")

    # panel c: paired AUC difference, burial on HER2 minus residue-type prior
    rows = [("hotspot ≥ 0.8", "HER2 hotspot, ddG >= 0.8: burial on HER2 minus residue prior Y/W/R/F"),
            ("hotspot ≥ 1.0 (as in b)", "HER2 hotspot, ddG >= 1.0: burial on HER2 minus residue prior Y/W/R/F"),
            ("hotspot ≥ 1.5", "HER2 hotspot, ddG >= 1.5: burial on HER2 minus residue prior Y/W/R/F"),
            ("≥ 1.0, prior ties broken\nby burial", "HER2 hotspot, ddG >= 1.0: burial on HER2 minus residue prior (tie-broken by burial)")]
    for i, (lab, k) in enumerate(rows[::-1]):
        d = pa[k]
        c.plot([d["lo"], d["hi"]], [i, i], color=BLACK, lw=1.3, zorder=2)
        c.scatter([d["diff"]], [i], s=22, color=BLACK, zorder=3, lw=0)
    hk = "HER2 hotspot, ddG >= 1.0: burial on HER2 minus residue prior Y/W/R/F"
    hi_row = [k for _, k in rows[::-1]].index(hk)
    d0 = pa[hk]
    c.annotate(f"{d0['diff']:+.3f} ({d0['lo']:+.3f} to {d0['hi']:+.3f})".replace("-", "\u2212"), (d0["diff"], hi_row), xytext=(0, 3), textcoords="offset points",
               ha="center", va="bottom", color=BLACK)
    c.axvline(0.0, color=GREY, lw=0.8, ls="--", zorder=1)
    c.set_yticks(range(len(rows)))
    c.set_yticklabels([f"{lab}\n({pa[k]['n_pos']} of {pa[k]['n']} hotspots)" for lab, k in rows[::-1]])
    c.set_xlim(-0.3, 0.4)
    c.set_ylim(-0.6, len(rows) - 0.4)
    c.set_xlabel("AUC difference, burial minus residue prior\n(paired bootstrap, 95% interval)")
    c.set_title("Burial minus residue prior: difference not\nresolved at n = 34", loc="left")
    for ax in (a, b, c):
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    return fig


if __name__ == "__main__":
    out = os.path.join(os.path.dirname(RES), "figures", "plain_matplotlib")   # unstyled versions; the delivered figures were drawn in recorded cells with the house style and panel letters
    os.makedirs(out, exist_ok=True)
    for nm, f in [("fig_titeseq_met_evidence.png", fig_titeseq_met), ("fig_bh1_revised.png", fig_bh1_revised)]:
        fig = f()
        fig.savefig(os.path.join(out, nm), dpi=300, bbox_inches="tight")
        fig.savefig(os.path.join(out, nm.replace(".png",".pdf")), bbox_inches="tight")
        plt.close(fig)
