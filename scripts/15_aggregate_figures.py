"""Figures of original aggregate statistics; no complete measurement tables are plotted."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

R=Path(__file__).resolve().parents[1]
out=R/"figures/aggregate";out.mkdir(parents=True,exist_ok=True)
plt.rcParams.update({"font.size":11,"axes.spines.top":False,"axes.spines.right":False,"pdf.fonttype":42})
blue="#19536b";orange="#bc6b23";gray="#a8afb2"
def save(fig,name):
    fig.savefig(out/(name+".png"),dpi=300,bbox_inches="tight");fig.savefig(out/(name+".pdf"),bbox_inches="tight")
    plt.close(fig)
m=json.load(open(R/"results/makowski_evidence.json"))
fig,ax=plt.subplots(1,2,figsize=(10,4.4),layout="constrained")
counts=[m["two_endpoint_point_n"],m["three_endpoint_point_n"],m["class_counts"]["screen_supported"]]
a=ax[0];bars=a.barh([2,1,0],counts,color=[gray,orange,blue]);a.bar_label(bars,padding=3)
a.set_yticks([2,1,0],["ANT + OVA\npoint estimates","Add SMP\npoint estimate","Add ANT/OVA\n1-SD margins"])
a.set_xlim(0,31);a.set_xlabel("IgGs satisfying screen (of 95)")
a.set_title("a  Measured screen")
a=ax[1];y=[3,2,1,0];labels=["Lowest VH pI","Highest ANT","Lowest OVA","Lowest SMP"]
hits=[m["comparator_top_k"][x]["hits"] for x in ["VH_pI","ANT Binding","OVA Binding","SMP Binding"]]
bars=a.barh(y,hits,color=blue);a.bar_label(bars,padding=3);a.set_yticks(y,labels);a.set_xlim(0,10.5);a.set_xlabel("Screen-supported records among top 10")
a.axvline(10,color=gray,ls="--");a.set_title("b  Single-metric shortlists")
fig.suptitle("Emibetuzumab: selection changes when measured constraints are reconciled")
save(fig,"makowski_decision_yield")
# Historical solver grades vs coherent methods
E=R/"evals/eval_a_titeseq_evidence/results"
j1=json.load(open(E/"coherence_v1.json"));j2=json.load(open(E/"coherence_v2.json"))
fig,ax=plt.subplots(1,2,figsize=(10,4.6),layout="constrained")
a=ax[0];x=np.arange(2);bottom=np.zeros(2)
for n,color in [(1,blue),(2,gray),(3,orange)]:
 vals=[j["accepted_label_set_sizes"].get(str(n),0) for j in [j1,j2]]
 a.bar(x,vals,bottom=bottom,color=color,label=f"{n} label"+("s" if n>1 else ""))
 bottom+=vals
a.set_xticks(x,["v1 (6 methods)","v2 (36 methods)"]);a.set_ylabel("Candidates (of 95)");a.set_title("a  Allowed label set size");a.legend(frameon=False)
a=ax[1];names=list(j1["historical_answers"]); y=np.arange(len(names))
for j,color,shift,lab in [(j1,gray,-.12,"v1"),(j2,blue,.12,"v2")]:
 a.scatter([j["historical_answers"][k]["best_method_matches"] for k in names],y+shift,s=40,color=color,label=lab)
a.set_yticks(y,["Open 1","Open 2","Open 3","Prescriptive 1","Prescriptive 2","Prescriptive 3"]);a.invert_yaxis();a.axvline(95,color=gray,ls="--");a.set_xlim(62,98);a.set_xlabel("Best whole-method agreement (of 95)");a.set_title("b  Historical answers");a.legend(frameon=False)
fig.suptitle("Tite-Seq: allowing more labels does not imply one coherent explanation")
save(fig,"titeseq_key_adjudication")
# Compact bH1 uncertainty presentation
fig,ax=plt.subplots(1,2,figsize=(9.7,3.8),layout="constrained")
b=json.load(open(R/"results/bh1_specificity.json")); p=json.load(open(R/"results/bh1_paired_auc.json"))["HER2 hotspot, ddG >= 1.0: burial on HER2 minus residue prior Y/W/R/F"]
a=ax[0];a.barh([1,0],[len(b["her2_specific"]),len(b["vegf_specific"])],color=[orange,blue]);a.set_xlim(0,10);a.set_yticks([1,0],["HER2","VEGF"]);a.set_xlabel("Hotspots without material other-antigen loss (of 10)");a.set_title("a  Antigen-specific effects")
a=ax[1];a.axvline(0,color=gray,ls="--");a.hlines(0,p["lo"],p["hi"],color=blue,lw=2);a.scatter(p["diff"],0,color=blue,s=50);a.set_xlim(-.15,.3);a.set_ylim(-.45,.45);a.set_yticks([0],["HER2"]);a.set_xlabel("AUC difference: burial − residue prior");a.set_title("b  Paired bootstrap, n = 34");a.text(p["diff"],.19,f'{p["diff"]:+.3f}  ({p["lo"]:+.3f}, {p["hi"]:+.3f})',ha="center",fontsize=10)
save(fig,"bh1_aggregate")
