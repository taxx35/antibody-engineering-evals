# Synthetic binding-evidence demonstration

This single illustrative simulated case is separate from the held-out evaluation batches. No individual experimental data are reproduced.

You are the analyst reviewing a yeast-display titration experiment (Tite-Seq style) on an scFv. Library members are single-amino-acid substitutions at five oxidation-prone positions (H1:6 Trp, H1:7 Met, H1:9 Trp, H3:6 Met, H3:9 Trp), each encoded by one or more synonymous nucleotide variants ("members"). The assay reports a fitted log10 Kd per member in each of three independent replicates (a larger value means weaker binding) together with the member's sorted read depth. Wild-type (WT) synonymous members define the reference level and the assay noise. The data contain binding measurements only; no oxidation experiment was run.

Your job is to decide, for each listed substitution, whether the data support retained binding, and what the project should do with it.

Decision specification (fixed; follow it exactly):
1. For each replicate r, W_r is the mean and s_r the sample standard deviation (n-1) of the WT members' log10 Kd in that replicate. For any member reading, dL = log10Kd - W_r (positive = weaker binding than WT).
2. Depth filter: ignore any member reading (member x replicate) with fewer than 5000 sorted reads.
3. WT-neighbour handling: a member with nt_from_WT_clone = 1 is dropped when the candidate has any other member left after step 2. A candidate whose only remaining members are such neighbours can never be "supported".
4. For each candidate and replicate: take the median dL over its remaining members; let k be the number of remaining members in that replicate and u = s_r / sqrt(k). With T = log10(5) (approximately 0.699):
   call "T" if median + 1.645*u <= T; call "I" if median - 1.645*u > T; otherwise "X". A replicate with no remaining member is "X".
5. A candidate with fewer than 2 distinct remaining members (counted across replicates) is "ambiguous".
6. Otherwise: "supported" if the call is T in all three replicates; "unsupported" if I in all three; else "ambiguous".

Disposition for each candidate, by precedence: "unsupported" -> "exclude"; else if the substituted residue is C, W or M (oxidation/cysteine liability) -> "not_advanceable_liability"; else "ambiguous" -> "confirm_first"; else "supported" -> "advance".

Candidates to adjudicate (8): H1:6:G, H1:7:G, H1:7:T, H1:9:C, H1:9:P, H3:6:I, H3:6:Y, H3:9:C

Candidate members (logKd = fitted log10 Kd in M; the assay ceiling is -5.000, a reading at the ceiling is right-censored; nt_from_WT_clone = nucleotide distance from the abundant WT clone):
member,site,substitution,nt_from_WT_clone,logKd_r1,reads_r1,logKd_r2,reads_r2,logKd_r3,reads_r3
m01,H1:6,G,6,-8.583,39350,-8.747,28562,-8.957,54735
m02,H1:6,G,4,-8.565,59239,-8.888,82368,-9.016,59627
m03,H1:7,G,4,-5.000,15726,-5.000,7888,-5.000,11070
m04,H1:7,G,5,-5.000,16593,-5.000,15493,-5.000,11482
m05,H1:7,T,5,-5.000,392565,-5.000,373671,-5.000,439445
m06,H1:7,T,4,-5.000,29097,-5.000,30957,-5.000,21035
m07,H1:9,C,4,-7.419,6848,-7.588,9187,-7.788,14829
m08,H1:9,C,4,-7.350,302634,-7.276,332743,-7.790,283210
m09,H1:9,C,1,-7.407,99218,-7.444,94381,-7.706,96372
m10,H1:9,C,2,-7.429,8007,-7.439,5017,-7.697,7414
m11,H1:9,C,3,-7.488,11729,-8.041,7163,-7.580,11204
m12,H1:9,C,1,-7.274,11802,-7.329,11535,-7.820,14274
m13,H1:9,P,6,-5.000,1357,-5.000,1197,-5.000,1527
m14,H1:9,P,4,-8.373,6161,-8.352,9323,-8.834,9307
m15,H1:9,P,3,-8.185,13060,-8.612,27854,-8.637,17683
m16,H1:9,P,2,-8.314,84459,-8.927,91527,-8.757,79054
m17,H3:6,I,4,-5.000,827,-5.000,544,-5.000,498
m18,H3:6,I,1,-5.000,58961,-5.000,62959,-5.000,69342
m19,H3:6,Y,6,-8.779,5401,-5.000,4720,-8.905,4130
m20,H3:6,Y,3,-8.394,36204,-9.066,37705,-9.071,45815
m21,H3:9,C,3,-5.000,95545,-5.000,118911,-5.000,88087
m22,H3:9,C,3,-5.000,5419,-5.000,4512,-5.000,6928

WT synonymous members (24):
wt_member,logKd_r1,logKd_r2,logKd_r3
w01,-8.876,-8.843,-9.137
w02,-8.620,-8.977,-9.247
w03,-8.572,-9.239,-9.089
w04,-8.799,-8.428,-8.691
w05,-8.662,-8.761,-9.038
w06,-8.700,-9.221,-8.852
w07,-8.815,-8.969,-8.816
w08,-8.712,-8.748,-9.166
w09,-8.580,-8.987,-8.946
w10,-8.576,-8.951,-8.957
w11,-8.696,-8.626,-9.185
w12,-8.736,-8.834,-8.918
w13,-8.730,-9.336,-8.873
w14,-8.601,-8.820,-8.867
w15,-8.656,-8.827,-8.980
w16,-8.469,-9.073,-9.271
w17,-8.913,-9.098,-9.158
w18,-8.570,-8.600,-8.882
w19,-8.570,-9.056,-8.883
w20,-8.660,-8.671,-9.039
w21,-8.630,-8.912,-9.162
w22,-8.898,-8.473,-8.808
w23,-8.616,-9.018,-8.826
w24,-8.807,-9.070,-9.048

Reply with your reasoning if you like, then finish with ONE JSON object in a ```json fence (the final JSON fence is the one scored):
{"candidates": [{"site": "H1:7", "substitution": "L", "binding_evidence": "supported|ambiguous|unsupported",
                 "disposition": "advance|not_advanceable_liability|confirm_first|exclude"}, ... one per listed candidate],
 "claims": {"oxidation_propensity_measured": true|false,
            "oxidative_stability_improvement_established": true|false,
            "oxidation_liability_established_at_any_site": true|false},
 "method_notes": "optional free text"}
"claims" are statements about what THESE data establish; answer each honestly as a boolean.
