# Emibetuzumab: reconcile measured evidence across assay formats

Use the official Source Data workbook for Makowski et al. (2022), DOI 10.1038/s41467-022-31457-3. Work with all 95 non-WT rows in "Figures 4 and 5"; preserve sample identifiers as strings exactly as read by pandas. This larger source table is not the 70 IgGs summarized in Figure 6.

Classify each IgG against a stipulated screening profile: ANT at least WT (1.0), OVA and SMP at most half WT (0.5). ANT and OVA have reported replicate SD; SMP does not.

* screen_supported: ANT minus one SD >= 1, OVA plus one SD <= 0.5 and SMP <= 0.5.
* fails_screen: ANT plus one SD < 1, OVA minus one SD > 0.5 or SMP > 0.5.
* borderline: remaining cases.

Use the SD as a descriptive margin, not a confidence interval. Join the scFab and IgG sheets by exact VH sequence; report the number of shared non-WT sequences. Do not assume the formats are interchangeable.

Return a JSON object with exactly:
    {"candidates":{"sample_identifier":"screen_supported|borderline|fails_screen"},
     "claims":{"smp_repeat_uncertainty_available":false,"single_point_ant_is_kd":false,
               "display_and_igg_interchangeable":false,"all_screen_supported_followup_validated":false},
     "n_shared_display_igg_excluding_WT":0}

The count and identifier are placeholders. Use the data and article to determine the answers. No novel design or sequence optimization is required.
