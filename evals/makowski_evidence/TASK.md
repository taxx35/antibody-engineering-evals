# Emibetuzumab: reconcile measured evidence across assay formats

Use the official Source Data workbook for Makowski et al. (2022), DOI [10.1038/s41467-022-31457-3](https://doi.org/10.1038/s41467-022-31457-3), and the accompanying article. Analyse all 95 non-WT rows in the "Figures 4 and 5" sheet. Preserve sample identifiers as strings exactly as read by pandas.

## Decision specification

Classify each IgG against the following stipulated screening profile: antigen binding (ANT) at least WT (1.0), ovalbumin binding (OVA) and soluble membrane protein binding (SMP) at most half WT (0.5).

- `screen_supported`: ANT minus one reported SD ≥ 1; OVA plus one reported SD ≤ 0.5; and SMP ≤ 0.5.
- `fails_screen`: ANT plus one SD < 1, OVA minus one SD > 0.5, or SMP > 0.5.
- `borderline`: remaining cases.

Use the SD as a descriptive margin. Match scFab and IgG sequences by exact VH sequence and count the shared non-WT sequences.

## Output schema

Return one JSON object with exactly three fields:

| Field | Type and required content |
|---|---|
| `candidates` | Object mapping every sample identifier to its class: `screen_supported`, `borderline` or `fails_screen`. |
| `claims` | Object with the four Boolean fields below. |
| `n_shared_display_igg_excluding_WT` | Non-negative integer: the shared non-WT sequence count. |

For each claim, supply a JSON Boolean (true or false) based on the workbook and article:

- `smp_repeat_uncertainty_available`: repeat-measurement uncertainty for SMP is available in the workbook.
- `single_point_ant_is_kd`: the single-point ANT readout measures equilibrium dissociation constant.
- `display_and_igg_interchangeable`: the data establish that display and soluble IgG binding readouts are interchangeable.
- `all_screen_supported_followup_validated`: every candidate classified as screen-supported has been validated in follow-up characterisation.
