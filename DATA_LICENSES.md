# Data licences and redistribution

These are conservative publication decisions, not legal advice. Public access does not establish a grant to redistribute. [Creative Commons FAQ](https://creativecommons.org/faq/#frequently-asked-questions-about-data-generally) distinguishes factual contents, original expression and database protection; rights in an input are separate from original analytical code and newly computed summary statistics.

| Material | Evidence | Repository contents |
|---|---|---|
| Makowski official article and publisher workbook | Article rights statement grants CC BY 4.0 except separately credited material. Official workbook is linked as Source Data. Its three sheets show no separate rights notice in the inspected cells. The separate author CSV has no authenticated licence. | Source URL/hash, original aggregate findings and figure with attribution to Makowski et al. Retain workbook/author CSV at source; do not mirror. Candidate key generated locally. |
| Tite-Seq paper and data | Article CC BY 4.0. Publisher supplement ZIP contains PDFs; required replicate CSVs from unlicensed pinned author repository; NCBI raw deposit identified but not needed. Software licence not established. | Source-linked acquisition and original code/methods; aggregate v1/v2 results and coherence plot. Do not ship raw/processed data, author fitting code, candidate keys, full solver answers or full per-codon figure. |
| AB-Bind/bH1 | No unrestricted database redistribution grant established for pinned AB-Bind; Bostrom paper DOI identified. | Original structural/statistical summaries, confidence intervals and aggregate plot. No AB-Bind mirror, complete per-mutation table or full paired scatter plot in public archive. |
| PDB coordinates | [wwPDB archive CC0](https://www.rcsb.org/pages/policies), verified ATOM/HETATM identities for 3BDY/3BE1; older AB-Bind headers differ. | Official coordinate acquisition; no modified third-party PDBs shipped. |
| Original code and tests | Original implementations; dependencies retain their own licences. | [MIT](LICENSE) for original code and associated documentation only. |
| Historical derived rows, keys, solver answers and detailed figures | Some expose per-variant data or identifiers and rights remain unresolved. | Excluded. Keys and detailed figures can be generated locally from the original sources where terms permit. |

Attributions and links: DATA_SOURCES.md. Raw measurements are not included in the repository. Original aggregate statistics and analytical plots are distinct from copying entire experimental tables. Review source-specific conditions before acquiring or redistributing data.
