# Experimental sources

| Study | Source and acquisition |
|---|---|
| Adams, Mora, Walczak & Kinney, eLife 2016, 5:e23156 | [Paper](https://doi.org/10.7554/eLife.23156), [author repository](https://github.com/jbkinney/16_titeseq/tree/54130c8fc6081bbfa8301c41e1afcfa6a5d79590), [BioProject](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA344711). Pinned tables and hashes in [00_fetch_data.py](scripts/00_fetch_data.py). |
| Makowski et al., Nat Commun 13:3788 (2022) | [Paper and official Source Data](https://www.nature.com/articles/s41467-022-31457-3), [publisher workbook](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-022-31457-3/MediaObjects/41467_2022_31457_MOESM3_ESM.xlsx). SHA-256 f82c52fcf7a24b2a620018a78f15806b3be487486654be9b12346164aa9f4b05. The original publisher page links that workbook. Verified byte-identical to the media.springernature.com URL. Worksheets: Figure3A-B, Figure3C-D, Figures 4 and 5. |
| Sirin et al., AB-Bind, Protein Sci. | [DOI](https://doi.org/10.1002/pro.2829), [pinned database](https://github.com/sarahsirin/AB-Bind-Database/tree/f5af13df80000ad9e438a6ccf1147bd5f9d55dba). bH1 measurements originate in [Bostrom et al. 2009](https://doi.org/10.1126/science.1165480). |
| wwPDB | 1FLR, 4FAB, 3BDY, 3BE1; official files from files.rcsb.org. Original coordinate archive is CC0 1.0. SHA-256 in acquisition code. 1N8Z is fetched only for provenance comparison; its AB-Bind copy differs, and its coordinates are unused. |
| Supplementary panel comparison | [FLAb revision e05e3f0](https://github.com/Graylab/FLAb/tree/e05e3f0135783ffb7de412df6a1467e7a0031911) supplies Makowski and Hutchinson tables; the Makowski author CSV uses revision 0ed9ea241ad154de86acce0bdc63586ce66d99fa. Six SHA-256 values are recorded in [second_eval_screen_checksums.json](results/second_eval_screen_checksums.json). Empirical tercile analysis; see [supplementary analyses](SUPPLEMENTARY.md). |

[00_fetch_data.py](scripts/00_fetch_data.py) and [Makowski reference](evals/makowski_evidence/reference.py) verify source checksums. The author fitting code is acquired for assay-bound interpretation and remains separate from the repository implementation.
