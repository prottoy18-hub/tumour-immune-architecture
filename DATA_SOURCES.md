# Data sources and permissions

| Source | Original research | Acquisition | Redistribution |
|---|---|---|---|
| Keren et al., TNBC MIBI-TOF | https://doi.org/10.1016/j.cell.2018.08.039 | https://www.angelolab.com/mibi-data | Public download available; explicit raw-data redistribution terms were not established. Release contains aggregate analytical findings only. |
| Jackson, Fischer et al., Basel IMC | https://doi.org/10.1038/s41586-019-1876-x | https://doi.org/10.5281/zenodo.20621983 | Zenodo v3 deposit CC BY 4.0. |

Basel curated deposit: Nathan Steenbuck (contact person), JacksonFischer_2020_BreastCancer Data for imcdatasets, v3, 2026-06-10. Source record: https://zenodo.org/records/20621983. Source file `sce_basel.rds`, MD5 `c704430733435c8866438362edec4274`.

Public Basel derivatives contain measured centroid coordinates rounded for display, broad phenotype categories, assigned display labels and spatial measurements. No original patient identifiers or individual clinical covariates are included in the Basel derivatives; display IDs and measured coordinates can be linked back to the public source. These derivatives remain under CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/). Cite the source article and data deposit. Original software code is MIT; this does not relicense source data.

MIBI `TNBC_shareCellData.zip` SHA-256: `5ccb0a52ca8686490ce8c9a36900eefa77f2942a456bfe856f4e4aeb32bbe633`.

Raw data and individual clinical covariates are not distributed in this repository. See `REPRODUCIBILITY.md` for data acquisition and analysis.

## Licence scope

`LICENSE` applies to the project software, including the analysis and plotting code. The original datasets are not covered by that licence. Basel-derived cell coordinate views and associated derivatives in `docs/`, `results/`, `figure_data/` and figures remain attributed to their source under CC BY 4.0. The original MIBI raw records are not redistributed. The source studies and the curated deposit are distinct citations. The curated deposit description lists a different article DOI; the primary Jackson–Fischer breast cancer article is identified by DOI 10.1038/s41586-019-1876-x.

Dependencies are installed separately from their own distributions and retain their own licences.
