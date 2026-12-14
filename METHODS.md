# Methods

## Objective

Quantify tumour–immune spatial architecture using composition, proximity and connectivity, evaluate measurements across spatial scales, compare with simple established statistical references and examine transfer across independent imaging cohorts.

## Cohort construction

Keren MIBI: 201,656 original cell rows from 43 IDs; 40 eligible patients, 197,678 cells. One tissue excluded by the original publication has no corresponding cell records; three additional sample IDs lack corresponding images/classification. Centroids reconstructed from integer label masks with exact pixel-area agreement for all included cells. Immune Group 2; tumour Groups 5–6. Direct pixel adjacency yielded no usable cell-contact edges in the supplied masks; spatial graphs were therefore constructed from centroid distances. Mixed (19), compartmentalized (15), cold (6). Classification benchmark excludes cold tissues only.

Basel IMC: 285,851 cells, 100 patient images, 18 TNBC. Immune metaclusters 1–6; epithelial proxy 14–27; other 7–13. Marker audit is included; EpCAM is unavailable in the extracted marker table (all 27 means missing) and is not evidence for the mapping. Epithelial identity is not confirmed malignancy for every individual cell. Original clinical data remain local.

## Measurement

Abundance = count of phenotype / total cells. Proximity = median distance from each immune centroid to its closest tumour/epithelial centroid. For a radius r, construct an undirected graph among immune and tumour cells only. Let E be the number of edges, I and T the two cell counts, and N=I+T. The conditional random-label expectation is E × 2IT/[N(N−1)]. Mixing is observed cross-type edges / expectation. This expectation corresponds to the fixed-graph random-label null used in neighbourhood enrichment. A value below one denotes reduced mixing versus random labels. Other cells remain in abundance denominators. No edges or absent groups yield undefined mixing. The null ignores tissue compartments and boundaries; it does not identify causal immune exclusion.

Original MIBI radii: 25, 50, 100, 200 pixels. Basel uses both conditional scale branches (MIBI 800/2048 or 0.5 µm/pixel; IMC assumed 1 µm/pixel). Actual image-specific physical spacing is unresolved. Native coordinates are retained. Cross-cohort figures use the 800/2048 calibration branch. No formal equivalence test was performed.

## Statistical comparison

Keren: logistic regression C=1 with training-fold scaling and leave-one-patient-out predictions, fixed features and 34 non-cold tissues. 199 permutations per tissue at 100 px, random seed 20261213. 10,000 stratified paired patient resamples of fixed out-of-fold predictions, seed 20261214; intervals conditional on fitted models, not full retraining or multiplicity adjustment. Nearest distance, random-label Z, abundance, mixing and combinations are reported. Spatially derived labels are not independent clinical endpoints.

Basel: 99 label permutations per tissue at 39.0625 coordinate units, unadjusted lower-tail p-values, seed 20261213. Median intervals from 10,000 patient bootstrap resamples (same seed). Calibration and subgroup results are descriptive. Original Basel and MIBI labels are not equivalent; independent classifier validation was not conducted.

Exploratory survival: 99 known-subtype patients, 28 deaths; other patients censored at follow-up. Cox Efron ties, age, ordinal grade, TNBC indicator and immune fraction, plus mixing and/or log median distance. Numeric covariates standardized. Five-fold stratified evaluation with training-fold scaling, seed 20261213; within-fold comparable-pair concordance aggregated across folds. HR for mixing 1.576 (1.076–2.308, nominal p=.0196), alternate radius HR 1.612 (1.078–2.411, p=.0201), exported as mix_radius50 (in-sample sensitivity fit only; no cross-validation). Clinical baseline C-index .747; +abundance .733; +mix .695; +proximity .690; +both .703. Limited events, incomplete covariates, unadjusted exploratory inference, no proportional hazards diagnostics or independent prognostic validation. No improvement in clinical prediction established.

## Figures and explorer

Figures use measured aggregates or Basel centroids. Atlas example pair is selected retrospectively among tissues with >=2,000 cells, >=200 immune cells and >=500 epithelial cells, immune abundance differing by no more than 2.5 percentage points, maximizing mixing difference; not a validation sample. The browser shows all Basel cell centroids, not segmentation boundaries. Neighbourhood inspection uses display-rounded coordinates; whole-tissue metrics are precomputed from unrounded source measurements. Radius playback changes the selected scale only. Coordinates rounded to 3 decimals only for display. Public B IDs are assigned in ascending original patient-ID order; they are pseudonymous and can be linked to the publicly available source. They are not anonymous. No individual clinical fields are exported. MIBI point clouds are omitted pending confirmation of redistribution terms.

## References

- Keren et al. Cell (2018). https://doi.org/10.1016/j.cell.2018.08.039
- Jackson, Fischer et al. Nature (2020). https://doi.org/10.1038/s41586-019-1876-x
- Squidpy: https://doi.org/10.1038/s41592-021-01358-2
- spicyR: https://bioconductor.org/packages/release/bioc/html/spicyR.html
- Benchmarking spatial colocalization methods: https://doi.org/10.1080/29979676.2024.2437947

Squidpy/spicyR packages were not executed; the fixed-graph null and nearest-distance comparator were independently implemented and evaluated.
