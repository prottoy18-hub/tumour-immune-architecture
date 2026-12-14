# Tumour–immune spatial architecture

**Comparative analysis of cellular organization in multiplexed breast cancer imaging**

Fahad Fardin

[Interactive atlas](docs/index.html) · [Methods](METHODS.md) · [Figure legends](FIGURE_LEGENDS.md) · [Reproduction](REPRODUCIBILITY.md)

![Measured IMC tissue maps and cross-cohort connectivity estimates](figures/study_overview.png)

## Study

The spatial organization of immune cells is not captured by cell abundance alone. This study examines composition, immune-to-tumour proximity and multiscale connectivity across **483,529 measured cells in 140 patient tissues** from two independent multiplex imaging cohorts: 40 MIBI-TOF TNBC tissues and 100 Basel IMC breast cancer tissues, including 18 TNBC.

At the primary distance calibration, reduced tumour–immune connectivity relative to random labels was observed in 99/100 Basel tissues and all 18 TNBC tissues. Median observed/expected connectivity was 0.641 in MIBI TNBC and 0.645 in Basel TNBC. Connectivity increased with radius; the two calibration branches in Basel had Spearman ρ = 0.987.

For recovery of the published MIBI spatial classes, combining mixing and immune abundance yielded a leave-one-patient-out AUROC of 0.968 versus 0.874 for abundance alone (difference 0.095; conditional 95% bootstrap interval 0.018–0.211). Nearest-tumour distance yielded AUROC 0.993. These classes were originally spatially defined.

In the exploratory Basel survival analysis, adjusted mixing HR was 1.576 (95% CI 1.076–2.308, nominal p = 0.0196). Held-out clinical concordance did not improve with spatial variables. The cross-cohort investigation establishes descriptive applicability under the stated calibration assumptions, not statistical equivalence or a validated clinical predictor.

## Research outputs

| Analysis | Figure | Numerical source |
|---|---|---|
| Independent cohort comparison | [1](figures/01_cross_cohort.png) | [Cohort estimates](results/cohort_summary.csv) |
| Multiscale connectivity | [2](figures/02_multiscale.png) | [Panel data](figure_data/02_multiscale.csv) |
| MIBI class recovery | [3](figures/03_spatial_benchmark.png) | [Benchmark](results/keren_classification.csv), [paired intervals](results/keren_bootstrap.csv) |
| Basel survival analysis | [4](figures/04_survival_benchmark.png) | [Coefficients](results/basel_survival_coefficients.csv), [CV](results/basel_survival_cv.csv) |
| Measured tissue maps | [5](figures/05_tissue_atlas.png) | [Selected tissues](figure_data/05_tissue_atlas.csv), [centroid atlas](docs/index.html) |

Figures are available in PDF, SVG and 600-dpi PNG formats, with editable vector text. The atlas operates offline and permits tissue selection, phenotype visibility, pan/zoom, neighbourhood inspection, radius playback and CSV export. Playback changes the selected analytical radius, not cellular positions.

## Installation and example

Use an installed Python 3.11–3.13 interpreter. From the repository root in Windows PowerShell:

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -e .
.\.venv\Scripts\python.exe -m unittest discover -s tests -v
.\.venv\Scripts\python.exe -m tumourimmune data/example.csv --radii 1 5 10 --unit px --permutations 99 --out local_results/example.csv
```

On Linux/macOS, use `python3` and `.venv/bin/python`. The example is synthetic and checks the interface only. Open `docs/index.html` in a browser to view the 100 real Basel tissues; no Python is needed for the atlas.

### Input contract and API

CSV or CSV.GZ with `image_id,cell_id,x,y,phenotype`; phenotype must be `immune`, `tumour` or `other`. Cell IDs must be unique within each image. Supply coordinate units explicitly; use `--scale` only for a known conversion. The engine does not infer pixel size or patient grouping.

```python
from tumourimmune import analyze_table
import pandas as pd

cells = pd.read_csv("data/example.csv")
metrics = analyze_table(cells, [1, 5, 10], permutations=99)
print(metrics)
```

## Reproduction and rights

See [REPRODUCIBILITY.md](REPRODUCIBILITY.md) for acquisition, complete cohort reconstruction and exact execution commands. [METHODS.md](METHODS.md) describes the statistical references, calibration and interpretation. Raw sources and individual clinical records are not bundled. The MIT licence applies to the software code; the Basel coordinate-derived atlas is distributed under its source CC BY 4.0 terms. Original datasets are cited in [DATA_SOURCES.md](DATA_SOURCES.md). Cite the study sources and [software citation](CITATION.cff) when reusing the workflow.
