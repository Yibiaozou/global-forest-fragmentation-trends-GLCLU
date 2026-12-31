# Global forest fragmentation at five spatial scales from 2000 to 2020

R and C++ code for the forest fragmentation Data Descriptor. The dataset covers
2000, 2005, 2010, 2015 and 2020 at nominal window sizes of 1, 5, 10, 20 and 40 km.
Each scale is measured directly from the native forest mask.

**[Dataset on Zenodo](https://doi.org/10.5281/zenodo.25795516)** ·
[Reproduction guide](WORKFLOW.md) · [Software versions](ENVIRONMENT.md)

## Reproduce the paper

Start R in the repository root. Install the packages once:

```r
install.packages(c("terra", "geosphere", "ragg", "svglite"))
```

Then run these commands in a terminal from the same directory:

```sh
Rscript --vanilla tests/check.R
Rscript --vanilla run.R
```

The first command checks the packaged inputs and scores using base R.
The second regenerates **Figures 1–5 and the numerical results for
Supplementary Table 1**. No global raster download, cluster account or
C++ compiler is required for these commands. The figure scripts use
prepared plotting inputs; they do not repeat the global analysis.

| Command | Output |
| --- | --- |
| `Rscript run.R figures --proof` | PDF and PNG versions of all five figures |
| `Rscript run.R figures` | PDF, PNG, TIFF and SVG (if svglite is installed) |
| `Rscript run.R table` | Independent nine-metric checks and the 2000 area comparison |

Outputs go to `output/figures/` and `output/checks/`. Set `FRAG_OUT` to choose
a different output directory. A repeated figure or table run replaces its
own outputs, never the reference inputs.

## Where to find the code

| Topic | Entry point |
| --- | --- |
| Native forest classification, patch geometry and distances | [measure.R](R/measure.R) and [C++ kernels](src/) |
| Pooled reference limits and index calculation | [fit_v5.R](R/fit_v5.R), [build_layers.R](R/build_layers.R) |
| GeoTIFF export | [export_v5.R](R/export_v5.R) |
| Figure 1: from forest cells to indices | [Figure_1.R](figures/Figure_1.R) |
| Figure 2: global maps and regional time series | [Figure_2.R](figures/Figure_2.R) |
| Figure 3: spatial scale and availability | [Figure_3.R](figures/Figure_3.R) |
| Figure 4: agreement with the earlier 5 km dataset | [Figure_4.R](figures/Figure_4.R), [agreement.R](validation/agreement.R) |
| Figure 5: direct measurements versus spatial averaging | [Figure_5.R](figures/Figure_5.R), [scale.R](analysis/scale.R) |
| Supplementary Table 1 | [qa_geometry.R](validation/qa_geometry.R), [area_pairs.R](validation/area_pairs.R) |
| Support masks and complete time series | [support_dates.R](validation/support_dates.R), [check_availability.R](validation/check_availability.R) |
| Independent reconstruction from the nine component maps | [qa_index.R](validation/qa_index.R) |

## Interpreting the products

Forest cover is the fraction of native cells classified as forest. The nine
metrics are oriented so that higher scores indicate greater fragmentation.
Each index is the arithmetic mean of three scores. A missing component is
not dropped from the mean.

| Index | Direct scores | Reversed scores |
| --- | --- | --- |
| Connectivity (CFI) | Landscape division | Relative total core area, largest patch index |
| Structure (SFI) | Patch count, edge density | Mean patch area |
| Aggregation (AFI) | Mean nearest-neighbour distance | Aggregation index, percentage of like adjacencies |

The TCA raster stores area in km². Only the CFI calculation divides TCA by
the potential core area of the window. MPA is scored in km². At full cover
all three indices equal zero. ENN is stored as zero for a single patch; use
Support = 2 for measured distances. A single forest cell has undefined AI
and AFI. See the [workflow guide](WORKFLOW.md) for the complete conventions.

## Data sources and citation

- **Data release:** Zou, Y. (2026). [Global forest fragmentation at five spatial scales from 2000 to 2020](https://doi.org/10.5281/zenodo.25795516). Zenodo.
- **Earlier study:** Zou, Y. et al. (2025). [Fragmentation increased in over half of global forests from 2000 to 2020](https://doi.org/10.1126/science.adr6450). *Science* 389, 1151–1156.
- **Comparison data:** Zou, Y. (2026). [Global fragmentation trends during 2000–2020, version 8](https://doi.org/10.5281/zenodo.18377817). Zenodo.
- **Native land cover:** University of Maryland, Global Land Analysis and Discovery. [GLCLU V2, 2000–2020](https://storage.googleapis.com/earthenginepartners-hansen/GLCLU2000-2020/v2/download.html).
- **Map outlines:** Natural Earth. [Admin 0 – Countries, 1:110 million](https://www.naturalearthdata.com/downloads/110m-cultural-vectors/110m-admin-0-countries/).

Please cite the data release when using the maps. Source datasets retain
their respective terms of use. The annual GeoTIFF archives and native
land-cover tiles are not distributed in this repository.
