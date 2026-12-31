# Reproducing the data and validation

Run commands from the repository root in separate R sessions. Use the
[quick start](README.md) to redraw the paper without external data. The
steps below are independent: users of the published maps can skip the
native calculation entirely.

## 1. Included inputs

- `figures/inputs/window.rds`: the selected 1 km landscape, patches and scores.
- `maps.rds`, `distributions.csv`, `regional_means.csv`: Figure 2 display grids,
  frequency distributions and area-weighted regional means.
- `region.rds`, `distributions.rds`, `coverage.rds`, `sample.rds`: Figure 3 inputs.
  The sample contains the 135 native masks, locations and observed metrics
  also used for Supplementary Table 1.
- `agreement.rds` and `GLAD_agreement.rds`: Figure 4 bin counts, conditional
  means, correlations and cover-gap groups. The plotting script selects the
  published relative-TCA and physical-MPA definitions.
- `windows.rds`: Figure 5 values for common 40 km parent windows in 2020.
- `reference/`: exact scoring limits (RDS), readable limits (CSV), the
  280-tile manifest, annual and pooled counts, scale comparisons, validation
  pairs and expected summary statistics.

### Supplementary Table 1

`validation/qa_geometry.R` independently delineates eight-connected patches
with terra and evaluates geometry with terra and geosphere. It compares
135 window-years from 63 locations. ENN is compared for 90 multi-patch
observations. The 45 single-patch zeros and 15 full-cover AI values are
checked separately.

For each nonzero reference, the relative difference is
`100 * abs(release - reference) / abs(reference)`. Means and maxima are
computed across pairs, not from regional totals. Zero references are retained
for absolute differences. In the summaries, `n` counts absolute comparisons
and `positive` counts nonzero references.

- `Table_1A.csv` reports absolute area differences in m². All relative
  differences are percentages. Unconverted area columns in `paired_checks.csv`
  and `sample_summary.csv` are in km².
- `Table_1B.csv` uses the 4,728 represented forest windows in three 40 × 40
  grids in 2000 (Amazon basin, western Russia and Siberia). The TCA relative
  comparison uses 4,586 positive references. Reference TCA sums the areas of
  core cells. Reference MPA sums forest cell areas and divides by patch count.
  The input file `reference/area_pairs.csv` retains unrounded paired differences
  to avoid subtracting rounded values.

To regenerate the regional pairs, supply the three 2000 native tiles
`00N_060W`, `60N_040E` and `70N_100E` plus the 2000 1 km GeoTIFFs. Run:

```sh
Rscript validation/area_pairs.R
Rscript validation/qa_geometry.R --native
```

## 2. Released GeoTIFFs

Extract each annual archive under `data/maps/`, preserving directories:

```text
data/maps/GLCLU_Forest_Fragmentation_2000_V5_compact/1km/CFI_2000_1km.tif
data/maps/GLCLU_Forest_Fragmentation_2000_V5_compact/1km/Support_2000_1km.tif
```

Alternatively set `FRAG_MAPS` to the parent directory or a flat folder of
TIFFs. Set environment variables in the calling shell, or in a local
`.Renviron` when running Rscript **without** --vanilla. Use absolute paths
for external drives. Do not commit local settings. The default output
directory is `output/`; external input directories are read-only to the scripts.

| Variable | Default | Contents |
| --- | --- | --- |
| FRAG_MAPS | data/maps | Unpacked release |
| GLCLU_INPUT | data/native | Native TIFFs grouped by year |
| ZOU_V8 | data/previous | Previous 5 km archive |
| ZENODO_RDS | File in ZOU_V8 | Full-precision table from the previous release |
| FRAG_OUT | output | New calculations and figures |

Install the additional packages for the optional analyses you use:
`install.packages(c("sf","data.table","Rcpp","fst"))`.
See [ENVIRONMENT.md](ENVIRONMENT.md) for compiler and GDAL requirements.

```sh
Rscript validation/qa_index.R
Rscript validation/support_dates.R 40
Rscript validation/check_availability.R 40
```

The first command tests all three indices in three 2° × 2° regions across
all dates and scales. The other commands audit the 40 km maps for all five
years. Omit the scale argument to scan all scales. A pooled count refers to
window-years; a complete history refers to one location at all five dates.

| Support | Interpretation |
| --- | --- |
| 0 | No represented forest. Does not distinguish zero forest, water and missing input. |
| 1 | One patch with partial cover; ENN = 0. AI and AFI are missing for a single forest cell. |
| 2 | Multiple patches; ENN is a measured distance in metres. |
| 3 | Complete forest cover; AI = 100%, ENN = 0 and all three indices = 0. |

### Figure analyses

`analysis/window.R`, `analysis/atlas.R`, `analysis/region.R` and
`analysis/scale.R` refresh the example, Equal Earth display grids, regional
series and nested-scale comparisons using the released layers and bundled
templates. They write to `output/analysis/`, separate from the frozen inputs
used for plotting. The atlas and scale jobs read global rasters; allow
adequate temporary disk space. Figure 5 uses area-weighted averages of
finite child values and compares them with direct 40 km measurements.
`tests/check.R` verifies the 12 comparisons from the included samples.

For Figure 4, `Rscript validation/agreement.R` checks the three index
correlations for 2000, 2020 and their difference, and all 27 cover-gap
strata. It requires the new 5 km maps for both dates and both earlier files:

- `Map_of_Fragmentation_Metrics_Update2.zip` (leave compressed)
- `frag_df_Full_glad_extent_5m_update_keyVariables.rds` (full precision)

The script checks file identities and uses the archived raster masks with
the full-precision values. It retains locations with earlier cover ≥30% in
2000, without reapplying that threshold in 2020. For change, the grouping
variable is the larger absolute endpoint cover gap in percentage points.
The full table requires several GB of RAM. If only the earlier TIFF archive
is available, use the supplied aggregate inputs to reproduce Figure 4;
those TIFFs alone do not supply all the needed cover data.

## 3. Recalculate from native GLCLU V2

The portable workflow combines the measurement kernels and scoring rules
without relying on intermediate versions of the release. It is a scientific
reproduction, not a byte-for-byte archive builder. Test the C++ calculations
against all 135 bundled windows before starting a large run:

```sh
Rscript tests/native.R
```

Place an original 40,000 × 40,000, single-band tile at
`data/native/2000/00N_000E.tif`. A small end-to-end example is:

```sh
Rscript R/measure.R 2000 00N_000E 40
Rscript R/export_v5.R 2000 40 00N_000E
Rscript tests/compare_tile.R 2000 40 00N_000E
```

Only the final check requires the released 40 km maps. Replace 40 by 1 to
test the fine-grid calculation. The first two commands write a sparse table
under `output/tiles/` and 14 regional TIFFs under `output/regional/`.
Use a fresh FRAG_OUT to repeat a completed export.

**Geometry.** Codes 27–48 and 127–148 inclusive are forest. Boundaries
snap to the nearest native cell edge. Patches use eight neighbours; core
cells require all four side neighbours to be forest. Window edges do not
contribute to edge density. At 1 km the calculation uses mean cell areas
over the window (MPA) or its interior (TCA), and ellipsoidal distances.
At 5–40 km it sums row-specific cell areas and uses local WGS84 scales for
distances. TCA and MPA are stored in km², ED in m/ha and ENN in metres.
The output grid is EPSG:4326, 180° W to 180° E and 60° S to 80° N, at
nominal scale divided by 120 degrees per cell. These are not equal-area grids.

**Full run.** Each `Rscript R/batch.R ID` handles one year and one tile,
at all five scales. Assign IDs 1–1400 exactly once (e.g. a job array).
Each group of 280 follows `reference/tiles.txt` for one date in chronological
order. This is a large computation; plan for the native rasters, uncompressed
intermediate tables, scratch storage and final maps. Do not run exports
while workers are writing. After all tiles are present, run
`Rscript R/export_v5.R YEAR SCALE` once per year and scale, omitting the
tile argument. Missing tiles stop the export; an empty table denotes a
processed tile with no forest. Global files go to `output/maps/YEAR/SCALEkm/`.
The 13 numeric layers use Float64 with NoData −9999. Support uses UInt8
with NoData 255. Compression may differ from the distributed archive.

**Scoring.** Export uses the exact archived limits in
`reference/V5_scoring_limits.rds`. The optional command
`Rscript R/fit_v5.R SCALE` independently estimates limits from all five
years. It samples up to five million finite window-years per metric without
replacement, computes type-7 quartiles and uses the observed minimum and
maximum inside the 1.5-IQR fences across all records. Single-patch ENN zeros
are included. Different historical sampling orders can yield slightly
different fitted limits. The refit is written to `output/refit/` and never
replaces the reference used for export.
