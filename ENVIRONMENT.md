# Software environment

Versions used to verify the packaged workflow on Windows (64-bit). These are
the versions tested, not strict minimum requirements. No script installs
software, contacts a service or changes the working library.

| Component | Version |
| --- | --- |
| R, grid | 4.3.3 |
| ragg | 1.3.0 |
| svglite | 2.1.3 |
| terra | 1.7-71 |
| geosphere | 1.5-18 |
| sf | 1.0-17 |
| data.table | 1.17.0 |
| Rcpp | 1.1.2 |
| fst | 0.9.8 |
| GDAL, PROJ, GEOS (terra) | 3.8.2, 9.3.1, 3.11.2 |
| Native compiler | GCC 12.3, Rtools43 |

Figures use Arial and Cairo. Substitution of fonts or a different graphics
library may change the appearance of exported files. Reading the compact
GeoTIFFs requires GDAL with ZSTD support. For native 1 km calculations, the
compiler needs PROJ's geodesic.h and the geodesic functions. On Linux, make
sure the PROJ development headers are on the compiler path and libproj can be
linked with -lproj. On Windows use Rtools matching your R version; see
R/measure.R for the tested static-library settings. Set RTOOLS_HOME for a
non-default Rtools installation.

To record the environment used for a new run, use sessionInfo() after
loading the relevant packages and terra::gdal(lib = "all") for the linked
geospatial libraries.
