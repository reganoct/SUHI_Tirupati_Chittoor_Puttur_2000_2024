# Changelog

## 1.0.0 (2026-11-20)

This version replaces the code and data of the first public version (June 2026). The earlier files remain available in the git history.

- Spectral indices (NDVI, NDBI, MNDWI) are now computed from scaled surface reflectance (DN × 0.0000275 − 0.2). The earlier scripts used raw digital numbers, which shifted the index values and the PCA weights of the UTSI. LST was not affected.
- The UTSI is normalised with fixed corridor-wide ranges from the pooled Landsat 8/9 sample, so that values can be compared between regions and dates. The earlier version used per-composite minimum and maximum.
- The master table was rebuilt on scaled reflectance (209,771 rows) and all trend tests, PCA weights and maps were recomputed from it.
- Added the Landsat 7 / Landsat 8 overlap comparison, within-era trend tests, segmented regression, autocorrelation screening and the exclusion sensitivity analyses.
- Added the per-year valid-pixel diagnostics and the checks of the anomalous city-years (2000, Puttur 2005, 2013, Chittoor 2018).
- The repository is now organised by pipeline step, every script has a standard header, and a table in the README maps each table and figure of the paper to its script.
