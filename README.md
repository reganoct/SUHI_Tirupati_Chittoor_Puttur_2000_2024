# Surface thermal dynamics in the Tirupati–Chittoor–Puttur corridor, 2000–2024

Code and derived data for:

> Regan D, S. Vishnu Priyan, K. Gunasekaran and B. Saroja. *Surface Thermal Dynamics across a Semi-Arid Secondary-City Corridor in South India: A 24-Year Multi-Index Landsat Analysis with Sensor-Era Trend Assessment.* Submitted to Remote Sensing Applications: Society and Environment.

The study uses April–June Landsat Collection 2 Level-2 composites for three regions of about 101 km² each, around Tirupati, Chittoor and Puttur in Andhra Pradesh, India. From these we compute land surface temperature (LST), NDVI, NDBI and MNDWI for every year from 2000 to 2024, test their trends with Mann–Kendall, and build a PCA-weighted Urban Thermal Stress Index (UTSI) for 2024 and for the change since the 2013–2022 baseline. Landsat LST is validated against MODIS MOD11A1 for April–June 2024.

## Layout

```
scripts/
  gee/        Google Earth Engine (JavaScript), in pipeline order
    01_data_extraction/     per-pixel samples for the master table
    02_quality_checks/      valid-pixel fractions and anomalous city-years
    03_sensor_overlap/      Landsat 7 / Landsat 8 overlap comparison
    04_utsi_and_cooling/    UTSI, LST–NDVI regression, cooling scenario
    05_change_analysis/     NDVI/NDBI change, terrain strata, Puttur zones
    06_validation/          Landsat LST against MODIS
    07_figure_exports/      rasters for Figure 1 and Figure S3
  python/     trend tests, PCA and sensitivity analyses (01–12)
    figures/  Figures 2, 3, S2 and S4
  pyqgis/     map figures (1, 4, 5, 6, 7, S3, S5)
data/
  master/       the master table (one row per sampled pixel and year)
  results/      tables written by the Python scripts
  diagnostics/  per-scene and per-year checks written by the GEE scripts
  validation/   Landsat–MODIS statistics, one file per region
  shapefiles/   the three study-region boundaries
figures/        workflow diagram (Figure S1), draw.io source
```

Every script starts with a short header giving its purpose, inputs, outputs and the part of the paper it supports.

## Data

`data/master/SUHI_Master_24yr_2000_2024_MNDWI_SCALED.csv` holds 209,771 rows: one row per sampled pixel per year, with LST (°C), NDVI, NDBI, MNDWI, region, number of scenes in the composite, sensor era and year. It is built by `scripts/python/01_build_master_table.py` from the six extraction exports in `scripts/gee/01_data_extraction`.

```
SHA-256  a7f919dbb2e1908fa2723c793f922fb90c3f55e138d5b5b262102c0c3d7d5762
```

`scripts/python/02_verify_master_table.py` checks a copy against this checksum and row count.

Two things to know when reading it:

- The column named `NDWI` holds **MNDWI** (Xu, 2006), computed from the green and SWIR1 bands. The name was kept so that the exported files and the scripts stay consistent.
- Surface reflectance is scaled (DN × 0.0000275 − 0.2) before any index is computed. LST is ST × 0.00341802 + 149 − 273.15, and pixels outside 20–60 °C are masked.

Tirupati has no 2013 rows: the April–June 2013 composite has no pixels inside the 20–60 °C range (see `scripts/gee/02_quality_checks/02a`). The Tirupati series therefore has 24 years and the other two have 25.

The GeoTIFF outputs used for the maps (land cover, UTSI, NDVI/NDBI change, cooling, true colour) are archived separately on Zenodo: [doi:10.5281/zenodo.24398106](https://doi.org/10.5281/zenodo.24398106). Version 1.0.0 of this repository is archived at [doi:10.5281/zenodo.24397781](https://doi.org/10.5281/zenodo.24397781). All input imagery comes from public archives through Earth Engine:

| Data | Earth Engine collection |
|---|---|
| Landsat 5, 7, 8, 9 Collection 2 Level-2 | `LANDSAT/LT05/C02/T1_L2`, `LE07`, `LC08`, `LC09` |
| MODIS land surface temperature, v6.1 | `MODIS/061/MOD11A1` |
| Sentinel-2 surface reflectance | `COPERNICUS/S2_SR_HARMONIZED` |
| SRTM elevation | `USGS/SRTMGL1_003` |
| ESA WorldCover v200 (2021) | `ESA/WorldCover/v200` |

Figure 1 also needs national and state boundary shapefiles for India. These are not included; use a boundary set that follows the Survey of India depiction.

## Running the analysis

**Earth Engine.** Open each script in the [Code Editor](https://code.earthengine.google.com), set the region in the CONFIG block where there is one, and run. Exports go to the Google Drive folder `SUHI_outputs`. Several scripts print check values next to the published numbers; compare these before starting an export task.

**Python.** The scripts were run in Google Colab with Drive mounted, reading from and writing to `MyDrive/SUHI_outputs`. To run them elsewhere, change the `FOLDER` (or `MASTER` / `OUT`) path near the top of each script. Scripts 04, 08, 09, 11 and 12 and the Figure 2 and 3 scripts first recompute published values (Table 3 or the PCA weights) and stop if these do not match.

**QGIS.** The map scripts were run in QGIS 3.40 (Plugins > Python Console > Show Editor > open the file > Run). They read GeoTIFFs from `~/SUHI_outputs/GeoTiffs`, except Figure 1, which reads the `Fig1_LULC_*` rasters and the boundary shapefiles (`data/shapefiles` and the India boundary files) from `~/SUHI_outputs`. Change `BASE` (or `BASE_DIR`) in the CONFIG block if your folder is elsewhere.

A full rerun goes in this order:

1. `gee/01_data_extraction` 01a–01f, then `python/01` and `02` (master table)
2. `python/03` and `04` (PCA weights and fixed normalisation ranges)
3. `gee/04_utsi_and_cooling` and `gee/05_change_analysis`
4. `python/05`–`12` (trend tests and sensitivity analyses)
5. `gee/02`, `03`, `06` and `07` (checks, validation, figure rasters)
6. `python/figures` and `pyqgis` (figures)

The fixed normalisation ranges written into `gee/04d` are the ones produced by `python/04`. Apart from that, steps 3–6 can run in any order.

## Where each result comes from

| Paper | Script(s) | Output |
|---|---|---|
| Table 1, 2, S2, S3 | descriptive; region bounds are in every script | – |
| Table 3 | `python/06`, footnote `python/07` | `results/Mann_Kendall_Results_AllCities_MNDWI_SCALED.csv` |
| Table 4 | `python/09`, `python/10` | `results/within_era_mann_kendall.csv` |
| Table 5 | `gee/04d` | console |
| Table 6 | `gee/05a` | console |
| Table 7 | `gee/06a` | `validation/Validation_Statistics_<Region>_2024.csv` |
| Table 8 | `gee/04a`, standard errors `gee/04b` | console |
| Section 3.3 (weights, ranges) | `python/03`, `04`, `05` | `results/UTSI_PCA_Weights_MNDWI_SCALED.csv`, `results/fixed_normalisation_ranges.csv` |
| Section 4.1 (sensor era) | `gee/03a`–`03c`, `python/11` | console, `results/segmented_regression.csv` |
| Table S1 | `python/06` | `results/Sensitivity_MK_No2000_MNDWI_SCALED.csv` |
| Table S4 | `gee/02e` | `diagnostics/Diag_AllYears_LST_Decomposition.csv` |
| Table S5 | `python/12` | `results/sensitivity_exclusions.csv` |
| Table S6 | `python/08` | `results/autocorrelation_hamed_rao.csv` |
| Table S7 | `gee/04d`, `python/04` | console, `results/utsi_variant_weights.csv` |
| Tables S8a, S8b | `gee/05c` | console |
| Table S9 | `gee/05d`, note `gee/05e` | console |
| Figure 1 | `gee/07a`, `pyqgis/fig1_study_area.py` | |
| Figure 2 | `python/figures/fig2_lst_timeseries.py` | |
| Figure 3 | `python/figures/fig3_ndvi_ndbi_panels.py` | |
| Figures 4, 5 | `gee/04d`, `pyqgis/fig4_utsi_2024.py`, `pyqgis/fig5_utsi_change.py` | |
| Figure 6 | `gee/05b`, `pyqgis/fig6_ndvi_ndbi_change.py` | |
| Figure 7 | `gee/04a`, `pyqgis/fig7_cooling.py` | |
| Figure S1 | `figures/FigS1_Analytical_Workflow.drawio` | |
| Figure S2 | `python/figures/figS2_correlation_pca.py` | |
| Figure S3 | `gee/07b`, `pyqgis/figS3_ndvi_ndbi_2024.py` | |
| Figure S4 | `gee/05e`, `python/figures/figS4_puttur_ring_zones.py` | |
| Figure S5 | `gee/05f`, `pyqgis/figS5_puttur_true_colour.py` | |

The remaining `gee/02` scripts (2013 QA checks, the year-2000 composites, Chittoor 2018, the compositing window) support statements in Sections 3.1 and 4.1 and the notes to Table S4; their outputs are in `data/diagnostics` or the console.

## Requirements

- Google Earth Engine account (Code Editor)
- Python 3 with the packages in `requirements.txt`; the scripts were run in Google Colab
- QGIS 3.40 for the map figures

## Licence

Code: MIT (see `LICENSE`). Data in `data/`: CC BY 4.0 (see `data/LICENSE`). Landsat, MODIS and SRTM data are courtesy of USGS and NASA; ESA WorldCover: © ESA WorldCover project 2021 / Contains modified Copernicus Sentinel data (2021) processed by ESA WorldCover consortium (CC BY 4.0).

## Citation

Please cite the paper above. Citation details for this code and data are in `CITATION.cff`.

Questions about the code can be raised through the issue tracker.
