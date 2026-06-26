# SUHI Dynamics: Tirupati–Chittoor–Puttur Corridor (2000–2024)

**Manuscript Title:** Surface Urban Heat Island Dynamics across a Semi-Arid Secondary City Corridor in South India: A 24-Year Multi-Index Landsat Analysis of Tirupati, Chittoor, and Puttur, Andhra Pradesh (2000–2024)
**Target Journal:** *ISPRS Journal of Photogrammetry and Remote Sensing*
**Code License:** MIT
**Data License:** CC BY 4.0
**Manuscript Status:** In preparation

---

## 1. Project Overview

This repository contains the complete computational workflow, source scripts, and supporting data for a 24-year analysis of surface urban heat island (SUHI) dynamics across three secondary cities in semi-arid Andhra Pradesh, India. The analysis integrates Landsat Collection 2 Level-2 imagery (2000–2024), Google Earth Engine (GEE) for image processing and time-series assembly, Python for non-parametric trend analysis, and QGIS 3.40.13 for spatial export and figure generation.

The core methodology implements a PCA-weighted Urban Thermal Stress Index (UTSI) combining LST, NDVI, NDBI, and MNDWI to dampen interannual climatic noise and quantify persistent built-up surface accumulation. All spatial operations use EPSG:32644 (WGS 84 / UTM zone 44N) at 30 m native Landsat resolution.

> **Note on MNDWI:** Two earlier formulations were tested and rejected before arriving at the current index. The first, McFeeters' (1996) open-water NDWI — (Green − NIR)/(Green + NIR) — is designed for open-water detection and is inappropriate in this semi-arid urban setting. The second, Gao's (1996) vegetation-moisture NDWI, was found to be mathematically equivalent to −NDBI, making it redundant in a composite that already includes NDBI. All scripts and data in this repository now use the Modified Normalised Difference Water Index (MNDWI) of Xu (2006): (Green − SWIR1)/(Green + SWIR1). See `CHANGELOG.md` for full documentation of this correction and all other changes.

---

## 2. Repository Structure

```
SUHI_Tirupati_Chittoor_Puttur_2000_2024/
├── README.md
├── CHANGELOG.md                          # Full record of all corrections and updates
├── LICENSE
├── .gitignore
├── manuscripts/
│   └── SUHI_Manuscript_ISPRS_Final.docx
├── scripts/
│   ├── gee/                              # 13 Google Earth Engine JavaScript files
│   ├── python_qgis/                      # Merge, PCA, Mann-Kendall, layout export
│   └── archive/                          # Legacy/experimental scripts (not used in final analysis)
├── data/
│   ├── csv/                              # Master pixel dataset, trend results, validation, area stats
│   └── figures/                          # Manuscript figures (300 DPI PNG)
├── qgis/
│   └── SUHI_Analysis_Final.qgz
└── supplementary/                        # Sensitivity tables, band mappings, method notes
```

---

## 3. Computational Environment

| Component | Version / Specification | Purpose |
|-----------|------------------------|---------|
| Google Earth Engine | JavaScript API (Code Editor) | Image compositing, index computation, spatial export |
| Python | 3.10+ | Merge, PCA, Mann-Kendall trend test, Sen's slope |
| PyQGIS | 3.40.13 | Spatial statistics aggregation, print layout generation |
| Landsat Collection | Collection 2 Level-2 | Surface reflectance & LST (L5/L7: 2000–2012; L8/L9: 2013–2024) |
| MODIS Product | MOD11A1 v6.1 | LST validation reference (QC-masked daytime composites) |
| Sentinel-2 Product | S2_SR_HARMONIZED | NDVI cross-sensor consistency check |
| CRS | EPSG:32644 (UTM Zone 44N) | Metric area/distance calculations |
| Cloud Threshold | ≤20% scene-level | Seasonal composite filtering |

---

## 4. Spectral Indices

All spectral indices are computed from **raw unscaled Landsat Collection 2 Level-2 digital numbers**. The C2L2 optical scale factor (SR = DN × 0.0000275 − 0.2) introduces a negative offset that distorts normalised difference ratios in low-reflectance pixels; raw DN gives the correct index value because scale factors cancel algebraically inside the normalised difference operation.

| Index | Formula | Reference | Bands L5/L7 | Bands L8/L9 |
|-------|---------|-----------|-------------|-------------|
| LST | ST_B × 0.00341802 + 149 − 273.15 | USGS C2L2 | ST_B6 | ST_B10 |
| NDVI | (NIR − Red) / (NIR + Red) | Tucker (1979) | B4/B3 | B5/B4 |
| NDBI | (SWIR1 − NIR) / (SWIR1 + NIR) | Zha et al. (2003) | B5/B4 | B6/B5 |
| MNDWI | (Green − SWIR1) / (Green + SWIR1) | **Xu (2006)** | **B2/B5** | **B3/B6** |

---

## 5. UTSI — Urban Thermal Stress Index

**Formula:**

```
UTSI = 0.303·LST_norm + 0.322·NDBI_norm − 0.241·NDVI_norm − 0.135·MNDWI_norm
```

where `_norm` denotes min-max normalisation to [0, 1] within each study region.

**PCA weight derivation:**
Weights are derived from the loadings of the first principal component of a PCA performed on a pooled stratified random sample of 100,679 pixels drawn from all Landsat 8/9 composites across 2013–2024 (three cities × 12 years). PC1 explains 59.8% of variance (city range: 59.6–62.0%). Script: `scripts/python_qgis/03_Pooled_PCA_MNDWI.ipynb`.

| Component | Weight | Physical role |
|-----------|--------|---------------|
| LST | 0.303 | Direct thermal source |
| NDBI | 0.322 | Impervious surface fraction |
| NDVI | 0.241 | Vegetation cooling capacity |
| MNDWI | 0.135 | Surface moisture status |

> **Previous weights (do not use):** w_LST=0.152, w_NDBI=0.273, w_NDVI=0.299, w_NDWI=0.276. These were derived from a single-year 2024 sample and used the incorrect McFeeters NDWI formulation. See `CHANGELOG.md`.

---

## 6. Master Dataset

**File:** `data/csv/SUHI_Master_24yr_2000_2024_MNDWI.csv`
**Rows:** 209,807
**Columns:** city, year, sensorGen, LST, NDVI, NDBI, NDWI (MNDWI Xu 2006), sceneCount
**Null values:** 0

| City | L5/L7 rows | L8/L9 rows | Total | Notes |
|------|-----------|-----------|-------|-------|
| Tirupati | 36,226 | 33,000 | 69,226 | 2013 excluded — early L8 thermal calibration anomaly |
| Chittoor | 36,134 | 34,222 | 70,356 | Full 25-year record |
| Puttur | 36,768 | 33,457 | 70,225 | Full 25-year record |

**Tirupati 2013 exclusion:** April–June 2013 Landsat 8 thermal data for the Tirupati ROI return a raw LST mean of −7.7°C and maximum of +17.9°C, attributable to early sensor calibration instability in the first operational season. All pixels fall outside the valid LST range (20–60°C). The Tirupati trend analysis therefore covers n = 24 years (2000–2012, 2014–2024). See `scripts/archive/13_Tirupati2013_Recovery.js` for the diagnostic verification.

---

## 7. Execution Workflow

Execute scripts in the order listed. Each step produces outputs required for subsequent steps. All GEE scripts export to the `Surface_UHI` folder in Google Drive.

### 7.1 Data Extraction (Scripts 01–06)
Extract pixel-level time-series for each city and sensor era. Each script:
- Filters Landsat C2L2 scenes to April–June seasonal window
- Applies cloud cover threshold ≤20%
- Computes median composites, derives LST, NDVI, NDBI, MNDWI from raw bands
- Samples 3,000 random pixels per city-year (seed=42, server-side map)
- Exports CSV to Google Drive

**Execution order:** Run Tirupati → Chittoor → Puttur for L5/L7 (scripts 01–03), then repeat for L8/L9 (scripts 04–06).

### 7.2 CSV Merge (Python — 00_MergeCSVs_MNDWI.ipynb)
Combines 6 city-era CSVs into the master pixel dataset. Validates MNDWI independence from NDBI and confirms 2024 LST means match GEE console output.

### 7.3 Quality Control Diagnostic (Script 07)
Validates data quality prior to composite generation:
- Reports scene count per city (minimum threshold: ≥2)
- Computes valid pixel count (LST range 20–60°C)
- Calculates LST–NDVI and LST–NDBI Pearson correlations
- Estimates OLS regression coefficient β (dLST/dNDVI)
- Applies elevation mask (<300 m SRTM) for Tirupati

**Confirmed β values (hardcoded in Script 08):** Tirupati: −10.69; Chittoor: −11.39; Puttur: −9.34 °C per NDVI unit.

### 7.4 Pooled PCA Weight Derivation (Python — 03_Pooled_PCA_MNDWI.ipynb)
Derives final UTSI weights from a pooled 100,679-pixel L8/L9 sample (2013–2024). Run before Script 08 to obtain confirmed weights. Output saved to `UTSI_PCA_Weights_MNDWI.csv`.

### 7.5 UTSI and Cooling Potential Generation (Script 08)
Produces five GeoTIFF outputs per city:
1. `LST_Current_[City].tif`
2. `UTSI_Current_[City].tif`
3. `UTSI_Baseline_[City].tif` (2013–2022 sensor-consistent)
4. `UTSI_Change_[City].tif`
5. `LST_Cooling_[City].tif` (+20% NDVI scenario)

Uses confirmed PCA weights and MNDWI formula throughout.

### 7.6 Visual Quality Control (Script 09)
Interactive verification of Script 08 outputs within GEE Code Editor. No file exports.

### 7.7 Sensor-Consistent Change Detection (Script 10)
Quantifies land cover transformation within the Landsat 8/9 era (2013–2016 baseline vs. 2024 current). Confining analysis to a single sensor family eliminates SWIR1 inter-calibration offsets that confound cross-sensor NDBI trend interpretation.

### 7.8 Satellite Validation (Script 11)
Validates Landsat-derived LST against MODIS MOD11A1 v6.1 and assesses NDVI cross-sensor consistency with Sentinel-2. Applies MODIS QC bit masking (bits 0–1 = 00). Degrades Landsat to MODIS ~1 km grid using `reduceResolution()`.

**Benchmark targets:** R > 0.85, RMSE < 3.5°C, MAE < 2.5°C (after Tiwari et al., 2025).

### 7.9 Study Area Map (Script 12)
Generates manuscript Figure 1. True-colour Landsat 9 background composite with ROI boundaries.

### 7.10 Tirupati 2013 Diagnostic (Script 13 — archive/diagnostic)
Confirms the early Landsat 8 thermal calibration anomaly for Tirupati April–June 2013. No data exported. Retained for reproducibility.

### 7.11 Mann-Kendall Trend Analysis (Python — 08_MannKendall_Trends.ipynb)
Performs Mann-Kendall non-parametric trend testing on annual means:
- Ljung-Box autocorrelation test (lag-1) applied before each MK test
- Hamed-Rao MK correction applied where autocorrelation is significant (p < 0.05)
- Year-count check confirms Tirupati n=24; Chittoor and Puttur n=25
- Within-era MK and era-adjusted MK diagnose sensor-era LST step
- Produces Figure 2 (LST trends), Figure 3 (NDVI/NDBI trends), Supplementary Table S1

---

## 8. Mann-Kendall Results Summary

Autocorrelation tested using Ljung-Box (lag-1). Hamed-Rao applied for Chittoor NDVI (LB p=0.024) and Tirupati MNDWI (LB p=0.002).

| Variable | City | τ | p | Significant | Method | n |
|----------|------|---|---|-------------|--------|---|
| LST | Tirupati | −0.225 | 0.130 | No | Original | 24 |
| LST | Chittoor | −0.333 | 0.021 | Yes † | Original | 25 |
| LST | Puttur | −0.367 | 0.011 | Yes † | Original | 25 |
| NDVI | Tirupati | +0.333 | 0.024 | Yes | Original | 24 |
| NDVI | Chittoor | +0.380 | 0.008 | Yes | Hamed-Rao | 25 |
| NDVI | Puttur | +0.500 | 0.001 | Yes | Original | 25 |
| NDBI | Tirupati | −0.399 | 0.007 | Yes ‡ | Original | 24 |
| NDBI | Chittoor | −0.307 | 0.034 | Yes ‡ | Original | 25 |
| NDBI | Puttur | −0.547 | 0.001 | Yes ‡ | Original | 25 |
| MNDWI | Tirupati | +0.275 | 0.101 | No | Hamed-Rao | 24 |
| MNDWI | Chittoor | −0.113 | 0.441 | No | Original | 25 |
| MNDWI | Puttur | +0.167 | 0.253 | No | Original | 25 |

† Significant negative LST trend attributable to systematic sensor-era step (Chittoor: −3.69°C; Puttur: −3.42°C between L5/L7 and L8/L9 eras). Within-era MK returns no significant trend in either sub-period (all p > 0.12). This is a calibration/climate artefact, not genuine surface cooling.

‡ Full-series NDBI trend is likewise affected by the cross-sensor step; the unconfounded land-cover signal is given by Script 10's sensor-consistent change detection (Section 7.7), not this full-series test.

---

## 9. Data Products and Manuscript Cross-References

| File | Format | Contents | Manuscript Reference |
|------|--------|----------|---------------------|
| `SUHI_Master_24yr_2000_2024_MNDWI.csv` | CSV | 209,807 pixel-level observations | Methods §3.1; Table 1 |
| `Mann_Kendall_Results_AllCities_MNDWI.csv` | CSV | τ, p-value, Sen's slope for LST, NDVI, NDBI, MNDWI | Results §4.1; Table 3 |
| `UTSI_PCA_Weights_MNDWI.csv` | CSV | Confirmed PCA weights from pooled 12-year sample | Methods §3.3 |
| `Sensitivity_MK_No2000_MNDWI.csv` | CSV | MK results excluding year 2000 | Supplementary Table S1 |
| `Validation_Statistics_*.csv` | CSV | Pearson R, RMSE, MAE, Bias for Landsat vs. MODIS/S2 | Results §4.4; Table 6 |
| `LST_Trend_AllCities.png` | PNG (300 DPI) | Annual LST time series with Sen's slope | Results §4.1; Figure 2 |
| `NDVI_NDBI_Trend_AllCities.png` | PNG (300 DPI) | Annual NDVI and NDBI time series | Results §4.1; Figure 3 |
| `UTSI_Current_[City].tif` | GeoTIFF | UTSI spatial distribution 2024 | Results §4.2; Figure 4 |
| `UTSI_Change_[City].tif` | GeoTIFF | UTSI change vs. 2013–2022 baseline | Results §4.2; Figure 5 |
| `NDVI/NDBI_Change_[City].tif` | GeoTIFF | Sensor-consistent land cover change | Results §4.3; Figure 6 |
| `LST_Cooling_[City].tif` | GeoTIFF | LST cooling potential (+20% NDVI) | Results §4.5; Figure 7 |
| `SUHI_Analysis_Final.qgz` | QGIS Project | Styled layers, print layouts | Methods; All figures |

---

## 10. Validation and Quality Control

- **MODIS Validation:** QC-masked daily composites (bits 0–1 = 00) prevent inclusion of cloud-contaminated pixels. Positive bias (+2.4 to +4.1°C) is physically expected when comparing 30 m Landsat with ~1 km MODIS pixels.
- **Cross-Sensor Consistency:** Sentinel-2 NDVI cross-check (R = 0.862 Tirupati/Puttur; R = 0.837 Chittoor) confirms spectral index alignment. Chittoor marginal R attributable to sparse acquisitions (n = 5).
- **Sensor-Era Step:** A systematic LST step of −3.4 to −3.7°C between L5/L7 and L8/L9 eras was identified for Chittoor and Puttur. This produces a spurious significant negative MK trend in the full cross-sensor series. Within-era analysis confirms no significant trend in either sub-period. Full documentation in `CHANGELOG.md`.
- **Temporal Robustness:** Sensor-consistent change detection (Script 10) excludes cross-sensor transition years to avoid SWIR1 calibration artefacts in NDBI.
- **MNDWI Independence:** Confirmed empirically — MNDWI + NDBI sum = −0.19 to −0.21 (not zero). If sum were zero, the two indices would be redundant.

---

## 11. Limitations and Methodological Notes

1. **Tirupati 2013:** April–June 2013 Landsat 8 thermal data are unusable (raw LST mean = −7.7°C) due to early sensor calibration instability. Tirupati trend analysis covers n = 24 years. See `scripts/archive/13_Tirupati2013_Recovery.js`.
2. **Year 2000 anomaly:** Tirupati 2000 exhibits anomalously high LST (~54°C) due to sparse Landsat 5 scene availability. Sensitivity analysis excluding 2000 is reported in Supplementary Table S1.
3. **Elevation masking:** Tirupati regression analyses exclude pixels >300 m elevation to isolate urban thermal response from Eastern Ghats foothill gradient effects.
4. **Spatial resolution:** MODIS validation metrics reflect structural limitations of comparing 30 m Landsat with ~1 km MODIS pixels. This is a systematic constraint, not a calibration error.
5. **Sensor consistency:** Full 24-year NDBI trend analysis is confounded by SWIR1 inter-calibration offsets at the L7-to-L8 transition. Sensor-consistent change detection (Script 10) is reported for unconfounded interpretation.
6. **No raw rasters committed:** GeoTIFFs are excluded via `.gitignore` per GitHub's 100 MB/file limit. Use the GEE export tasks or request archived raster bundles from the corresponding author.

---

## 12. Citation

When using this repository, scripts, or derived data, please cite:

```bibtex
@article{suhi_tirupati_chittoor_puttur_2026,
  title={Surface Urban Heat Island Dynamics across a Semi-Arid Secondary City Corridor in South India: A 24-Year Multi-Index Landsat Analysis of Tirupati, Chittoor, and Puttur, Andhra Pradesh (2000--2024)},
  author={Regan D},
  journal={ISPRS Journal of Photogrammetry and Remote Sensing},
  year={2026},
  doi={[Pending]},
  url={https://github.com/reganoct/SUHI_Tirupati_Chittoor_Puttur_2000_2024}
}
```

---

## 13. Contact and Support

For methodological questions, data access requests, or reproduction issues, contact the corresponding author at reganoct@gmail.com. Issues related to code execution may be reported via the GitHub Issues tab upon public release.

*Repository last updated:* June 2026
*Manuscript submission status:* In preparation
*Data availability:* Upon reasonable request pending journal acceptance
