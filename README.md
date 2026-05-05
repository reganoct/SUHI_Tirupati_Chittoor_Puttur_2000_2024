# SUHI Dynamics: Tirupati–Chittoor–Puttur Corridor (2000–2024)

**Manuscript Title:** Multi-Decade Surface Urban Heat Island Dynamics in a Semi-Arid Secondary City Corridor: A Landsat Time-Series Analysis of Tirupati, Chittoor, and Puttur, Andhra Pradesh, India (2000–2024)  
**Target Journal:** *ISPRS Journal of Photogrammetry and Remote Sensing*  
**Code License:** MIT  
**Data License:** CC BY 4.0  
**Manuscript Status:** In preparation / Submitted

---

## 1. Project Overview

This repository contains the complete computational workflow, source scripts, and supporting data for a 24-year analysis of surface urban heat island (SUHI) dynamics across three secondary cities in semi-arid Andhra Pradesh, India. The analysis integrates Landsat Collection 2 Level-2 imagery (2000–2024), Google Earth Engine (GEE) for image processing and time-series assembly, Python for non-parametric trend analysis, and QGIS 3.40.13 for spatial export and figure generation.

The core methodology implements a PCA-weighted Urban Thermal Stress Index (UTSI) combining LST, NDVI, NDBI, and NDWI to dampen interannual climatic noise and quantify persistent built-up surface accumulation. All spatial operations use EPSG:32644 (WGS 84 / UTM zone 44N) at 30 m native Landsat resolution.

---

## 2. Repository Structure

```
SUHI_Tirupati_Chittoor_Puttur_2000_2024/
├── README.md
├── LICENSE
├── .gitignore
├── manuscripts/
│   └── SUHI_Manuscript_ISPRS_Final.docx
├── scripts/
│   ├── gee/                          # 12 final Google Earth Engine JavaScript files
│   ├── python_qgis/                  # Mann-Kendall, zonal statistics, layout export
│   └── archive/                      # 6 legacy/experimental scripts (not used in final analysis)
├── data/
│   ├── csv/                          # Master pixel dataset, trend results, validation, area stats
│   └── figures/                      # Manuscript figures (300 DPI PNG)
├── qgis/
│   └── SUHI_Analysis_Final.qgz
└── supplementary/                    # Sensitivity tables, band mappings, method notes
```

---

## 3. Computational Environment

| Component | Version / Specification | Purpose |
|-----------|------------------------|---------|
| Google Earth Engine | JavaScript API (Code Editor) | Image compositing, index computation, spatial export |
| Python | 3.10+ | Mann-Kendall trend test, Sen's slope, statistical validation |
| PyQGIS | 3.40.13 | Spatial statistics aggregation, print layout generation |
| Landsat Collection | Collection 2 Level-2 | Surface reflectance & LST (L5/L7: 2000–2012; L8/L9: 2013–2024) |
| MODIS Product | MOD11A1 v6.1 | LST validation reference (QC-masked daytime composites) |
| Sentinel-2 Product | S2_SR_HARMONIZED | NDVI cross-sensor consistency check |
| CRS | EPSG:32644 (UTM Zone 44N) | Metric area/distance calculations |
| Cloud Threshold | ≤20% scene-level (≤30% relaxed for Chittoor validation) | Seasonal composite filtering |

---

## 4. Execution Workflow

Execute scripts in the order listed. Each step produces outputs required for subsequent steps. All GEE scripts export to the `Surface_UHI` folder in Google Drive.

### 4.1 Data Extraction (Scripts 01–06)
Extract pixel-level time-series for each city and sensor era. Each script:
- Filters Landsat C2L2 scenes to April–June seasonal window
- Applies cloud cover threshold ≤20% (relaxed to ≤50% for L5/L7 era)
- Computes median composites, derives LST, NDVI, NDBI, NDWI
- Samples 3,000 random pixels per city-year (seed=42)
- Exports CSV to Google Drive

**Execution order:** Run Tirupati → Chittoor → Puttur for L5/L7, then repeat for L8/L9.

### 4.2 Quality Control Diagnostic (Script 07)
Validates data quality prior to composite generation:
- Reports scene count per city (minimum threshold: ≥2)
- Computes valid pixel count (LST range 20–60°C)
- Calculates LST–NDVI and LST–NDBI Pearson correlations
- Estimates OLS regression coefficient β (dLST/dNDVI)
- Applies elevation mask (<300 m SRTM) for Tirupati to exclude Eastern Ghats foothill gradient

**Confirmed β values (hardcoded in subsequent scripts):** Tirupati: −10.69; Chittoor: −11.39; Puttur: −9.34 °C per NDVI unit.

### 4.3 UTSI and Cooling Potential Generation (Script 08)
Produces six GeoTIFF outputs per city:
1. `LST_Current_[City].tif`
2. `UTSI_Current_[City].tif`
3. `UTSI_Baseline_[City].tif` (2013–2022 sensor-consistent)
4. `UTSI_Change_[City].tif`
5. `SCEI_[City].tif` (Spatial Cooling Efficiency Index)
6. `LST_Cooling_[City].tif` (+20% NDVI scenario)

**UTSI formulation:** `UTSI = 0.152·LST_norm + 0.273·NDBI_norm − 0.299·NDVI_norm + 0.276·NDWI_norm`  
Min-max normalisation applied globally across all cities and years (2000–2024).

### 4.4 Visual Quality Control (Script 09)
Interactive verification of Script 08 outputs within GEE Code Editor. No file exports. Confirms spatial patterns and diagnostic statistics match expected values before proceeding to manuscript figure generation.

### 4.5 Sensor-Consistent Change Detection (Script 10)
Quantifies land cover transformation within the Landsat 8/9 era (2013–2016 baseline vs. 2024 current):
- Computes NDVI and NDBI change maps (Δ = current − baseline)
- Reports fraction of ROI exhibiting vegetation decline (NDVI < 0) and built-up expansion (NDBI > 0)
- Exports baseline and change rasters

**Rationale:** Confining analysis to a single sensor family eliminates SWIR1 inter-calibration offsets that confound cross-sensor NDBI trend interpretation.

### 4.6 Satellite Validation (Script 11)
Validates Landsat-derived LST against MODIS MOD11A1 v6.1 and assesses NDVI cross-sensor consistency with Sentinel-2:
- Applies MODIS QC bit masking (bits 0–1 = 00) to exclude cloud-contaminated pixels
- Degrades Landsat 30 m LST to MODIS ~1 km grid using `reduceResolution()` (mean aggregator)
- Computes Pearson R, RMSE, MAE, and systematic bias
- Computes Pearson R for Landsat vs. Sentinel-2 NDVI at 30 m resolution

**Benchmark targets:** R > 0.85, RMSE < 3.5°C, MAE < 2.5°C.

### 4.7 Study Area Map Generation (Script 12)
Generates the manuscript Figure 1 overview:
- Creates true-colour Landsat 9 background composite (2023–2024 median)
- Overlays ROI boundaries for all three cities
- Includes SRTM elevation context for Eastern Ghats foothills
- Exports to GeoTIFF at 30 m resolution, EPSG:32644

### 4.8 Statistical Analysis (Python Scripts)
Python scripts in `scripts/python_qgis/` perform:
- Mann-Kendall non-parametric trend test with Sen's slope estimation (`pymannkendall` v1.4.3)
- Zonal statistics aggregation for annual mean computation
- Validation statistics compilation for Table 5
- Figure export automation via PyQGIS (300 DPI, cropped to content)

---

## 5. Data Products and Manuscript Cross-References

| File | Format | Contents | Manuscript Reference |
|------|--------|----------|---------------------|
| `SUHI_Master_24yr_2000_2024.csv` | CSV | 214,159 pixel-level observations across three cities, 24 years | Methods §3.1; Table 1 |
| `Mann_Kendall_Results_AllCities.csv` | CSV | τ, p-value, Sen's slope for LST, NDVI, NDBI, NDWI | Results §4.1; Table 2 |
| `Validation_Statistics_*.csv` | CSV | Pearson R, RMSE, MAE, Bias for Landsat vs. MODIS/S2 | Results §4.4; Table 5 |
| `UTSI_Area_Statistics_by_Category.csv` | CSV | Area (km²) and % per UTSI category per city | Results §4.2; Table S1 |
| `Figure_4_UTSI_2024.png` | PNG (300 DPI) | UTSI spatial distribution maps | Results §4.2; Figure 4 |
| `Figure_5_UTSI_Change_2024.png` | PNG (300 DPI) | UTSI change (2024 vs. baseline) | Results §4.2; Figure 5 |
| `Figure_6_SCEI_2024.png` | PNG (300 DPI) | Spatial Cooling Efficiency Index | Results §4.5; Figure 7 |
| `Figure_7_LST_Cooling_2024.png` | PNG (300 DPI) | LST cooling potential (+20% NDVI) | Results §4.5; Figure 8 |
| `Figure_8_ThermalPriority_2024.png` | PNG (300 DPI) | Integrated thermal priority composite | Results §4.5; Figure 8 |
| `SUHI_Analysis_Final.qgz` | QGIS Project | Styled layers, print layouts, legend specifications | Methods §3.7; All figures |

---

## 6. Validation and Quality Control

- **MODIS Validation:** QC-masked daily composites (bits 0–1 = 00) prevent inclusion of cloud-contaminated or fill-value pixels that artificially suppress MODIS seasonal means.
- **Scale Mismatch:** Positive bias (+2.362 to +4.094°C) is physically expected when comparing 30 m Landsat pixels (preserving sub-kilometre thermal heterogeneity) against ~1 km MODIS pixels (aggregating mixed land-cover types).
- **Cross-Sensor Consistency:** Sentinel-2 NDVI cross-check (R = 0.862 for Tirupati/Puttur) confirms spectral index alignment between optical sensors. Chittoor marginal R (0.837) is attributable to sparse seasonal acquisitions (n = 5).
- **Temporal Robustness:** Sensor-consistent change detection (Script 10) excludes L5/L7–L8/L9 transition years to avoid SWIR1 calibration artefacts in NDBI computation.

---

## 7. Limitations and Methodological Notes

1. **Temporal coverage:** Year 2000 exhibits anomalously high LST due to sparse Landsat 5 scene availability (n=2 for Tirupati). Sensitivity analysis excluding 2000 is reported in Supplementary Table S1.
2. **Elevation masking:** Tirupati regression analyses exclude pixels >300 m elevation to isolate urban thermal response from Eastern Ghats foothill gradient effects.
3. **Spatial resolution:** MODIS validation metrics reflect structural limitations of comparing 30 m Landsat with ~1 km MODIS pixels. This is a systematic constraint, not a calibration error.
4. **Sensor consistency:** Full 24-year NDBI trend analysis is confounded by SWIR1 inter-calibration offsets; sensor-consistent change detection (Script 10) is reported for robust interpretation.
5. **No raw rasters committed:** GeoTIFFs and shapefiles are excluded via `.gitignore` per GitHub's 100 MB/file limit. Use the GEE export tasks or request archived raster bundles from the corresponding author.

---

## 8. Citation

When using this repository, scripts, or derived data, please cite:

```bibtex
@article{suhi_tirupati_chittoor_puttur_2026,
  title={Multi-Decade Surface Urban Heat Island Dynamics in a Semi-Arid Secondary City Corridor: A Landsat Time-Series Analysis of Tirupati, Chittoor, and Puttur, Andhra Pradesh, India (2000–2024)},
  author={Regan D},
  journal={ISPRS Journal of Photogrammetry and Remote Sensing},
  year={2026},
  doi={[Pending]},
  url={https://github.com/reganoct/SUHI_Tirupati_Chittoor_Puttur_2000_2024}
}
```

---

## 9. Contact and Support

For methodological questions, data access requests, or reproduction issues, contact the corresponding author at [email]. Issues related to code execution may be reported via the GitHub Issues tab upon public release.

*Repository last updated:* [Date]  
*Manuscript submission status:* In preparation  
*Data availability:* Upon reasonable request pending journal acceptance
