# CHANGELOG

All substantive changes to scripts, data, and analysis are recorded here.
Format: date — category — description — files affected.

---

## 2025-06-13 — Major Correction Cascade (MNDWI + Raw Bands + PCA + MK)

### Problem 1 — NDWI Formula (Critical)
**Previous:** McFeeters (1996) NDWI = (Green − NIR)/(Green + NIR)
Used to detect open water bodies. In this semi-arid pre-monsoon
landscape it tracked impervious and bare soil surfaces rather than
moisture, returning corridor mean ≈ −0.43. Spatial correlation with
Gao (1996) NDWI was R = −0.49, confirming inverse relationship.
Gao (1996) NDWI = (NIR − SWIR1)/(NIR + SWIR1) is mathematically
identical to −NDBI (sum = 0.0000 for all three cities), making it
entirely redundant in the UTSI composite alongside NDBI.

**Fix:** MNDWI of Xu (2006) = (Green − SWIR1)/(Green + SWIR1).
L5/L7: normalizedDifference(['SR_B2','SR_B5'])
L8/L9: normalizedDifference(['SR_B3','SR_B6'])
Independence confirmed: MNDWI + NDBI = −0.19 to −0.21 (not zero).

**Files changed:**
- scripts/gee/01_DataExtraction_L5L7_Tirupati.js.js
- scripts/gee/02_DataExtraction_L5L7_Chittoor.js.js
- scripts/gee/03_DataExtraction_L5L7_Puttur.js.js
- scripts/gee/04_DataExtraction_L8L9_Tirupati.js.js
- scripts/gee/05_DataExtraction_L8L9_Chittoor.js.js
- scripts/gee/06_DataExtraction_L8L9_Puttur.js.js
- scripts/gee/08_UTSI_SCEI_Cooling_Generation.js.js

**Reference:** Xu, H. (2006). International Journal of Remote Sensing,
27(14), 3025–3033. https://doi.org/10.1080/01431160600589179

---

### Problem 2 — Scaled vs. Raw Bands for Index Computation (Critical)
**Previous:** Spectral indices computed from C2L2 optically scaled
bands (SR = DN × 0.0000275 − 0.2). The −0.2 offset creates negative
reflectance values in low-reflectance pixels, distorting normalised
difference ratios. Confirmed: NDVI from scaled bands = 0.379 vs NDVI
from raw bands = 0.182 for Tirupati 2024.

**Fix:** All spectral indices (NDVI, NDBI, MNDWI) computed from raw
unscaled DN. LST still requires explicit thermal scale factor. Scale
factors cancel algebraically inside normalizedDifference operations,
so raw DN gives the correct index value.

**Files changed:** All six data extraction scripts; Script 08.

---

### Problem 3 — PCA Weights from Single-Year Sample (Major)
**Previous:** UTSI weights derived from PCA on a 1,000-pixel sample
from the 2024 composite only. Weights: w_LST=0.152, w_NDBI=0.273,
w_NDVI=0.299, w_NDWI=0.276.

**Fix:** Pooled PCA on 100,679 pixels from all L8/L9 composites
2013–2024. PC1 explains 59.8% of variance (city range 59.6–62.0%).
Corrected weights: w_LST=0.303, w_NDBI=0.322, w_NDVI=0.241,
w_MNDWI=0.135. LST weight doubled because MNDWI no longer absorbs
LST variance through spurious correlation.

**Files changed:** scripts/gee/08_UTSI_SCEI_Cooling_Generation.js.js

---

### Problem 4 — Missing Autocorrelation Test in Mann-Kendall (Major)
**Previous:** Standard Mann-Kendall applied to all series without
testing for autocorrelation.

**Fix:** Ljung-Box lag-1 test applied to each city-variable series.
Hamed-Rao MK correction applied where Ljung-Box p < 0.05.
Significant autocorrelation found in: Chittoor NDVI (p=0.024),
Tirupati MNDWI (p=0.002). All other series use original MK.

**Files changed:** scripts/python_qgis/08_MannKendall_Trends.py

**References:**
- Hamed, K.H. and Rao, A.R. (1998). Journal of Hydrology, 204, 182–196.
- Hussain, M.M. and Mahmud, I. (2019). JOSS, 4(39), 1556.

---

### Problem 5 — Missing Year-Count Check (Data Quality)
**Previous:** No verification that all 25 years were present for each
city before running MK. Missing years caused silent empty composites.

**Fix:** Year-count diagnostic added to Script 8 before MK execution.

**Finding:** Tirupati April–June 2013 thermal data are unusable
(early Landsat 8 calibration instability). Raw LST: mean = −7.7°C,
max = +17.9°C. All pixels fall outside the 20–60°C valid range.
Tirupati trend analysis covers n = 24 years (2000–2012, 2014–2024).

**New file added:** scripts/gee/13_Tirupati2013_Recovery.js.js
(diagnostic script confirming the 2013 anomaly; no data exported)

---

### Problem 6 — Server-Side vs. Client-Side Loop (Technical)
**Previous:** Client-side JavaScript for-loop in data extraction
scripts caused silent empty-year exports and non-reproducible
pixel sampling.

**Fix:** ee.List.sequence + server-side map() replaces for-loop.
numPixels:3000, seed:42 added for reproducible stratified sampling.

**Files changed:** All six data extraction scripts.

---

### New MK Findings After Corrections

**LST — full series (25 years, Chittoor/Puttur; 24 years, Tirupati):**
| City     | tau    | p      | Sig | n  |
|----------|--------|--------|-----|----|
| Tirupati | -0.225 | 0.130  | No  | 24 |
| Chittoor | -0.333 | 0.021  | Yes | 25 |
| Puttur   | -0.367 | 0.011  | Yes | 25 |

Chittoor and Puttur show significant DECREASING LST trends.
However, within-era analysis confirms no significant LST trend
in either L5/L7 era (all p>0.12) or L8/L9 era (all p>0.53).
The full-series significant result is driven by a systematic
sensor-era LST step: Chittoor −3.69°C, Puttur −3.42°C.
This is a calibration/climate artefact, not genuine cooling.

**NDVI — all cities significant (increasing):**
| City     | tau    | p      | Method     |
|----------|--------|--------|------------|
| Tirupati | +0.333 | 0.024  | Original   |
| Chittoor | +0.380 | 0.008  | Hamed-Rao  |
| Puttur   | +0.500 | 0.001  | Original   |

**MNDWI — no significant trend any city (all p > 0.10)**
Expected in semi-arid pre-monsoon landscape.

---

### Updated Confirmed Values

Master CSV: SUHI_Master_24yr_2000_2024_MNDWI.csv (209,807 rows)

| Metric               | Tirupati | Chittoor | Puttur |
|----------------------|----------|----------|--------|
| LST mean 2024 (°C)  | 42.51    | 41.83    | 42.17  |
| NDVI mean 2024       | 0.182    | 0.187    | 0.201  |
| NDBI mean 2024       | -0.008   | +0.007   | -0.006 |
| MNDWI mean 2024      | -0.198   | -0.212   | -0.214 |
| UTSI mean 2024       | 0.215    | 0.186    | 0.189  |
| UTSI max 2024        | 0.482    | 0.441    | 0.493  |
| LST Cooling mean (°C)| 0.388    | 0.426    | 0.375  |
| LST Cooling max (°C) | 1.076    | 0.997    | 0.837  |
| UTSI change          | +0.034   | -0.050   | -0.011 |

---

## Previous entries — see git log for earlier versions
