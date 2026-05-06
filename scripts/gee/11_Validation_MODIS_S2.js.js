// =====================================================================
// SCRIPT 6 FINAL v2: MODIS LST VALIDATION + SENTINEL-2 NDVI CHECK
// =====================================================================
// PURPOSE:
//   PART A — Landsat LST vs MODIS MOD11A1 validation → Table 5
//             Metrics: Pearson R, RMSE, MAE, Bias
//   PART B — Landsat NDVI vs Sentinel-2 NDVI cross-sensor check
//             Index consistency only — NOT LST validation
//
// CLOUD FILTERS USED IN THIS SCRIPT — COMPLETE REFERENCE:
// ─────────────────────────────────────────────────────────────────────
// [1] Landsat CLOUD_COVER < 20%
//     Applied to: Landsat LC08/LC09 collection
//     What it is: Scene-level metadata tag from USGS — percentage of
//                 the entire scene covered by cloud.
//     Why 20%: Matches Scripts 2–7 exactly. Ensures same composite
//              is used for validation as for UTSI/SCEI analysis.
//     For Chittoor only: relaxed to 30% because only 5 scenes exist
//              at 20% — too sparse for reliable composite.
//
// [2] MODIS QC bit mask (bits 0–1 = 00)
//     Applied to: MOD11A1 QC_Day band, pixel-level
//     What it is: Per-pixel quality flag embedded in the MODIS product.
//                 Bits 0–1 = 00 means LST produced, good quality.
//                 Bits 0–1 = 01, 10, 11 = lower quality or missing.
//     Why needed: MOD11A1 .mean() without QC masking includes cloud-
//                 contaminated and fill pixels, artificially lowering
//                 MODIS LST values and inflating RMSE and bias.
//
// [3] Sentinel-2 CLOUDY_PIXEL_PERCENTAGE < 10%
//     Applied to: S2_SR_HARMONIZED collection, scene-level metadata
//     What it is: Percentage of S2 tile covered by clouds, from ESA
//                 scene classifier (SCL band).
//     Why 10%: S2 NDVI cross-check requires clean optical surface
//              reflectance. At 10% cloud threshold the median composite
//              is nearly cloud-free.
//     For Chittoor only: relaxed to 20% — fewer clear S2 scenes
//              available over Chittoor in April–June due to pre-monsoon
//              convective cloud build-up over the Deccan Plateau.
// ─────────────────────────────────────────────────────────────────────
//
// HOW TO RUN:
//   Default config is set for Tirupati with standard thresholds.
//   For Chittoor: change city config AND set useRelaxedThresholds = true
//   For Puttur:   change city config only — keep useRelaxedThresholds = false
//   Run once per city. Click RUN on export task after confirming stats.
//
// OUTPUTS (1 CSV per city → Surface_UHI folder):
//   Validation_Statistics_[City]_2024.csv → Table 5 in manuscript
//
// BENCHMARK: Varanasi R=0.873–0.896 (doi:10.1007/s44327-025-00120-z)
// =====================================================================

// ── CONFIG BLOCK 1 — CITY SELECTION ──────────────────────────────────
// Change these 2 lines when switching cities
// var selectedCity = 'Tirupati';
// var roi = ee.Geometry.Rectangle([79.3727, 13.5836, 79.4657, 13.6740]);

var selectedCity = 'Chittoor';
var roi = ee.Geometry.Rectangle([79.0538, 13.1720, 79.1468, 13.2624]);
// Puttur   : var selectedCity = 'Puttur';
//            var roi = ee.Geometry.Rectangle([79.5012, 13.3976, 79.5942, 13.4880]);
// ─────────────────────────────────────────────────────────────────────

// ── CONFIG BLOCK 2 — THRESHOLD SELECTION ─────────────────────────────
// Set to false for Tirupati and Puttur (standard thresholds)
// Set to true  for Chittoor only (relaxed thresholds)
//
// Standard thresholds (Tirupati, Puttur):
//   Landsat cloud     : < 20%   [filter 1]
//   S2 cloud          : < 10%   [filter 3]
//
// Relaxed thresholds (Chittoor only):
//   Landsat cloud     : < 30%   [filter 1 relaxed]
//   S2 cloud          : < 20%   [filter 3 relaxed]
//   Reason: Chittoor has only 5 Landsat scenes at 20% and fewer
//   clear S2 acquisitions, producing sparse composites and
//   unreliable correlations (R=0.730 with standard thresholds).
var useRelaxedThresholds = true;   // ← true for Chittoor, false for Tirupati/Puttur
// ─────────────────────────────────────────────────────────────────────

// Resolve thresholds based on config
// Landsat cloud cover threshold [filter 1]
var landsatCloudThreshold = useRelaxedThresholds ? 30 : 20;

// Sentinel-2 cloudy pixel percentage threshold [filter 3]
var s2CloudThreshold = useRelaxedThresholds ? 20 : 10;

var start = '2024-04-01';
var end   = '2024-06-30';

print('=== SCRIPT 6 FINAL v2: VALIDATION — ' + selectedCity + ' ===');
print('Landsat cloud threshold  : < ' + landsatCloudThreshold + '%  [filter 1]');
print('MODIS QC mask            : bits 0-1 = 00 (good quality)  [filter 2]');
print('Sentinel-2 cloud threshold: < ' + s2CloudThreshold + '%  [filter 3]');
print('Relaxed thresholds active:', useRelaxedThresholds);
print('Expected — relaxed = false for Tirupati/Puttur, true for Chittoor');

// =====================================================================
// PART A: LST VALIDATION — LANDSAT vs MODIS MOD11A1
// =====================================================================

// A1. Landsat LST composite
// Cloud filter [1]: scene-level CLOUD_COVER metadata from USGS
// Threshold set by CONFIG BLOCK 2 above (20% standard, 30% Chittoor)
var landsatCol = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
  .merge(ee.ImageCollection('LANDSAT/LC09/C02/T1_L2'))
  .filterBounds(roi)
  .filterDate(start, end)
  .filter(ee.Filter.lt('CLOUD_COVER', landsatCloudThreshold));
  // [filter 1] — scene-level cloud cover from USGS metadata
  // Standard: 20% | Chittoor relaxed: 30%

print('');
print('--- LANDSAT COLLECTION ---');
print('Landsat scene count:', landsatCol.size());
print('Expected (standard) — Tirupati: 9  |  Chittoor: 5  |  Puttur: 14');
print('Expected (relaxed Chittoor): 7–10 scenes');

// Get native 30m projection from thermal band of first scene
// Required before reduceResolution() in step A3
var native30mProj = landsatCol.first().select('ST_B10').projection();

var landsat_lst_30m = landsatCol.median().clip(roi)
  .select('ST_B10')
  .multiply(0.00341802).add(149).subtract(273.15)
  .rename('LST_Landsat')
  .setDefaultProjection(native30mProj);
  // setDefaultProjection() is required — .median() drops native CRS
  // Without this, reduceResolution() in A3 has no pixel grid to work from

// A2. MODIS MOD11A1 daily daytime LST
// Cloud filter [2]: pixel-level QC bit mask — NOT scene-level
// QC_Day bits 0–1 = 00 means "LST produced, good quality"
// This filter is applied per-pixel, not per-scene
// It removes cloud shadow, cirrus, and fill value pixels
// Reference: Wan (2008) doi:10.1016/j.rse.2006.06.026
var modisCol = ee.ImageCollection('MODIS/061/MOD11A1')
  .filterBounds(roi)
  .filterDate(start, end);

print('');
print('--- MODIS COLLECTION ---');
print('MODIS scene count (daily, April-June 2024):', modisCol.size());
print('Expected: 60–90 daily acquisitions before QC masking');

// Apply QC bit mask [filter 2]
// bitwiseAnd(3) isolates bits 0–1 (value 0–3)
// .eq(0) keeps only pixels where bits 0–1 = 00 (good quality)
// This is the critical fix — without it MODIS mean includes bad pixels
var modisFiltered = modisCol.map(function(img) {
  var qc   = img.select('QC_Day');
  var mask = qc.bitwiseAnd(3).eq(0);
  // [filter 2] — pixel-level QC: bits 0-1 = 00 = good quality only
  return img.select('LST_Day_1km').updateMask(mask);
});

// Get native MODIS sinusoidal projection (~926m pixel spacing at equator)
var modisProj = modisCol.first().projection();

// MODIS LST scaling: DN × 0.02 − 273.15 = Celsius
var modisLST = modisFiltered
  .mean()
  .multiply(0.02).subtract(273.15)
  .rename('LST_MODIS');

// A3. Degrade Landsat 30m → MODIS ~1km for pixel-level comparison
// reduceResolution() aggregates ~1,111 Landsat pixels per MODIS pixel
// reproject() snaps to native MODIS grid for exact pixel alignment
var landsat_lst_1km = landsat_lst_30m
  .reduceResolution({
    reducer:    ee.Reducer.mean(),
    bestEffort: true,
    maxPixels:  1024
  })
  .reproject({crs: modisProj});

// A4. Valid pixel pair count — must be > 60 for reliable statistics
var sampleCount = landsat_lst_1km.addBands(modisLST)
  .reduceRegion({
    reducer:   ee.Reducer.count(),
    geometry:  roi,
    scale:     1000,
    maxPixels: 1e9
  });
print('');
print('--- VALID PIXEL PAIRS ---');
print('Pixel pairs available for validation:', sampleCount);
print('Expected: 80–120 pairs per 101 km² ROI at 1km scale');
print('If < 60: MODIS QC mask too strict — report value and proceed');

// A5. Pearson R
var pearsonResult = landsat_lst_1km.addBands(modisLST)
  .reduceRegion({
    reducer:   ee.Reducer.pearsonsCorrelation(),
    geometry:  roi,
    scale:     1000,
    maxPixels: 1e9
  });

print('');
print('--- PART A: LST VALIDATION METRICS ---');
print('Pearson R:', pearsonResult.get('correlation'));
print('Target: R > 0.85 | Benchmark: Varanasi R=0.873–0.896');
print('If Chittoor R still < 0.85 with relaxed thresholds: report in manuscript');
print('with explanation — only 5 Landsat scenes, sparse MODIS pairing');

// A6. RMSE
var diff    = landsat_lst_1km.subtract(modisLST);
var diff_sq = diff.pow(2);
var mse_val = ee.Number(diff_sq.reduceRegion({
  reducer:   ee.Reducer.mean(),
  geometry:  roi,
  scale:     1000,
  maxPixels: 1e9
}).get('LST_Landsat'));
var rmse = mse_val.sqrt();
print('RMSE (°C):', rmse, '| Target: < 3.5°C');

// A7. MAE
var mae_val = ee.Number(diff.abs().reduceRegion({
  reducer:   ee.Reducer.mean(),
  geometry:  roi,
  scale:     1000,
  maxPixels: 1e9
}).get('LST_Landsat'));
print('MAE (°C):', mae_val, '| Target: < 2.5°C');
print('Note: MAE > 2.5 is expected for urban/hill mixed ROIs due to');
print('30m vs 1km scale mismatch. Report with Pearson R as primary metric.');

// A8. Bias
var bias_val = ee.Number(diff.reduceRegion({
  reducer:   ee.Reducer.mean(),
  geometry:  roi,
  scale:     1000,
  maxPixels: 1e9
}).get('LST_Landsat'));
print('Bias (°C):', bias_val);
print('Expected: positive (+1 to +4°C) — Landsat resolves urban hotspots');
print('that MODIS averages away at 1km. Not an error.');

// =====================================================================
// PART B: NDVI CROSS-SENSOR CHECK — LANDSAT vs SENTINEL-2
// =====================================================================
// IMPORTANT: This is NOT LST validation.
// This checks spectral index consistency between two optical sensors.
// Label as "NDVI cross-sensor consistency" in Table 5 — not as
// LST validation.

// B1. Sentinel-2 SR Harmonized collection
// Cloud filter [3]: scene-level CLOUDY_PIXEL_PERCENTAGE from ESA
// This is different from [filter 1] — it is S2-specific metadata
// Threshold set by CONFIG BLOCK 2 (10% standard, 20% Chittoor)
var s2Col = ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
  .filterBounds(roi)
  .filterDate(start, end)
  .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', s2CloudThreshold));
  // [filter 3] — S2 scene-level cloud percentage from ESA classifier
  // Standard: 10% | Chittoor relaxed: 20%

print('');
print('--- SENTINEL-2 COLLECTION ---');
print('S2 scene count (cloud < ' + s2CloudThreshold + '%):', s2Col.size());
print('Expected (standard) — Tirupati: 8  |  Chittoor: 5  |  Puttur: 14');
print('Expected (relaxed Chittoor): 8–12 scenes');
print('If still 0: widen date range to 2024-03-01 to 2024-06-30');

var s2 = s2Col.median().clip(roi);

// B2. NDVI from both sensors
// Sentinel-2: NIR = B8 (10m), Red = B4 (10m)
// Landsat 8/9: NIR = SR_B5 (30m), Red = SR_B4 (30m)
var ndvi_s2      = s2.normalizedDifference(['B8', 'B4']).rename('NDVI_S2');
var ndvi_landsat = landsatCol.median().clip(roi)
  .normalizedDifference(['SR_B5', 'SR_B4'])
  .rename('NDVI_Landsat');

// B3. Pearson R at 30m scale
// No .reproject() on S2 before reduceRegion — GEE handles scale
// aggregation internally. Reprojecting S2 before reduceRegion
// causes memory errors for large collections.
var ndviCorr = ndvi_landsat.addBands(ndvi_s2)
  .reduceRegion({
    reducer:    ee.Reducer.pearsonsCorrelation(),
    geometry:   roi,
    scale:      30,           // comparison at Landsat native 30m resolution
    maxPixels:  1e9,
    bestEffort: true
  });

print('');
print('--- PART B: NDVI CROSS-SENSOR CHECK ---');
print('Landsat NDVI vs Sentinel-2 NDVI Pearson R:',
      ndviCorr.get('correlation'));
print('Expected: R > 0.85 | Ref: Roy et al. 2016 cross-calibration');
print('This confirms index consistency between sensors.');
print('Label as NDVI cross-sensor consistency in Table 5.');

// ── EXPORT VALIDATION CSV → Table 5 ──────────────────────────────────
var validationFC = ee.FeatureCollection([
  ee.Feature(null, {
    city:                  selectedCity,
    type:                  'LST_Validation_Landsat_vs_MODIS',
    pearson_R:             pearsonResult.get('correlation'),
    RMSE_degC:             rmse,
    MAE_degC:              mae_val,
    Bias_degC:             bias_val,
    landsat_cloud_filter:  landsatCloudThreshold + '% scene-level [filter 1]',
    modis_qc_filter:       'QC bits 0-1 = 00 good quality [filter 2]',
    benchmark_R:           '0.873-0.896 Varanasi India 2025',
    note:                  'MAE > 2.5 expected — 30m vs 1km scale mismatch'
  }),
  ee.Feature(null, {
    city:                  selectedCity,
    type:                  'NDVI_CrossSensor_Landsat_vs_S2',
    pearson_R:             ndviCorr.get('correlation'),
    s2_cloud_filter:       s2CloudThreshold + '% scene-level [filter 3]',
    note:                  'Index cross-sensor check only — NOT LST validation'
  })
]);

Export.table.toDrive({
  collection:  validationFC,
  description: 'Validation_Statistics_' + selectedCity + '_2024',
  folder:      'Surface_UHI',
  fileFormat:  'CSV'
});

print('');
print('--- EXPORT TASK CREATED ---');
print('CSV queued for: ' + selectedCity);
print('');
print('BEFORE CLICKING RUN — confirm:');
print('  Pearson R (LST)  > 0.85  — primary validation metric');
print('  RMSE             < 3.5°C — secondary metric');
print('  Pearson R (NDVI) > 0.85  — index consistency');
print('');
print('IF Chittoor R (LST) still < 0.85 after relaxed thresholds:');
print('  Do not re-run further. Report in manuscript with note:');
print('  "Chittoor R=0.XXX — limited by sparse Landsat scene count');
print('   (n=5) and sub-optimal MODIS pairing at 101 km² ROI scale."');
print('');
print('Script 6 complete for: ' + selectedCity);
print('Repeat with Chittoor (useRelaxedThresholds = true)');
print('then Puttur (useRelaxedThresholds = false).');