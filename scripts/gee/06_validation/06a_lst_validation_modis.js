// ==========================================================================
// 06a_lst_validation_modis.js
// Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
// --------------------------------------------------------------------------
// Purpose : Validation of Landsat LST against MODIS MOD11A1 v6.1 daytime
//           LST, April-June 2024 (Part A), and a Landsat-Sentinel-2 NDVI
//           consistency check (Part B, not reported as validation).
// Method  : Landsat 8/9 CLOUD_COVER < 20 median composite aggregated to the
//           MODIS grid; MODIS QC_Day bits 0-1 = 00; Sentinel-2
//           CLOUDY_PIXEL_PERCENTAGE < 10. The useRelaxedThresholds option
//           (30 % / 20 %) is a sensitivity setting and is off for all
//           reported results.
// Output  : Validation_Statistics_<City>_2024.csv (Drive export)
// Used in : Table 7, Section 4.4
// Run     : Once per city (edit selectedCity and roi).
// Note    : Benchmark R = 0.873-0.896, Tiwari et al. (2025),
//           doi:10.1007/s44327-025-00120-z
// ==========================================================================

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
// Keep false for all three cities to reproduce Table 7.
//
// Standard thresholds (used for Table 7, all cities):
//   Landsat cloud     : < 20%   [filter 1]
//   S2 cloud          : < 10%   [filter 3]
//
// Relaxed thresholds (tested alternative, NOT used in Table 7):
//   Landsat cloud     : < 30%   [filter 1 relaxed]
//   S2 cloud          : < 20%   [filter 3 relaxed]
//   Tested for Chittoor to check sensitivity to scene count; it gave
//   R=0.596 (6 scenes). Table 7 reports the standard-threshold result
//   (R=0.730, n=5), so validation uses the 20% threshold for all cities.
var useRelaxedThresholds = false;  // standard 20% thresholds — used for Table 7 (all cities)
// ─────────────────────────────────────────────────────────────────────

// Resolve thresholds based on config
// Landsat cloud cover threshold [filter 1]
var landsatCloudThreshold = useRelaxedThresholds ? 30 : 20;

// Sentinel-2 cloudy pixel percentage threshold [filter 3]
var s2CloudThreshold = useRelaxedThresholds ? 20 : 10;

var start = '2024-04-01';
var end   = '2024-06-30';

print('=== VALIDATION — ' + selectedCity + ' ===');
print('Landsat cloud threshold  : < ' + landsatCloudThreshold + '%  [filter 1]');
print('MODIS QC mask            : bits 0-1 = 00 (good quality)  [filter 2]');
print('Sentinel-2 cloud threshold: < ' + s2CloudThreshold + '%  [filter 3]');
print('Relaxed thresholds active:', useRelaxedThresholds);
print('Expected — relaxed = false for the Table 7 validation (all cities)');

// =====================================================================
// PART A: LST VALIDATION — LANDSAT vs MODIS MOD11A1
// =====================================================================

// A1. Landsat LST composite
// Cloud filter [1]: scene-level CLOUD_COVER metadata from USGS
// Threshold set by CONFIG BLOCK 2 above (20% standard, 30% relaxed)
var landsatCol = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
  .merge(ee.ImageCollection('LANDSAT/LC09/C02/T1_L2'))
  .filterBounds(roi)
  .filterDate(start, end)
  .filter(ee.Filter.lt('CLOUD_COVER', landsatCloudThreshold));
  // [filter 1] — scene-level cloud cover from USGS metadata
  // Standard: 20% | relaxed branch: 30%

print('');
print('--- LANDSAT COLLECTION ---');
print('Landsat scene count:', landsatCol.size());
print('Expected (standard) — Tirupati: 9  |  Chittoor: 5  |  Puttur: 14');
print('Expected (relaxed branch): 7–10 scenes');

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
print('Chittoor R is lower (0.730, n=5) — reported in manuscript with');
print('explanation: only 5 Landsat scenes, sparse MODIS pairing');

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
// It is reported as an NDVI cross-sensor consistency check, not as a
// validation, in the manuscript (Section 4.4).

// B1. Sentinel-2 SR Harmonized collection
// Cloud filter [3]: scene-level CLOUDY_PIXEL_PERCENTAGE from ESA
// This is different from [filter 1] — it is S2-specific metadata
// Threshold set by CONFIG BLOCK 2 (10% standard, 20% relaxed)
var s2Col = ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
  .filterBounds(roi)
  .filterDate(start, end)
  .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', s2CloudThreshold));
  // [filter 3] — S2 scene-level cloud percentage from ESA classifier
  // Standard: 10% | relaxed branch: 20%

print('');
print('--- SENTINEL-2 COLLECTION ---');
print('S2 scene count (cloud < ' + s2CloudThreshold + '%):', s2Col.size());
print('Expected (standard) — Tirupati: 8  |  Chittoor: 5  |  Puttur: 14');
print('Expected (relaxed branch): 8–12 scenes');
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
print('Reported as NDVI cross-sensor consistency, not as validation.');

// ── EXPORT VALIDATION CSV → Table 7 ──────────────────────────────────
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
  folder:      'SUHI_outputs',
  fileFormat:  'CSV'
});

print('');
print('--- EXPORT TASK CREATED ---');
print('CSV queued for: ' + selectedCity);
print('');
print('BEFORE CLICKING RUN — confirm:');
print('  Pearson R (LST)  — primary validation metric');
print('  RMSE             < 3.5°C — secondary metric');
print('  Pearson R (NDVI) > 0.85  — index consistency');
print('');
print('Complete for: ' + selectedCity);
print('Run once per city: Tirupati, Chittoor, Puttur');
print('(useRelaxedThresholds = false for all three — Table 7).');
