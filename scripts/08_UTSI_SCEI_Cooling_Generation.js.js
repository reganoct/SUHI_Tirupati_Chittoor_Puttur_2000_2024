// =====================================================================
// SCRIPT 2 FINAL: UTSI + SCEI + LST COOLING  —  ONE CITY AT A TIME
// =====================================================================
// OUTPUTS (6 GeoTIFFs per city — saved to Surface_UHI folder):
//   LST_Current_[City].tif         — 2024 Land Surface Temperature
//   UTSI_Current_[City].tif        — 2024 Urban Thermal Stress Index
//   UTSI_Baseline_[City].tif       — 2013–2022 baseline UTSI
//   UTSI_Change_[City].tif         — Current minus Baseline (trend direction)
//   SCEI_[City].tif                — Spatial Cooling Efficiency Index
//   LST_Cooling_[City].tif         — Physical LST cooling potential (°C)
//
// HOW TO RUN:
//   Change the 3 lines in the CONFIG block below, then click RUN.
//   Run once per city (3 runs total).
//   Click RUN on all 6 export tasks in Tasks tab after each run.
// =====================================================================

// ── CONFIG — change these 3 lines only ───────────────────────────────
var selectedCity = 'Tirupati';   // 'Tirupati' | 'Chittoor' | 'Puttur'
var roi = ee.Geometry.Rectangle([79.3727, 13.5836, 79.4657, 13.6740]);

// // Run 2 — Chittoor
// var selectedCity = 'Chittoor';
// var roi = ee.Geometry.Rectangle([79.0538, 13.1720, 79.1468, 13.2624]);

// // Run 3 — Puttur
// var selectedCity = 'Puttur';
// var roi = ee.Geometry.Rectangle([79.5012, 13.3976, 79.5942, 13.4880]);


var studyYear = 2024;   // current year composite — do not change
// ─────────────────────────────────────────────────────────────────────

print('=== SCRIPT 2: ' + selectedCity + ' ===');

// ── STEP 1: CURRENT COMPOSITE (2024 April–June) ───────────────────────
var currentComposite = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
  .merge(ee.ImageCollection('LANDSAT/LC09/C02/T1_L2'))
  .filterBounds(roi)
  .filterDate(studyYear + '-04-01', studyYear + '-06-30')
  .filter(ee.Filter.lt('CLOUD_COVER', 20))
  .median()
  .clip(roi);

var sceneCount = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
  .merge(ee.ImageCollection('LANDSAT/LC09/C02/T1_L2'))
  .filterBounds(roi)
  .filterDate(studyYear + '-04-01', studyYear + '-06-30')
  // .filter(ee.Filter.lt('CLOUD_COVER', 20))
  // Change to — stricter filter gives cleaner composite for regression
.filter(ee.Filter.lt('CLOUD_COVER', 15))
  .size();
print('2024 scene count:', sceneCount);

// ── STEP 2: BASELINE COMPOSITE (2013–2022 April–June median) ─────────
// L8/L9 only — sensor-consistent baseline eliminates cross-sensor bias
var baselineComposite = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
  .merge(ee.ImageCollection('LANDSAT/LC09/C02/T1_L2'))
  .filterBounds(roi)
  .filterDate('2013-04-01', '2022-06-30')
  .filter(ee.Filter.lt('CLOUD_COVER', 20))
  .filter(ee.Filter.calendarRange(4, 6, 'month'))
  .median()
  .clip(roi);

// ── STEP 3: COMPUTE INDICES — CURRENT ────────────────────────────────
var lst  = currentComposite.select('ST_B10')
             .multiply(0.00341802).add(149).subtract(273.15)
             .rename('LST');

var ndvi = currentComposite.normalizedDifference(['SR_B5', 'SR_B4']).rename('NDVI');
var ndbi = currentComposite.normalizedDifference(['SR_B6', 'SR_B5']).rename('NDBI');
var ndwi = currentComposite.normalizedDifference(['SR_B3', 'SR_B5']).rename('NDWI');

// ── STEP 4: COMPUTE INDICES — BASELINE ───────────────────────────────
var lst_base  = baselineComposite.select('ST_B10')
                  .multiply(0.00341802).add(149).subtract(273.15)
                  .rename('LST');
var ndvi_base = baselineComposite.normalizedDifference(['SR_B5', 'SR_B4']).rename('NDVI');
var ndbi_base = baselineComposite.normalizedDifference(['SR_B6', 'SR_B5']).rename('NDBI');
var ndwi_base = baselineComposite.normalizedDifference(['SR_B3', 'SR_B5']).rename('NDWI');

// ── STEP 5: MIN-MAX NORMALISATION ────────────────────────────────────
// Scales all inputs to [0,1] so LST (30–50°C range) does not dominate
// NDVI/NDBI (−1 to +1 range) in the UTSI weighted sum.
function normalise(image, bandName) {
  var stats = image.select(bandName).reduceRegion({
    reducer: ee.Reducer.minMax(), geometry: roi, scale: 30, maxPixels: 1e9
  });
  var mn    = ee.Number(stats.get(bandName + '_min'));
  var mx    = ee.Number(stats.get(bandName + '_max'));
  var range = mx.subtract(mn);
  return image.select(bandName)
    .subtract(mn)
    .divide(range.max(0.0001))
    .rename(bandName + '_norm');
}

// Normalise current
var lst_n  = normalise(lst,  'LST');
var ndvi_n = normalise(ndvi, 'NDVI');
var ndbi_n = normalise(ndbi, 'NDBI');
var ndwi_n = normalise(ndwi, 'NDWI');

// Normalise baseline
var lst_base_n  = normalise(lst_base,  'LST');
var ndvi_base_n = normalise(ndvi_base, 'NDVI');
var ndbi_base_n = normalise(ndbi_base, 'NDBI');
var ndwi_base_n = normalise(ndwi_base, 'NDWI');

// ── STEP 6: UTSI CONSTRUCTION ─────────────────────────────────────────
// PCA weights confirmed from Python analysis of SUHI_Master_24yr CSV
// PC1 explained variance reported in manuscript Section 3.4
var w_lst  =  0.152;   // positive: higher LST  = more thermal stress
var w_ndbi =  0.273;   // positive: higher NDBI = more thermal stress
var w_ndvi = -0.299;   // negative: higher NDVI = less thermal stress
var w_ndwi =  0.276;   // positive: higher NDWI = more thermal stress (wet urban)

// UTSI current (2024)
var utsi_current = lst_n.multiply(w_lst)
  .add(ndbi_n.multiply(w_ndbi))
  .add(ndvi_n.multiply(w_ndvi))
  .add(ndwi_n.multiply(w_ndwi))
  .rename('UTSI_Current');

// UTSI baseline (2013–2022)
var utsi_baseline = lst_base_n.multiply(w_lst)
  .add(ndbi_base_n.multiply(w_ndbi))
  .add(ndvi_base_n.multiply(w_ndvi))
  .add(ndwi_base_n.multiply(w_ndwi))
  .rename('UTSI_Baseline');

// UTSI change — positive = stress increased, negative = stress decreased
var utsi_change = utsi_current.subtract(utsi_baseline).rename('UTSI_Change');

// ── STEP 7: DIAGNOSTICS — UTSI ───────────────────────────────────────
var utsiCurrentStats = utsi_current.reduceRegion({
  reducer: ee.Reducer.mean()
    .combine({reducer2: ee.Reducer.stdDev(), sharedInputs: true})
    .combine({reducer2: ee.Reducer.max(),    sharedInputs: true}),
  geometry: roi, scale: 30, maxPixels: 1e9
});
print('UTSI Current stats (mean / stdDev / max):', utsiCurrentStats);

var highStress = utsi_current.gt(0.7).reduceRegion({
  reducer: ee.Reducer.mean(), geometry: roi, scale: 30, maxPixels: 1e9
});
print('Fraction of area UTSI > 0.7 (high stress):', highStress);

var utsiChangeStats = utsi_change.reduceRegion({
  reducer: ee.Reducer.mean()
    .combine({reducer2: ee.Reducer.min(), sharedInputs: true})
    .combine({reducer2: ee.Reducer.max(), sharedInputs: true}),
  geometry: roi, scale: 30, maxPixels: 1e9
});
print('UTSI Change stats (mean / min / max):', utsiChangeStats);
print('Positive mean = stress increased since 2013–2022 baseline');
print('Negative mean = stress decreased since 2013–2022 baseline');

// ── STEP 8: LST-NDVI REGRESSION (Beta coefficient) ───────────────────
// Weng et al. 2004: negative linear LST-NDVI relationship
// linearFit() returns scale = dLST/dNDVI (°C per NDVI unit)
// Expected: −4 to −12 for semi-arid South Indian cities
var regression = ndvi.addBands(lst).reduceRegion({
  reducer: ee.Reducer.linearFit(), geometry: roi, scale: 30, maxPixels: 1e9
});
var beta      = ee.Number(regression.get('scale'));   // dLST/dNDVI
var intercept = ee.Number(regression.get('offset'));  // LST at NDVI = 0

print('--- BETA REGRESSION ---');
print('Beta (dLST/dNDVI, °C per NDVI unit):', beta);
print('Expected: negative value between −4 and −12');
print('Intercept (bare surface LST at NDVI = 0):', intercept);



// ── STEP 9: MITIGATION SIMULATION (+20% NDVI greening scenario) ───────
// delta_LST = beta × delta_NDVI (physically coupled — LST updates with NDVI)
var delta_ndvi       = ndvi.multiply(0.20);
var ndvi_mitigated   = ndvi.add(delta_ndvi);
var delta_lst        = delta_ndvi.multiply(beta);     // negative = cooling
var lst_mitigated    = lst.add(delta_lst);

// Normalise mitigated inputs for UTSI_mitigated
var lst_mit_n  = normalise(lst_mitigated,  'LST');
var ndvi_mit_n = normalise(ndvi_mitigated, 'NDVI');

var utsi_mitigated = lst_mit_n.multiply(w_lst)
  .add(ndbi_n.multiply(w_ndbi))
  .add(ndvi_mit_n.multiply(w_ndvi))
  .add(ndwi_n.multiply(w_ndwi))
  .rename('UTSI_Mitigated');

// LST cooling potential in °C (positive = cooling achieved)
var lst_cooling = delta_lst.abs().rename('LST_Cooling');

// ── STEP 10: SCEI (Spatial Cooling Efficiency Index) ──────────────────
// SCEI = (UTSI_current − UTSI_mitigated) / delta_NDVI
// Spatially variable — replaces the algebraically constant CMEI
// CV must be > 25% to confirm spatial variability (report in manuscript)
var delta_utsi = utsi_current.subtract(utsi_mitigated);
var scei = delta_utsi
  .divide(delta_ndvi.where(delta_ndvi.abs().lt(0.001), 0.001))
  .rename('SCEI');

// ── STEP 11: DIAGNOSTICS — SCEI + COOLING ────────────────────────────
var sceiStats = scei.reduceRegion({
  reducer: ee.Reducer.mean()
    .combine({reducer2: ee.Reducer.stdDev(), sharedInputs: true})
    .combine({reducer2: ee.Reducer.max(),    sharedInputs: true})
    .combine({reducer2: ee.Reducer.min(),    sharedInputs: true}),
  geometry: roi, scale: 30, maxPixels: 1e9
});
print('--- SCEI STATS ---');
print('SCEI stats (mean / stdDev / max / min):', sceiStats);
print('CV = stdDev / mean — must be > 25% to confirm spatial variability');

var coolingStats = lst_cooling.reduceRegion({
  reducer: ee.Reducer.mean()
    .combine({reducer2: ee.Reducer.max(), sharedInputs: true}),
  geometry: roi, scale: 30, maxPixels: 1e9
});
print('--- LST COOLING STATS ---');
print('LST cooling potential (mean / max °C):', coolingStats);

// ── STEP 12: EXPORT ALL 6 GeoTIFFs ───────────────────────────────────
// File naming: [ProductName]_[City].tif — matches confirmed inventory
// All exports go to Surface_UHI folder in Google Drive

Export.image.toDrive({
  image:       lst,
  description: 'LST_Current_' + selectedCity,
  folder:      'Surface_UHI',
  scale:       30,
  region:      roi,
  maxPixels:   1e9,
  fileFormat:  'GeoTIFF'
});

Export.image.toDrive({
  image:       utsi_current,
  description: 'UTSI_Current_' + selectedCity,
  folder:      'Surface_UHI',
  scale:       30,
  region:      roi,
  maxPixels:   1e9,
  fileFormat:  'GeoTIFF'
});

Export.image.toDrive({
  image:       utsi_baseline,
  description: 'UTSI_Baseline_' + selectedCity,
  folder:      'Surface_UHI',
  scale:       30,
  region:      roi,
  maxPixels:   1e9,
  fileFormat:  'GeoTIFF'
});

Export.image.toDrive({
  image:       utsi_change,
  description: 'UTSI_Change_' + selectedCity,
  folder:      'Surface_UHI',
  scale:       30,
  region:      roi,
  maxPixels:   1e9,
  fileFormat:  'GeoTIFF'
});

Export.image.toDrive({
  image:       scei,
  description: 'SCEI_' + selectedCity,
  folder:      'Surface_UHI',
  scale:       30,
  region:      roi,
  maxPixels:   1e9,
  fileFormat:  'GeoTIFF'
});

Export.image.toDrive({
  image:       lst_cooling,
  description: 'LST_Cooling_' + selectedCity,
  folder:      'Surface_UHI',
  scale:       30,
  region:      roi,
  maxPixels:   1e9,
  fileFormat:  'GeoTIFF'
});

print('--- EXPORT TASKS CREATED ---');
print('6 tasks queued for: ' + selectedCity);
print('Go to Tasks tab → click RUN on each of the 6 tasks');
print('Files will appear in Google Drive → Surface_UHI folder');
print('Expected file names:');
print('  LST_Current_'    + selectedCity + '.tif');
print('  UTSI_Current_'   + selectedCity + '.tif');
print('  UTSI_Baseline_'  + selectedCity + '.tif');
print('  UTSI_Change_'    + selectedCity + '.tif');
print('  SCEI_'           + selectedCity + '.tif');
print('  LST_Cooling_'    + selectedCity + '.tif');