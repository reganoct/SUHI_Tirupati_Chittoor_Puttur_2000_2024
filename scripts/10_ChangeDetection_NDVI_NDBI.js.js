// =====================================================================
// SCRIPT 4 FINAL v4: NDVI AND NDBI CHANGE MAPPING (2013–2016 vs 2024)
// =====================================================================
// PURPOSE : Maps spatial change in NDVI and NDBI between the early
//           L8 reference period (2013–2016) and 2024.
//           NDVI decline = vegetation loss = urbanisation signal
//           NDBI increase = built-up expansion = urbanisation signal
//           These are sensor-consistent, low-noise change maps that
//           clearly show WHERE urban expansion has occurred.
//
// RATIONALE FOR CHANGE FROM LST_ANOMALY APPROACH:
//   Raw LST has ±3°C interannual variability driven by monsoon
//   patterns. Single-year 2024 LST comparisons produce inconsistent
//   anomaly signs depending on whether the year is climatologically
//   warm or cool. NDVI and NDBI change maps are more robust — they
//   reflect persistent land cover change, not annual climate noise.
//   UTSI_Change (already exported in Script 2) captures the
//   multi-index thermal stress change. LST temporal trend is
//   quantified robustly by Mann-Kendall in Script 5.
//
// OUTPUTS (4 GeoTIFFs per city → Surface_UHI folder):
//   NDVI_Change_[City].tif   — 2024 minus 2013–2016 (negative = loss)
//   NDBI_Change_[City].tif   — 2024 minus 2013–2016 (positive = growth)
//   NDVI_Baseline_[City].tif — 2013–2016 April–June median NDVI
//   NDBI_Baseline_[City].tif — 2013–2016 April–June median NDBI
//
// HOW TO RUN:
//   Change 2 lines in CONFIG block. Run 3 times (once per city).
//   Click RUN on 4 export tasks per city after checking console.
// =====================================================================

// ── CONFIG — change these 2 lines only between runs ──────────────────
// var selectedCity = 'Tirupati';
// var roi = ee.Geometry.Rectangle([79.3727, 13.5836, 79.4657, 13.6740]);

  var selectedCity = 'Chittoor';
  var roi = ee.Geometry.Rectangle([79.0538, 13.1720, 79.1468, 13.2624]);
  // var selectedCity = 'Puttur';
  // var roi = ee.Geometry.Rectangle([79.5012, 13.3976, 79.5942, 13.4880]);
// ─────────────────────────────────────────────────────────────────────

print('=== SCRIPT 4 FINAL v4: NDVI + NDBI CHANGE — ' + selectedCity + ' ===');

// ── STEP 1: BASELINE COMPOSITE (2013–2016, L8 only) ──────────────────
var baselineCollection = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
  .filterBounds(roi)
  .filter(ee.Filter.calendarRange(2013, 2016, 'year'))
  .filter(ee.Filter.calendarRange(4, 6, 'month'))
  .filter(ee.Filter.lt('CLOUD_COVER', 20));

print('Baseline scene count (L8, 2013–2016, April–June):', baselineCollection.size());
print('Expected: 8–20 scenes');

var baselineComposite = baselineCollection.median().clip(roi);

var ndvi_baseline = baselineComposite
  .normalizedDifference(['SR_B5', 'SR_B4']).rename('NDVI_Baseline');
var ndbi_baseline = baselineComposite
  .normalizedDifference(['SR_B6', 'SR_B5']).rename('NDBI_Baseline');

// ── STEP 2: CURRENT COMPOSITE (2024, L8/L9) ──────────────────────────
var currentCollection = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
  .merge(ee.ImageCollection('LANDSAT/LC09/C02/T1_L2'))
  .filterBounds(roi)
  .filterDate('2024-04-01', '2024-06-30')
  .filter(ee.Filter.lt('CLOUD_COVER', 20));

print('2024 scene count:', currentCollection.size());
print('Expected — Tirupati: 9  |  Chittoor: 5  |  Puttur: 14');

var currentComposite = currentCollection.median().clip(roi);

var ndvi_2024 = currentComposite
  .normalizedDifference(['SR_B5', 'SR_B4']).rename('NDVI_2024');
var ndbi_2024 = currentComposite
  .normalizedDifference(['SR_B6', 'SR_B5']).rename('NDBI_2024');

// ── STEP 3: CHANGE MAPS ───────────────────────────────────────────────
// NDVI change: negative = vegetation loss = urbanisation
// NDBI change: positive = built-up increase = urbanisation
var ndvi_change = ndvi_2024.subtract(ndvi_baseline).rename('NDVI_Change');
var ndbi_change = ndbi_2024.subtract(ndbi_baseline).rename('NDBI_Change');

// ── STEP 4: DIAGNOSTICS ───────────────────────────────────────────────
print('');
print('--- NDVI BASELINE STATS (2013–2016) ---');
var ndviBaseStats = ndvi_baseline.reduceRegion({
  reducer: ee.Reducer.mean()
    .combine({reducer2: ee.Reducer.min(), sharedInputs: true})
    .combine({reducer2: ee.Reducer.max(), sharedInputs: true}),
  geometry: roi, scale: 30, maxPixels: 1e9
});
print('NDVI Baseline mean / min / max:', ndviBaseStats);

print('');
print('--- NDBI BASELINE STATS (2013–2016) ---');
var ndbiBaseStats = ndbi_baseline.reduceRegion({
  reducer: ee.Reducer.mean()
    .combine({reducer2: ee.Reducer.min(), sharedInputs: true})
    .combine({reducer2: ee.Reducer.max(), sharedInputs: true}),
  geometry: roi, scale: 30, maxPixels: 1e9
});
print('NDBI Baseline mean / min / max:', ndbiBaseStats);

print('');
print('--- NDVI CHANGE STATS (2024 minus 2013–2016) ---');
var ndviChangeStats = ndvi_change.reduceRegion({
  reducer: ee.Reducer.mean()
    .combine({reducer2: ee.Reducer.stdDev(), sharedInputs: true})
    .combine({reducer2: ee.Reducer.min(),    sharedInputs: true})
    .combine({reducer2: ee.Reducer.max(),    sharedInputs: true}),
  geometry: roi, scale: 30, maxPixels: 1e9
});
print('NDVI Change mean / stdDev / min / max:', ndviChangeStats);
print('Negative mean = net vegetation decline since 2013–2016 (urbanisation)');
print('Positive mean = net greening (unlikely for urban corridor)');

print('');
print('--- NDBI CHANGE STATS (2024 minus 2013–2016) ---');
var ndbiChangeStats = ndbi_change.reduceRegion({
  reducer: ee.Reducer.mean()
    .combine({reducer2: ee.Reducer.stdDev(), sharedInputs: true})
    .combine({reducer2: ee.Reducer.min(),    sharedInputs: true})
    .combine({reducer2: ee.Reducer.max(),    sharedInputs: true}),
  geometry: roi, scale: 30, maxPixels: 1e9
});
print('NDBI Change mean / stdDev / min / max:', ndbiChangeStats);
print('Positive mean = net built-up expansion since 2013–2016 (urbanisation)');

// Fraction of ROI with NDBI increase
var builtUpExpansion = ndbi_change.gt(0).reduceRegion({
  reducer: ee.Reducer.mean(), geometry: roi, scale: 30, maxPixels: 1e9
});
print('');
print('Fraction of ROI with NDBI increase (built-up growth):', builtUpExpansion);
print('Expected: > 0.40 for rapidly urbanising corridor');

// Fraction with NDVI decline
var vegetationLoss = ndvi_change.lt(0).reduceRegion({
  reducer: ee.Reducer.mean(), geometry: roi, scale: 30, maxPixels: 1e9
});
print('Fraction of ROI with NDVI decline (vegetation loss):', vegetationLoss);
print('Expected: > 0.40 for rapidly urbanising corridor');

// ── STEP 5: MAP VISUALISATION ─────────────────────────────────────────
Map.centerObject(roi, 13);

var palNDVI     = {min:-0.1, max:0.6,  palette:['#d73027','#fee08b','#1a9850']};
var palNDBI     = {min:-0.3, max:0.5,  palette:['#1a9850','#ffffbf','#d73027']};
// Change palettes: brown=decline/loss, white=no change, green/blue=increase
var palNDVIchg  = {min:-0.2, max:0.2,
  palette:['#8c510a','#d8b365','#f6eff3','#35978f','#01665e']};
var palNDBIchg  = {min:-0.2, max:0.2,
  palette:['#01665e','#35978f','#f6eff3','#d8b365','#8c510a']};

Map.addLayer(ndvi_baseline, palNDVI,    'NDVI Baseline 2013–2016');
Map.addLayer(ndvi_2024,     palNDVI,    'NDVI Current 2024');
Map.addLayer(ndvi_change,   palNDVIchg, 'NDVI Change 2024 vs 2013–2016 (brown=loss) — Fig 6a');

Map.addLayer(ndbi_baseline, palNDBI,    'NDBI Baseline 2013–2016');
Map.addLayer(ndbi_2024,     palNDBI,    'NDBI Current 2024');
Map.addLayer(ndbi_change,   palNDBIchg, 'NDBI Change 2024 vs 2013–2016 (brown=growth) — Fig 6b');

// ── STEP 6: EXPORTS ───────────────────────────────────────────────────
Export.image.toDrive({
  image:       ndvi_baseline,
  description: 'NDVI_Baseline_' + selectedCity,
  folder:      'Surface_UHI',
  scale:       30, region: roi, maxPixels: 1e9, fileFormat: 'GeoTIFF'
});

Export.image.toDrive({
  image:       ndbi_baseline,
  description: 'NDBI_Baseline_' + selectedCity,
  folder:      'Surface_UHI',
  scale:       30, region: roi, maxPixels: 1e9, fileFormat: 'GeoTIFF'
});

Export.image.toDrive({
  image:       ndvi_change,
  description: 'NDVI_Change_' + selectedCity,
  folder:      'Surface_UHI',
  scale:       30, region: roi, maxPixels: 1e9, fileFormat: 'GeoTIFF'
});

Export.image.toDrive({
  image:       ndbi_change,
  description: 'NDBI_Change_' + selectedCity,
  folder:      'Surface_UHI',
  scale:       30, region: roi, maxPixels: 1e9, fileFormat: 'GeoTIFF'
});

print('');
print('--- EXPORT TASKS CREATED ---');
print('4 tasks queued for: ' + selectedCity);
print('CHECK STATS ABOVE — no strict pass/fail for change maps');
print('Report NDVI change mean and NDBI change mean before exporting');
print('');
print('Expected files in Surface_UHI:');
print('  NDVI_Baseline_' + selectedCity + '.tif');
print('  NDBI_Baseline_' + selectedCity + '.tif');
print('  NDVI_Change_'   + selectedCity + '.tif');
print('  NDBI_Change_'   + selectedCity + '.tif');