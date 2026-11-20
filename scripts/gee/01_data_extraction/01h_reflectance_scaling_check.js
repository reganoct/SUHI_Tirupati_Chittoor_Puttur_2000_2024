// ==========================================================================
// 01h_reflectance_scaling_check.js
// Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
// --------------------------------------------------------------------------
// Purpose : Pixel-level comparison of NDVI and NDBI computed from raw
//           digital numbers and from scaled surface reflectance, showing that
//           the additive offset does not cancel in a normalised difference;
//           also reports the NDVI-NDBI correlation.
// Output  : Console only.
// Used in : Section 3.2
// Run     : Once per city (edit selectedCity).
// ==========================================================================

// ── CONFIG — edit between runs ──────────────────────────
var selectedCity  = 'Chittoor';
var roi = ee.Geometry.Rectangle([79.0538, 13.1720, 79.1468, 13.2624]);

//var tirupati = ee.Geometry.Rectangle([79.3727, 13.5836, 79.4657, 13.6740]);
// var chittoor = ee.Geometry.Rectangle([79.0538, 13.1720, 79.1468, 13.2624]);
// var puttur   = ee.Geometry.Rectangle([79.5012, 13.3976, 79.5942, 13.4880]);

var applyElevMask = false;
//─────────────────────────────────────────────────────────────────────

var qcYear    = 2024;
var startDate = qcYear + '-04-01';
var endDate   = qcYear + '-06-30';

print('=== SPECTRAL OFFSET + NDVI-NDBI CORRELATION DIAGNOSTIC: ' + selectedCity + ' ' + qcYear + ' ===');

// ── STEP 1: BUILD COMPOSITE — RAW DN INDICES (for comparison) ──
var landsatCol = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
  .merge(ee.ImageCollection('LANDSAT/LC09/C02/T1_L2'))
  .filterBounds(roi)
  .filterDate(startDate, endDate)
  .filter(ee.Filter.lt('CLOUD_COVER', 20))
  .map(function(img) {
    var lst = img.select('ST_B10')
                 .multiply(0.00341802).add(149).subtract(273.15)
                 .rename('LST');

    // RAW DN indices, for comparison with scaled reflectance
    var ndvi_raw = img.normalizedDifference(['SR_B5', 'SR_B4']).rename('NDVI_raw');
    var ndbi_raw = img.normalizedDifference(['SR_B6', 'SR_B5']).rename('NDBI_raw');
    var ndwi_raw = img.normalizedDifference(['SR_B3', 'SR_B5']).rename('NDWI_raw');

    // PROPERLY SCALED reflectance — Collection 2 official formula
    var scaled = img.select(['SR_B2','SR_B3','SR_B4','SR_B5','SR_B6'])
                   .multiply(0.0000275).add(-0.2);
    var ndvi_scaled = scaled.normalizedDifference(['SR_B5', 'SR_B4']).rename('NDVI_scaled');
    var ndbi_scaled = scaled.normalizedDifference(['SR_B6', 'SR_B5']).rename('NDBI_scaled');
    var ndwi_scaled = scaled.normalizedDifference(['SR_B3', 'SR_B5']).rename('NDWI_scaled');

    return lst.addBands([ndvi_raw, ndbi_raw, ndwi_raw,
                          ndvi_scaled, ndbi_scaled, ndwi_scaled])
      .copyProperties(img, ['system:time_start']);
  });

var composite = landsatCol.median().clip(roi);

// ── STEP 2: PIXEL-LEVEL DIFFERENCE — RAW vs SCALED ──
print('');
print('--- PIXEL-BASED OFFSET IMPACT ASSESSMENT ---');

var diffNDVI = composite.select('NDVI_scaled').subtract(composite.select('NDVI_raw')).rename('diff_NDVI');
var diffNDBI = composite.select('NDBI_scaled').subtract(composite.select('NDBI_raw')).rename('diff_NDBI');
var diffNDWI = composite.select('NDWI_scaled').subtract(composite.select('NDWI_raw')).rename('diff_NDWI');

var diffStats = diffNDVI.addBands([diffNDBI, diffNDWI]).reduceRegion({
  reducer: ee.Reducer.mean()
    .combine({reducer2: ee.Reducer.stdDev(), sharedInputs: true})
    .combine({reducer2: ee.Reducer.minMax(), sharedInputs: true}),
  geometry: roi, scale: 30, maxPixels: 1e9
});
print('Raw-minus-scaled difference, per index (mean/stdDev/min/max):', diffStats);

// Also report % relative difference — more interpretable than absolute
var pctDiffNDVI = diffNDVI.divide(composite.select('NDVI_scaled')).abs().multiply(100).rename('pctDiff_NDVI');
var pctStats = pctDiffNDVI.reduceRegion({
  reducer: ee.Reducer.mean().combine({reducer2: ee.Reducer.percentile([50,90]), sharedInputs: true}),
  geometry: roi, scale: 30, maxPixels: 1e9
});
print('NDVI % relative difference (raw vs scaled) — mean/median/90th pct:', pctStats);

// ── STEP 3: NDVI–NDBI CORRELATION ──
print('');
print('--- NDVI vs NDBI CORRELATION (UTSI double-counting check) ---');
print('Direct NDVI-NDBI relationship.');

var ndviNdbiCorr_raw = composite.select(['NDVI_raw','NDBI_raw']).reduceRegion({
  reducer: ee.Reducer.pearsonsCorrelation(),
  geometry: roi, scale: 30, maxPixels: 1e9
});
print('NDVI vs NDBI Pearson R (raw DN indices):', ndviNdbiCorr_raw.get('correlation'));

var ndviNdbiCorr_scaled = composite.select(['NDVI_scaled','NDBI_scaled']).reduceRegion({
  reducer: ee.Reducer.pearsonsCorrelation(),
  geometry: roi, scale: 30, maxPixels: 1e9
});
print('NDVI vs NDBI Pearson R (properly scaled):', ndviNdbiCorr_scaled.get('correlation'));
print('Interpretation guide: |R| > 0.7 = strong redundancy risk in PCA');
print('                       |R| < 0.4 = indices are meaningfully independent');

// ── STEP 4: VISUAL CHECK ────────────────────────────────────────────────
Map.centerObject(roi, 13);
Map.addLayer(diffNDVI, {min:-0.15, max:0.15, palette:['blue','white','red']}, 'NDVI diff (scaled - raw)');
Map.addLayer(roi, {color:'FF0000'}, selectedCity + ' ROI');

print('');
print('=== DIAGNOSTIC COMPLETE FOR ' + selectedCity + ' ===');
print('Run once per city (change the CONFIG block).');