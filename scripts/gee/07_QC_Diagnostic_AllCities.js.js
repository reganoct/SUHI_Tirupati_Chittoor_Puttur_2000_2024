// =====================================================================
// SCRIPT 7 FINAL: QC DIAGNOSTIC — ALL THREE CITIES
// =====================================================================
// PURPOSE : Pre-analysis QC check confirming data quality for each
//           city before Mann-Kendall trend analysis (Script 8).
//           Reports scene count, pixel count, index correlations,
//           beta regression, and cooling potential preview.
//
// FIXES FROM PREVIOUS VERSION:
//   1. CONFIG block added — clean city switching
//   2. L8+L9 merged (was L9 only — misses 2013–2018 L8 scenes)
//   3. Cloud filter corrected to 20% (was 30%)
//   4. Elevation mask made conditional — only applied for Tirupati
//   5. Beta hardcoded from confirmed Script 7 values for consistency
//
// HOW TO RUN:
//   Change 3 lines in CONFIG block. Run 3 times (once per city).
//   No export tasks — QC diagnostic only.
// =====================================================================

// ── CONFIG — change these 3 lines only between runs ──────────────────
// var selectedCity  = 'Tirupati';
// var roi = ee.Geometry.Rectangle([79.3727, 13.5836, 79.4657, 13.6740]);
// var applyElevMask = true;    // true for Tirupati only — false for Chittoor/Puttur

// Chittoor : var selectedCity = 'Chittoor';
//             var roi = ee.Geometry.Rectangle([79.0538, 13.1720, 79.1468, 13.2624]);
//             var applyElevMask = false;
Puttur   : var selectedCity = 'Puttur';
            var roi = ee.Geometry.Rectangle([79.5012, 13.3976, 79.5942, 13.4880]);
            var applyElevMask = false;
//─────────────────────────────────────────────────────────────────────

var qcYear    = 2024;
var startDate = qcYear + '-04-01';
var endDate   = qcYear + '-06-30';

print('=== SCRIPT 7 FINAL: QC DIAGNOSTIC FOR ' + selectedCity + ' ' + qcYear + ' ===');

// ── STEP 1: BUILD LANDSAT COLLECTION (L8+L9) ─────────────────────────
// FIX: L8+L9 merged — was L9 only which misses 2013–2018 L8 scenes
// Cloud filter 20% — matches Scripts 2–6
var landsatCol = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
  .merge(ee.ImageCollection('LANDSAT/LC09/C02/T1_L2'))
  .filterBounds(roi)
  .filterDate(startDate, endDate)
  .filter(ee.Filter.lt('CLOUD_COVER', 20))
  .map(function(img) {
    var lst  = img.select('ST_B10')
                 .multiply(0.00341802).add(149).subtract(273.15)
                 .rename('LST');
    var ndvi = img.normalizedDifference(['SR_B5', 'SR_B4']).rename('NDVI');
    var ndbi = img.normalizedDifference(['SR_B6', 'SR_B5']).rename('NDBI');
    var ndwi = img.normalizedDifference(['SR_B3', 'SR_B5']).rename('NDWI');
    return lst.addBands([ndvi, ndbi, ndwi])
      .copyProperties(img, ['system:time_start']);
  });

// ── STEP 2: SCENE COUNT ───────────────────────────────────────────────
var sceneCount = landsatCol.size();
print('Scene count (L8+L9, cloud < 20%):', sceneCount);
print('Expected — Tirupati: 9  |  Chittoor: 5  |  Puttur: 14');
print('Minimum required: 2 (below 2 = exclude year from MK trend)');

// ── STEP 3: MEDIAN COMPOSITE ──────────────────────────────────────────
var composite = landsatCol.median().clip(roi);
var qcLST  = composite.select('LST');
var qcNDVI = composite.select('NDVI');
var qcNDBI = composite.select('NDBI');
var qcNDWI = composite.select('NDWI');

// ── STEP 4: PIXEL COUNT ───────────────────────────────────────────────
print('');
print('--- PIXEL COUNT ---');
var pixelCount = composite.reduceRegion({
  reducer: ee.Reducer.count(), geometry: roi, scale: 30, maxPixels: 1e9
});
print('Pixels per band:', pixelCount);
print('All bands should be > 50,000 for 101 km² ROI at 30m');

// ── STEP 5: VALID LST PIXELS (20–60°C) ───────────────────────────────
var validLST   = qcLST.updateMask(qcLST.gte(20).and(qcLST.lte(60)));
var validCount = validLST.reduceRegion({
  reducer: ee.Reducer.count(), geometry: roi, scale: 30, maxPixels: 1e9
});
print('Valid LST pixels (20–60°C):', validCount);
print('Should be > 50,000');

// ── STEP 6: INDEX CORRELATIONS ────────────────────────────────────────
print('');
print('--- INDEX CORRELATIONS ---');
var lstNdviCorr = qcLST.addBands(qcNDVI).reduceRegion({
  reducer: ee.Reducer.pearsonsCorrelation(),
  geometry: roi, scale: 30, maxPixels: 1e9
});
print('LST vs NDVI Pearson R:', lstNdviCorr.get('correlation'));
print('Expected: negative (−0.3 to −0.7)');

var lstNdbiCorr = qcLST.addBands(qcNDBI).reduceRegion({
  reducer: ee.Reducer.pearsonsCorrelation(),
  geometry: roi, scale: 30, maxPixels: 1e9
});
print('LST vs NDBI Pearson R:', lstNdbiCorr.get('correlation'));
print('Expected: positive (+0.3 to +0.7)');

// ── STEP 7: ELEVATION MASK — TIRUPATI ONLY ───────────────────────────
var lstForBeta  = qcLST;
var ndviForBeta = qcNDVI;

if (applyElevMask) {
  var srtm     = ee.Image('USGS/SRTMGL1_003');
  var elevMask = srtm.lt(300);
  lstForBeta   = qcLST.updateMask(elevMask);
  ndviForBeta  = qcNDVI.updateMask(elevMask);

  var flatCount = lstForBeta.reduceRegion({
    reducer: ee.Reducer.count(), geometry: roi, scale: 30, maxPixels: 1e9
  });
  print('');
  print('--- ELEVATION MASK (Tirupati only — < 300m) ---');
  print('Flat terrain pixels for beta regression:', flatCount);
  print('Excludes Eastern Ghats foothills from regression');
  Map.addLayer(
    ee.Image(0).updateMask(elevMask.not()),
    {palette: ['yellow']},
    'Pixels > 300m elevation (masked from regression)'
  );
}

// ── STEP 8: BETA REGRESSION ───────────────────────────────────────────
print('');
print('--- BETA REGRESSION ---');
var betaResult = ndviForBeta.addBands(lstForBeta).reduceRegion({
  reducer:   ee.Reducer.linearFit(),
  geometry:  roi,
  scale:     30,
  maxPixels: 1e9
});
print('Beta (dLST/dNDVI, °C per NDVI unit):', betaResult.get('scale'));
print('Intercept (LST at NDVI = 0):', betaResult.get('offset'));
print('Confirmed Script 7 values: Tirupati −10.69 | Chittoor −11.39 | Puttur −9.34');

// ── STEP 9: INDEX SUMMARY STATISTICS ─────────────────────────────────
print('');
print('--- INDEX SUMMARY STATISTICS (full composite) ---');
var stats = composite.reduceRegion({
  reducer: ee.Reducer.mean()
    .combine({reducer2: ee.Reducer.max(),    sharedInputs: true})
    .combine({reducer2: ee.Reducer.min(),    sharedInputs: true})
    .combine({reducer2: ee.Reducer.stdDev(), sharedInputs: true}),
  geometry: roi, scale: 30, maxPixels: 1e9
});
print('LST / NDVI / NDBI / NDWI mean + stdDev + min + max:', stats);
print('Reference — Tirupati LST mean: 42.51°C | Chittoor: 40.88°C | Puttur: 42.62°C');

// ── STEP 10: COOLING POTENTIAL PREVIEW ───────────────────────────────
// Uses confirmed beta values from Script 7 — not regression output
var betaConfirmed = {Tirupati: -10.69, Chittoor: -11.39, Puttur: -9.34};
var betaValue     = ee.Number(betaConfirmed[selectedCity]);
var meanNDVI      = ee.Number(stats.get('NDVI_mean'));
var deltaNDVI     = meanNDVI.multiply(0.20);
var cooling       = betaValue.multiply(deltaNDVI).abs();

print('');
print('--- COOLING POTENTIAL PREVIEW ---');
print('Confirmed beta used:', betaValue);
print('Mean NDVI:', meanNDVI);
print('+20% delta NDVI:', deltaNDVI);
print('Cooling from +20% NDVI (°C):', cooling);
print('Expected: 0.35–0.55°C (consistent with Script 2 LST_Cooling exports)');

// ── STEP 11: MAP VISUALISATION ────────────────────────────────────────
Map.centerObject(roi, 13);
Map.addLayer(qcLST,  {min:30, max:52, palette:['blue','white','red']},    'LST (full composite)');
Map.addLayer(qcNDVI, {min:-0.1, max:0.5, palette:['red','white','green']},'NDVI');
Map.addLayer(qcNDBI, {min:-0.3, max:0.2, palette:['green','white','red']},'NDBI');
Map.addLayer(roi,    {color: 'FF0000'}, selectedCity + ' ROI');

print('');
print('=== QC COMPLETE FOR ' + selectedCity + ' ===');
print('If scene count >= 2 and valid pixels > 50,000 → data quality confirmed');
print('Record beta and cooling values — should match Script 2 LST_Cooling exports');
