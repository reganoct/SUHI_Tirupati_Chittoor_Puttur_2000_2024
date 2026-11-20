// ==========================================================================
// 04c_regression_standalone.js
// Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
// --------------------------------------------------------------------------
// Purpose : Stand-alone LST-NDVI regression on scaled NDVI, run separately
//           from the UTSI and cooling computation.
// Output  : Console only.
// Used in : Section 4.5 (earlier stand-alone values -10.42, -8.66, -7.47)
// Run     : Once per city (edit the CONFIG block).
// ==========================================================================

// ── CONFIG — change these 3 lines only between runs ──────────────────
// var selectedCity  = 'Tirupati';
// var roi = ee.Geometry.Rectangle([79.3727, 13.5836, 79.4657, 13.6740]);
// var applyElevMask = true;    // true for Tirupati only
// var selectedCity = 'Chittoor';
//           var roi = ee.Geometry.Rectangle([79.0538, 13.1720, 79.1468, 13.2624]);
//           var applyElevMask = false;
  var selectedCity = 'Puttur';
          var roi = ee.Geometry.Rectangle([79.5012, 13.3976, 79.5942, 13.4880]);
          var applyElevMask = false;
// ─────────────────────────────────────────────────────────────────────

var qcYear    = 2024;
var startDate = qcYear + '-04-01';
var endDate   = qcYear + '-06-30';

var REFL_SCALE  = 0.0000275;
var REFL_OFFSET = -0.2;

print('=== Stand-alone regression: ' + selectedCity + ' ' + qcYear + ' ===');

var landsatCol = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
  .merge(ee.ImageCollection('LANDSAT/LC09/C02/T1_L2'))
  .filterBounds(roi)
  .filterDate(startDate, endDate)
  .filter(ee.Filter.lt('CLOUD_COVER', 20))
  .map(function(img) {
    var lst = img.select('ST_B10')
                 .multiply(0.00341802).add(149).subtract(273.15)
                 .rename('LST');
    var scaled = img.select(['SR_B4','SR_B5'])
      .multiply(REFL_SCALE).add(REFL_OFFSET);
    var ndvi = scaled.normalizedDifference(['SR_B5', 'SR_B4']).rename('NDVI');
    return lst.addBands([ndvi]).copyProperties(img, ['system:time_start']);
  });

var composite = landsatCol.median().clip(roi);
var qcLST  = composite.select('LST');
var qcNDVI = composite.select('NDVI');

var lstForBeta  = qcLST;
var ndviForBeta = qcNDVI;

if (applyElevMask) {
  var srtm     = ee.Image('USGS/SRTMGL1_003');
  var elevMask = srtm.lt(300);
  lstForBeta   = qcLST.updateMask(elevMask);
  ndviForBeta  = qcNDVI.updateMask(elevMask);
  print('Elevation mask applied (<300m)');
}

var betaResult = ndviForBeta.addBands(lstForBeta).reduceRegion({
  reducer:   ee.Reducer.linearFit(),
  geometry:  roi,
  scale:     30,
  maxPixels: 1e9
});

// print('');
// print('--- BETA REGRESSION, PROPERLY SCALED NDVI ---');
// print('Beta (dLST/dNDVI, °C per NDVI unit):', betaResult.get('scale'));
// print('Intercept (LST at NDVI = 0):', betaResult.get('offset'));

// ── Option B: capture n, RSS, NDVI variance for SE computation ──
var ndviLst = ndviForBeta.addBands(lstForBeta);

var nPixels = ndviLst.select('NDVI').reduceRegion({
  reducer: ee.Reducer.count(),
  geometry: roi, scale: 30, maxPixels: 1e9
}).get('NDVI');

var ndviVariance = ndviForBeta.reduceRegion({
  reducer: ee.Reducer.variance(),
  geometry: roi, scale: 30, maxPixels: 1e9
}).get('NDVI');

// Predicted LST = intercept + beta * NDVI; residual = actual - predicted
var predicted = ndviForBeta.multiply(ee.Number(betaResult.get('scale')))
  .add(ee.Number(betaResult.get('offset')));
var residuals = lstForBeta.subtract(predicted);
var rss = residuals.pow(2).reduceRegion({
  reducer: ee.Reducer.sum(),
  geometry: roi, scale: 30, maxPixels: 1e9
}).get('LST');

print('');
print('--- OPTION B: VALUES FOR SE COMPUTATION ---');
print('n (pixel count):', nPixels);
print('NDVI variance:', ndviVariance);
print('RSS (residual sum of squares):', rss);