// ==========================================================================
// 04b_regression_slope_se.js
// Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
// --------------------------------------------------------------------------
// Purpose : Standard error of the LST-NDVI slope from the same regression
//           as 04a: prints beta, intercept, n, Sxx, residual sum of squares,
//           SE(beta) and R2. This is the pixel-level OLS standard error and
//           does not account for spatial autocorrelation.
// Output  : Console only.
// Used in : Table 8
// Run     : Once per city (edit the CONFIG block).
// ==========================================================================

// ── CONFIG — change these 3 lines only between runs ──────────────────
// var CITY_NAME = 'Tirupati';
// var ROI = ee.Geometry.Rectangle([79.3727, 13.5836, 79.4657, 13.6740]);
// var applyElevMask = true;    // true for Tirupati only

// var CITY_NAME = 'Chittoor';
//           var ROI = ee.Geometry.Rectangle([79.0538, 13.1720, 79.1468, 13.2624]);
//           var applyElevMask = false;
var CITY_NAME = 'Puttur';
          var ROI = ee.Geometry.Rectangle([79.5012, 13.3976, 79.5942, 13.4880]);
          var applyElevMask = false;
// ─────────────────────────────────────────────────────────────────────

var W_LST  = 0.344;
var W_NDBI = 0.316;
var W_NDVI = 0.333;
var W_NDWI = 0.007;

var REFL_SCALE  = 0.0000275;
var REFL_OFFSET = -0.2;

var L8L9 = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
  .merge(ee.ImageCollection('LANDSAT/LC09/C02/T1_L2'));

function makeComposite(collection, roi) {
  var median = collection.median().clip(roi);

  var lst = median.select('ST_B10')
    .multiply(0.00341802).add(149).subtract(273.15)
    .rename('LST');

  var scaled = median.select(['SR_B3', 'SR_B4', 'SR_B5', 'SR_B6'])
    .multiply(REFL_SCALE).add(REFL_OFFSET);

  var ndvi = scaled.normalizedDifference(['SR_B5', 'SR_B4']).rename('NDVI');
  var ndbi = scaled.normalizedDifference(['SR_B6', 'SR_B5']).rename('NDBI');
  var ndwi = scaled.normalizedDifference(['SR_B3', 'SR_B6']).rename('NDWI');

  var mask = lst.gte(20).and(lst.lte(60));

  return ee.Image.cat([lst, ndvi, ndbi, ndwi]).updateMask(mask);
}

function normalise(band, roi) {
  var bname = band.bandNames().get(0);
  var stats = band.reduceRegion({
    reducer: ee.Reducer.minMax(),
    geometry: roi, scale: 30, maxPixels: 1e9
  });
  var mn = ee.Number(stats.get(ee.String(bname).cat('_min')));
  var mx = ee.Number(stats.get(ee.String(bname).cat('_max')));
  return band.subtract(mn).divide(mx.subtract(mn));
}

function computeUTSI(comp, roi) {
  var lst_n  = normalise(comp.select('LST'),  roi);
  var ndbi_n = normalise(comp.select('NDBI'), roi);
  var ndvi_n = normalise(comp.select('NDVI'), roi);
  var ndwi_n = normalise(comp.select('NDWI'), roi);

  return lst_n.multiply(W_LST)
    .add(ndbi_n.multiply(W_NDBI))
    .subtract(ndvi_n.multiply(W_NDVI))
    .subtract(ndwi_n.multiply(W_NDWI))
    .rename('UTSI');
}

// ── CURRENT COMPOSITE: April–June 2024 ───────────────────────────────
var currentCol = L8L9
  .filterBounds(ROI)
  .filterDate('2024-04-01', '2024-06-30')
  .filter(ee.Filter.lt('CLOUD_COVER', 20));

print('=== Regression slope and SE —', CITY_NAME, '===');
print('2024 scene count:', currentCol.size());
print('Expected — Tirupati: 9 | Chittoor: 5 | Puttur: 14');

var currentComp = makeComposite(currentCol, ROI);
var lstCurrent  = currentComp.select('LST');
var ndviCurrent = currentComp.select('NDVI');
var utsiCurrent = computeUTSI(currentComp, ROI);

// ── LIVE BETA REGRESSION — per-pixel linear fit ──
var lstForBeta  = lstCurrent;
var ndviForBeta = ndviCurrent;

if (applyElevMask) {
  var srtm     = ee.Image('USGS/SRTMGL1_003');
  var elevMask = srtm.lt(300);
  lstForBeta   = lstCurrent.updateMask(elevMask);
  ndviForBeta  = ndviCurrent.updateMask(elevMask);
  print('Elevation mask applied (<300m) for beta regression — Tirupati only');
}

var betaResult = ndviForBeta.addBands(lstForBeta).reduceRegion({
  reducer:   ee.Reducer.linearFit(),
  geometry:  ROI,
  scale:     30,
  maxPixels: 1e9
});
var beta = ee.Number(betaResult.get('scale'));

print('');
print('--- LIVE BETA REGRESSION (this run) ---');
print('Beta (dLST/dNDVI, °C per NDVI unit):', beta);


// ── SE INPUTS (same pixels as the beta fit) ──────────────────────────
var b = ee.Number(betaResult.get('scale'));
var a = ee.Number(betaResult.get('offset'));
var both = ndviForBeta.mask().and(lstForBeta.mask());
var x = ndviForBeta.updateMask(both).rename('x');
var y = lstForBeta.updateMask(both).rename('y');
var resid = y.subtract(x.multiply(b).add(a)).rename('r');

var cnt = x.reduceRegion({reducer: ee.Reducer.count(), geometry: ROI, scale: 30, maxPixels: 1e9}).get('x');
var xs  = x.reduceRegion({reducer: ee.Reducer.variance(), geometry: ROI, scale: 30, maxPixels: 1e9}).get('x');
var rss = resid.pow(2).reduceRegion({reducer: ee.Reducer.sum(), geometry: ROI, scale: 30, maxPixels: 1e9}).get('r');
var yv  = y.reduceRegion({reducer: ee.Reducer.variance(), geometry: ROI, scale: 30, maxPixels: 1e9}).get('y');

var n   = ee.Number(cnt);
var Sxx = n.multiply(ee.Number(xs));              // population variance x n
var Syy = n.multiply(ee.Number(yv));
var se  = ee.Number(rss).divide(n.subtract(2)).divide(Sxx).sqrt();
var r2  = ee.Number(1).subtract(ee.Number(rss).divide(Syy));

print('--- SLOPE STANDARD ERROR INPUTS ---');
print('beta (slope):', b);
print('intercept:', a);
print('n pixels used:', n);
print('Sxx:', Sxx);
print('RSS:', rss);
print('SE(beta), naive pixel-level:', se);
print('R2:', r2);
print('Gates for beta: Tirupati -10.33 | Chittoor -8.72 | Puttur -7.00 (04a)');
