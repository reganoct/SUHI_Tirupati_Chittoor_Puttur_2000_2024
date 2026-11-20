// ==========================================================================
// 04a_utsi_regression_cooling.js
// Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
// --------------------------------------------------------------------------
// Purpose : 2024 LST-NDVI regression (beta, fitted live with linearFit; a
//           < 300 m elevation mask is applied for Tirupati) and the cooling
//           surface for a 20 % NDVI increase.
// Weights : UTSI = 0.344 LST + 0.316 NDBI - 0.333 NDVI - 0.007 MNDWI
// Output  : LST_Current, LST_Cooling and UTSI rasters (Drive export).
//           The UTSI rasters here use per-composite normalisation and are
//           not used in the paper; Table 5 and Figs 4-5 come from 04d.
// Used in : Table 8, Figure 7, Section 4.5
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

print('=== UTSI, regression and cooling —', CITY_NAME, '===');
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

// ── BASELINE COMPOSITE: 2013–2022, L8/L9 sensor-consistent ───────────
var baselineCol = L8L9
  .filterBounds(ROI)
  .filter(ee.Filter.calendarRange(4, 6, 'month'))
  .filter(ee.Filter.calendarRange(2013, 2022, 'year'))
  .filter(ee.Filter.lt('CLOUD_COVER', 20));

print('Baseline scene count (2013–2022):', baselineCol.size());

var baselineComp = makeComposite(baselineCol, ROI);
var utsiBaseline = computeUTSI(baselineComp, ROI);

var utsiChange = utsiCurrent.subtract(utsiBaseline).rename('UTSI_Change');

// ── LST COOLING: +20% NDVI scenario, using LIVE beta ──────────────────
var lstCooling = ndviCurrent
  .multiply(beta.abs())
  .multiply(0.20)
  .rename('LST_Cooling');

print('');
print('--- UTSI CURRENT STATS (compare against manuscript Table 5) ---');
var utsiStats = utsiCurrent.reduceRegion({
  reducer: ee.Reducer.mean()
    .combine({reducer2: ee.Reducer.stdDev(), sharedInputs: true})
    .combine({reducer2: ee.Reducer.max(),    sharedInputs: true}),
  geometry: ROI, scale: 30, maxPixels: 1e9
});
print('UTSI mean / stdDev / max:', utsiStats);

print('');
print('--- LST COOLING STATS ---');
var coolingStats = lstCooling.reduceRegion({
  reducer: ee.Reducer.mean()
    .combine({reducer2: ee.Reducer.max(), sharedInputs: true}),
  geometry: ROI, scale: 30, maxPixels: 1e9
});
print('LST Cooling mean / max (°C):', coolingStats);

print('');
print('--- UTSI CHANGE STATS ---');
var utsiChangeStats = utsiChange.reduceRegion({
  reducer: ee.Reducer.mean()
    .combine({reducer2: ee.Reducer.min(), sharedInputs: true})
    .combine({reducer2: ee.Reducer.max(), sharedInputs: true}),
  geometry: ROI, scale: 30, maxPixels: 1e9
});
print('UTSI Change mean / min / max:', utsiChangeStats);

// ── EXPORTS ──
Export.image.toDrive({
  image: lstCurrent, description: 'LST_Current_' + CITY_NAME + '_SCALED_LiveBeta',
  folder: 'SUHI_outputs', region: ROI, scale: 30, crs: 'EPSG:32644',
  maxPixels: 1e9, fileFormat: 'GeoTIFF'
});
Export.image.toDrive({
  image: lstCooling, description: 'LST_Cooling_' + CITY_NAME + '_SCALED_LiveBeta',
  folder: 'SUHI_outputs', region: ROI, scale: 30, crs: 'EPSG:32644',
  maxPixels: 1e9, fileFormat: 'GeoTIFF'
});
Export.image.toDrive({
  image: utsiCurrent, description: 'UTSI_Current_' + CITY_NAME + '_SCALED_LiveBeta',
  folder: 'SUHI_outputs', region: ROI, scale: 30, crs: 'EPSG:32644',
  maxPixels: 1e9, fileFormat: 'GeoTIFF'
});
Export.image.toDrive({
  image: utsiBaseline, description: 'UTSI_Baseline_' + CITY_NAME + '_SCALED_LiveBeta',
  folder: 'SUHI_outputs', region: ROI, scale: 30, crs: 'EPSG:32644',
  maxPixels: 1e9, fileFormat: 'GeoTIFF'
});
Export.image.toDrive({
  image: utsiChange, description: 'UTSI_Change_' + CITY_NAME + '_SCALED_LiveBeta',
  folder: 'SUHI_outputs', region: ROI, scale: 30, crs: 'EPSG:32644',
  maxPixels: 1e9, fileFormat: 'GeoTIFF'
});

print('');
print('5 export tasks created for', CITY_NAME);
print('Check the statistics above before running the export tasks.');