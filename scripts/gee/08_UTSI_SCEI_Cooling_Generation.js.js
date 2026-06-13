// ============================================================
// 08_UTSI_SCEI_Cooling_Generation.js
// Surface UHI Study — Tirupati–Chittoor–Puttur Corridor
// ============================================================
// Generates per-city GeoTIFF outputs:
//   LST_Current_[City].tif        — April-June 2024 LST
//   LST_Cooling_[City].tif        — +20% NDVI cooling potential
//   UTSI_Current_[City].tif       — 2024 UTSI composite
//   UTSI_Baseline_[City].tif      — 2013-2022 L8/L9 baseline
//   UTSI_Change_[City].tif        — current minus baseline
//   SCEI_[City].tif               — spatial cooling efficiency
//
// CORRECTIONS APPLIED (vs. previous version):
//   1. MNDWI (Xu 2006) replaces McFeeters (1996) NDWI
//      L8/L9: normalizedDifference(['SR_B3','SR_B6'])
//   2. All spectral indices from RAW unscaled bands
//   3. PCA weights updated from pooled 12-year L8/L9 sample
//      (100,679 pixels, 2013-2024) rather than single-year
//   4. No Object.assign — explicit export parameters
//
// CONFIRMED PCA WEIGHTS (Script 03_PCA_Weights.py):
//   w_LST  = 0.303   w_NDBI = 0.322
//   w_NDVI = 0.241   w_MNDWI = 0.135
//   PC1 explains 59.8% variance (city range 59.6-62.0%)
//
// CONFIRMED BETA VALUES (OLS regression, elevation-masked):
//   Tirupati: -10.69 degC/NDVI unit
//   Chittoor: -11.39 degC/NDVI unit
//   Puttur  :  -9.34 degC/NDVI unit
//
// CONFIG: Change CITY_NAME and ROI between runs.
// ============================================================

// ── CONFIG ───────────────────────────────────────────────────
var CITY_NAME = 'Tirupati';
var ROI = ee.Geometry.Rectangle([79.3727, 13.5836, 79.4657, 13.6740]);

// Chittoor: ee.Geometry.Rectangle([79.0538, 13.1720, 79.1468, 13.2624])
// Puttur  : ee.Geometry.Rectangle([79.5012, 13.3976, 79.5942, 13.4880])

// ── CONFIRMED VALUES — DO NOT CHANGE ─────────────────────────
var W_LST  = 0.303;
var W_NDBI = 0.322;
var W_NDVI = 0.241;
var W_NDWI = 0.135;

var BETA = { Tirupati: -10.69, Chittoor: -11.39, Puttur: -9.34 };
var beta = BETA[CITY_NAME];

print('City:', CITY_NAME);
print('Beta (degC/NDVI unit):', beta);
print('UTSI weights: LST=' + W_LST + ' NDBI=' + W_NDBI +
      ' NDVI=' + W_NDVI + ' MNDWI=' + W_NDWI);

// ── COLLECTION ───────────────────────────────────────────────
var L8L9 = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
  .merge(ee.ImageCollection('LANDSAT/LC09/C02/T1_L2'));

// ── COMPOSITE FUNCTION ────────────────────────────────────────
// All spectral indices from RAW unscaled bands.
// Only LST uses the C2L2 thermal scale factor.
function makeComposite(collection, roi) {
  var median = collection.median().clip(roi);

  // LST in degrees Celsius
  var lst = median.select('ST_B10')
    .multiply(0.00341802).add(149).subtract(273.15)
    .rename('LST');

  // NDVI: (NIR - Red) / (NIR + Red)
  var ndvi = median.normalizedDifference(['SR_B5', 'SR_B4'])
    .rename('NDVI');

  // NDBI: (SWIR1 - NIR) / (SWIR1 + NIR)
  var ndbi = median.normalizedDifference(['SR_B6', 'SR_B5'])
    .rename('NDBI');

  // MNDWI: Xu (2006) — (Green - SWIR1) / (Green + SWIR1)
  // L8/L9: Green = SR_B3, SWIR1 = SR_B6
  // Independent of NDBI — verified: MNDWI + NDBI is NOT zero
  var mndwi = median.normalizedDifference(['SR_B3', 'SR_B6'])
    .rename('NDWI');

  var mask = lst.gte(20).and(lst.lte(60));
  return ee.Image([lst, ndvi, ndbi, mndwi]).updateMask(mask);
}

// ── NORMALISATION ─────────────────────────────────────────────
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

// ── UTSI COMPOSITE ────────────────────────────────────────────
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

// ── CURRENT COMPOSITE: April-June 2024 ───────────────────────
var currentCol = L8L9
  .filterBounds(ROI)
  .filterDate('2024-04-01', '2024-06-30')
  .filter(ee.Filter.lt('CLOUD_COVER', 20));

print('2024 scene count:', currentCol.size());
print('Expected: Tirupati=9, Chittoor=5, Puttur=14');

var currentComp = makeComposite(currentCol, ROI);
var lstCurrent  = currentComp.select('LST');
var ndviCurrent = currentComp.select('NDVI');
var utsiCurrent = computeUTSI(currentComp, ROI);

// ── BASELINE COMPOSITE: 2013-2022 (L8/L9 only) ───────────────
var baselineCol = L8L9
  .filterBounds(ROI)
  .filter(ee.Filter.calendarRange(4, 6, 'month'))
  .filter(ee.Filter.calendarRange(2013, 2022, 'year'))
  .filter(ee.Filter.lt('CLOUD_COVER', 20));

print('Baseline scene count (2013-2022):', baselineCol.size());

var baselineComp = makeComposite(baselineCol, ROI);
var utsiBaseline = computeUTSI(baselineComp, ROI);

// ── UTSI CHANGE ───────────────────────────────────────────────
var utsiChange = utsiCurrent.subtract(utsiBaseline)
  .rename('UTSI_Change');

// ── LST COOLING: +20% NDVI SCENARIO ─────────────────────────
// LST_Cooling = |beta| * NDVI * 0.20
// Beta from OLS regression (elevation-masked for Tirupati).
// Not affected by MNDWI correction — NDVI and beta unchanged.
var lstCooling = ndviCurrent
  .multiply(Math.abs(beta))
  .multiply(0.20)
  .rename('LST_Cooling');

// ── SCEI ──────────────────────────────────────────────────────
var scei = lstCooling
  .divide(utsiCurrent.add(0.01))
  .rename('SCEI');

// ── CONSOLE VERIFICATION ─────────────────────────────────────
print('--- INDEX MEANS (2024) ---');
print('LST mean/max:', currentComp.select('LST').reduceRegion({
  reducer: ee.Reducer.mean().combine(ee.Reducer.max(),'',true),
  geometry: ROI, scale: 30, maxPixels: 1e9
}));
print('NDVI mean:', ndviCurrent.reduceRegion({
  reducer: ee.Reducer.mean(), geometry: ROI, scale: 30, maxPixels: 1e9
}));
print('NDBI mean:', currentComp.select('NDBI').reduceRegion({
  reducer: ee.Reducer.mean(), geometry: ROI, scale: 30, maxPixels: 1e9
}));
print('MNDWI mean:', currentComp.select('NDWI').reduceRegion({
  reducer: ee.Reducer.mean(), geometry: ROI, scale: 30, maxPixels: 1e9
}));
print('UTSI mean/max:', utsiCurrent.reduceRegion({
  reducer: ee.Reducer.mean().combine(ee.Reducer.max(),'',true),
  geometry: ROI, scale: 30, maxPixels: 1e9
}));
print('LST Cooling mean/max:', lstCooling.reduceRegion({
  reducer: ee.Reducer.mean().combine(ee.Reducer.max(),'',true),
  geometry: ROI, scale: 30, maxPixels: 1e9
}));

// ── MAP ───────────────────────────────────────────────────────
Map.centerObject(ROI, 13);
Map.addLayer(lstCurrent,
  {min:33,max:52,palette:['blue','cyan','green','yellow','orange','red']},
  'LST Current 2024');
Map.addLayer(currentComp.select('NDWI'),
  {min:-0.3,max:0.1,palette:['red','white','blue']},
  'MNDWI 2024');
Map.addLayer(utsiCurrent,
  {min:0,max:0.5,palette:['blue','cyan','yellow','orange','red']},
  'UTSI 2024');
Map.addLayer(utsiChange,
  {min:-0.15,max:0.15,palette:['blue','white','red']},
  'UTSI Change');
Map.addLayer(lstCooling,
  {min:0,max:1.1,palette:['white','lightgreen','darkgreen']},
  'LST Cooling');

// ── EXPORTS ───────────────────────────────────────────────────
Export.image.toDrive({
  image: lstCurrent, description: 'LST_Current_' + CITY_NAME,
  folder: 'Surface_UHI', region: ROI,
  scale: 30, crs: 'EPSG:32644', maxPixels: 1e9,
  fileFormat: 'GeoTIFF'
});
Export.image.toDrive({
  image: lstCooling, description: 'LST_Cooling_' + CITY_NAME,
  folder: 'Surface_UHI', region: ROI,
  scale: 30, crs: 'EPSG:32644', maxPixels: 1e9,
  fileFormat: 'GeoTIFF'
});
Export.image.toDrive({
  image: utsiCurrent, description: 'UTSI_Current_' + CITY_NAME,
  folder: 'Surface_UHI', region: ROI,
  scale: 30, crs: 'EPSG:32644', maxPixels: 1e9,
  fileFormat: 'GeoTIFF'
});
Export.image.toDrive({
  image: utsiBaseline, description: 'UTSI_Baseline_' + CITY_NAME,
  folder: 'Surface_UHI', region: ROI,
  scale: 30, crs: 'EPSG:32644', maxPixels: 1e9,
  fileFormat: 'GeoTIFF'
});
Export.image.toDrive({
  image: utsiChange, description: 'UTSI_Change_' + CITY_NAME,
  folder: 'Surface_UHI', region: ROI,
  scale: 30, crs: 'EPSG:32644', maxPixels: 1e9,
  fileFormat: 'GeoTIFF'
});
Export.image.toDrive({
  image: scei, description: 'SCEI_' + CITY_NAME,
  folder: 'Surface_UHI', region: ROI,
  scale: 30, crs: 'EPSG:32644', maxPixels: 1e9,
  fileFormat: 'GeoTIFF'
});

print('6 export tasks created for', CITY_NAME);
print('Run Tasks tab -> click RUN for each task.');
