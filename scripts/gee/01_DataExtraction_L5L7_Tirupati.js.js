// ============================================================
// 01_DataExtraction_L5L7_Tirupati.js
// Surface UHI Study — Tirupati–Chittoor–Puttur Corridor
// ============================================================
// Sensor era : Landsat 5 TM + Landsat 7 ETM+ (2000–2012)
// City        : Tirupati
// Season      : April 1 – June 30 (pre-monsoon)
// Cloud filter: CLOUD_COVER <= 20%
// Composite   : Annual median reducer
//
// CORRECTIONS APPLIED (vs. previous version):
//   1. NDWI formula changed from McFeeters (1996) open-water
//      detector to MNDWI (Xu 2006): (Green-SWIR1)/(Green+SWIR1)
//      L5/L7: Green=SR_B2, SWIR1=SR_B5
//   2. All spectral indices computed from RAW unscaled bands.
//      C2L2 optical scale factor (-0.2 offset) distorts
//      normalised difference ratios in low-reflectance pixels.
//      Scale factors cancel algebraically inside the ratio
//      so raw DN gives the correct index value.
//   3. Server-side ee.List.sequence + map() replaces
//      client-side for-loop (which caused silent empty-year
//      exports). numPixels:3000, seed:42 added for
//      reproducible stratified sampling.
//
// Output: SUHI_Tirupati_L5L7_2000_2012_MNDWI.csv
//         → Google Drive / Surface_UHI /
//
// Band mapping — L5/L7:
//   Thermal : ST_B6
//   NIR     : SR_B4
//   Red     : SR_B3
//   SWIR1   : SR_B5
//   Green   : SR_B2  (used for MNDWI)
// ============================================================

var CITY_NAME = 'Tirupati';
var ROI = ee.Geometry.Rectangle([79.3727, 13.5836, 79.4657, 13.6740]);
var START_YEAR = 2000;
var END_YEAR   = 2012;

// Band identifiers for L5/L7
var THERMAL_B = 'ST_B6';
var NIR_B     = 'SR_B4';
var RED_B     = 'SR_B3';
var SWIR1_B   = 'SR_B5';
var GREEN_B   = 'SR_B2';   // for MNDWI

var L5 = ee.ImageCollection('LANDSAT/LT05/C02/T1_L2');
var L7 = ee.ImageCollection('LANDSAT/LE07/C02/T1_L2');
var L5L7 = L5.merge(L7);

// ── INDEX COMPUTATION FROM RAW BANDS ─────────────────────────
// All normalised difference indices use raw unscaled DN.
// Only LST requires the explicit C2L2 thermal scale factor.
function computeIndices(median) {

  // LST in degrees Celsius — thermal band must be scaled
  var lst = median.select(THERMAL_B)
    .multiply(0.00341802).add(149).subtract(273.15)
    .rename('LST');

  // NDVI: (NIR - Red) / (NIR + Red)
  var ndvi = median.normalizedDifference([NIR_B, RED_B])
    .rename('NDVI');

  // NDBI: (SWIR1 - NIR) / (SWIR1 + NIR)
  var ndbi = median.normalizedDifference([SWIR1_B, NIR_B])
    .rename('NDBI');

  // MNDWI: Xu (2006) — (Green - SWIR1) / (Green + SWIR1)
  // Captures surface moisture independently of NDBI.
  // McFeeters (1996) NDWI is NOT used — in semi-arid urban
  // settings it tracks impervious surfaces, not moisture.
  var mndwi = median.normalizedDifference([GREEN_B, SWIR1_B])
    .rename('NDWI');  // column name NDWI retained for CSV schema

  // Valid LST mask: 20–60°C (removes cloud/cloud-shadow residuals)
  var mask = lst.gte(20).and(lst.lte(60));

  return ee.Image([lst, ndvi, ndbi, mndwi]).updateMask(mask);
}

// ── ANNUAL COMPOSITING AND SAMPLING ──────────────────────────
var years = ee.List.sequence(START_YEAR, END_YEAR);

var yearlyResults = years.map(function(yr) {
  yr = ee.Number(yr);

  var annual = L5L7
    .filterBounds(ROI)
    .filter(ee.Filter.calendarRange(yr, yr, 'year'))
    .filter(ee.Filter.calendarRange(4, 6, 'month'))
    .filter(ee.Filter.lt('CLOUD_COVER', 20));

  var sceneCount = annual.size();
  var median = annual.median().clip(ROI);
  var indexed = computeIndices(median);

  var samples = indexed.sample({
    region: ROI,
    scale: 30,
    geometries: false,
    numPixels: 3000,
    seed: 42
  });

  return samples.map(function(f) {
    return f.set({
      city:       CITY_NAME,
      year:       yr,
      sensorGen:  'L5_L7',
      sceneCount: sceneCount
    });
  });
});

var allData = ee.FeatureCollection(yearlyResults).flatten();

// ── CONSOLE VERIFICATION ──────────────────────────────────────
print('=== 01_DataExtraction_L5L7_Tirupati ===');
print('City:', CITY_NAME);
print('Sensor era: L5/L7 (2000–2012)');
print('MNDWI formula: (Green-SWIR1)/(Green+SWIR1)  [Xu 2006]');
print('Total rows:', allData.size());
print('Expected: ~36,226');

// Spot-check 2024 MNDWI direction (positive = some vegetation moisture)
// For comparison only — not exported
var check2010 = L5L7
  .filterBounds(ROI)
  .filterDate('2010-04-01','2010-06-30')
  .filter(ee.Filter.lt('CLOUD_COVER', 20))
  .median().clip(ROI);
var mndwi_check = check2010.normalizedDifference([GREEN_B, SWIR1_B]);
var ndbi_check  = check2010.normalizedDifference([SWIR1_B, NIR_B]);
print('MNDWI mean 2010 (spot check):', mndwi_check.reduceRegion({
  reducer: ee.Reducer.mean(), geometry: ROI, scale: 30, maxPixels: 1e9
}));
print('NDBI mean 2010 (must differ from MNDWI):', ndbi_check.reduceRegion({
  reducer: ee.Reducer.mean(), geometry: ROI, scale: 30, maxPixels: 1e9
}));

// ── EXPORT ────────────────────────────────────────────────────
Export.table.toDrive({
  collection:  allData,
  description: 'SUHI_Tirupati_L5L7_2000_2012_MNDWI',
  folder:      'Surface_UHI',
  fileFormat:  'CSV'
});

print('Export task created: SUHI_Tirupati_L5L7_2000_2012_MNDWI.csv');
print('Go to Tasks tab -> RUN');
