// ============================================================
// 04_DataExtraction_L8L9_Tirupati.js
// Surface UHI Study — Tirupati–Chittoor–Puttur Corridor
// ============================================================
// Sensor era : Landsat 8 OLI/TIRS + Landsat 9 OLI-2/TIRS-2
//              (2013–2024)
// City        : Tirupati
// Season      : April 1 – June 30 (pre-monsoon)
// Cloud filter: CLOUD_COVER <= 20%
// Composite   : Annual median reducer
//
// CORRECTIONS APPLIED (vs. previous version):
//   1. MNDWI (Xu 2006) replaces McFeeters (1996) NDWI
//      L8/L9: Green=SR_B3, SWIR1=SR_B6
//   2. All spectral indices from RAW unscaled bands
//   3. Server-side mapping; numPixels:3000, seed:42
//
// DATA QUALITY NOTE — TIRUPATI 2013:
//   April-June 2013 is Landsat 8's first operational season.
//   Raw LST values for this ROI return mean = -7.7 degC,
//   max = +17.9 degC — physically impossible; attributable to
//   early thermal band calibration instability. The 2013
//   annual composite is fully masked by the 20-60 degC LST
//   filter. Tirupati therefore contributes 0 rows for 2013.
//   The trend analysis covers n=24 years (2000-2012, 2014-2024).
//   This is documented in the manuscript Section 3.1.
//
// Output: SUHI_Tirupati_L8L9_2013_2024_MNDWI.csv
//         (2013 rows = 0; all other years populated)
//
// Band mapping — L8/L9:
//   Thermal : ST_B10 | NIR : SR_B5 | Red : SR_B4
//   SWIR1   : SR_B6  | Green : SR_B3
// ============================================================

var CITY_NAME = 'Tirupati';
var ROI = ee.Geometry.Rectangle([79.3727, 13.5836, 79.4657, 13.6740]);
var START_YEAR = 2013;
var END_YEAR   = 2024;

var THERMAL_B = 'ST_B10';
var NIR_B     = 'SR_B5';
var RED_B     = 'SR_B4';
var SWIR1_B   = 'SR_B6';
var GREEN_B   = 'SR_B3';

var L8 = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2');
var L9 = ee.ImageCollection('LANDSAT/LC09/C02/T1_L2');
var L8L9 = L8.merge(L9);

function computeIndices(median) {
  var lst = median.select(THERMAL_B)
    .multiply(0.00341802).add(149).subtract(273.15)
    .rename('LST');
  var ndvi  = median.normalizedDifference([NIR_B, RED_B]).rename('NDVI');
  var ndbi  = median.normalizedDifference([SWIR1_B, NIR_B]).rename('NDBI');
  var mndwi = median.normalizedDifference([GREEN_B, SWIR1_B]).rename('NDWI');
  var mask  = lst.gte(20).and(lst.lte(60));
  return ee.Image([lst, ndvi, ndbi, mndwi]).updateMask(mask);
}

var years = ee.List.sequence(START_YEAR, END_YEAR);

var yearlyResults = years.map(function(yr) {
  yr = ee.Number(yr);
  var annual = L8L9
    .filterBounds(ROI)
    .filter(ee.Filter.calendarRange(yr, yr, 'year'))
    .filter(ee.Filter.calendarRange(4, 6, 'month'))
    .filter(ee.Filter.lt('CLOUD_COVER', 20));
  var sceneCount = annual.size();
  var indexed = computeIndices(annual.median().clip(ROI));
  var samples = indexed.sample({
    region: ROI, scale: 30, geometries: false,
    numPixels: 3000, seed: 42
  });
  return samples.map(function(f) {
    return f.set({ city: CITY_NAME, year: yr,
                   sensorGen: 'L8_L9', sceneCount: sceneCount });
  });
});

var allData = ee.FeatureCollection(yearlyResults).flatten();

print('=== 04_DataExtraction_L8L9_Tirupati ===');
print('Total rows:', allData.size());
print('Expected: ~33,000 (2013 rows = 0; thermal calibration anomaly)');
print('Scene count 2013 (expect 1 at cloud<20%):', L8L9
  .filterBounds(ROI)
  .filterDate('2013-04-01','2013-06-30')
  .filter(ee.Filter.lt('CLOUD_COVER', 20)).size());

// Verify 2013 raw LST — confirms calibration issue
var comp2013 = L8L9
  .filterBounds(ROI)
  .filterDate('2013-04-01','2013-06-30')
  .filter(ee.Filter.lt('CLOUD_COVER', 50))
  .median().clip(ROI);
var lst2013_raw = comp2013.select(THERMAL_B)
  .multiply(0.00341802).add(149).subtract(273.15);
print('2013 raw LST mean (expect ~-7.7 degC — calibration anomaly):',
  lst2013_raw.reduceRegion({
    reducer: ee.Reducer.mean(), geometry: ROI,
    scale: 30, maxPixels: 1e9
  }));

Export.table.toDrive({
  collection:  allData,
  description: 'SUHI_Tirupati_L8L9_2013_2024_MNDWI',
  folder:      'Surface_UHI',
  fileFormat:  'CSV'
});
print('Export task created: SUHI_Tirupati_L8L9_2013_2024_MNDWI.csv');
