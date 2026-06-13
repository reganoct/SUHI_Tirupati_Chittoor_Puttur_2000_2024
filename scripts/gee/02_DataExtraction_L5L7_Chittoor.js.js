// ============================================================
// 02_DataExtraction_L5L7_Chittoor.js
// Surface UHI Study — Tirupati–Chittoor–Puttur Corridor
// ============================================================
// Sensor era : Landsat 5 TM + Landsat 7 ETM+ (2000–2012)
// City        : Chittoor
// Season      : April 1 – June 30 (pre-monsoon)
// Cloud filter: CLOUD_COVER <= 20%
// Composite   : Annual median reducer
//
// CORRECTIONS APPLIED (vs. previous version):
//   1. MNDWI (Xu 2006) replaces McFeeters (1996) NDWI
//   2. All spectral indices from RAW unscaled bands
//   3. Server-side mapping; numPixels:3000, seed:42
//
// Output: SUHI_Chittoor_L5L7_2000_2012_MNDWI.csv
//
// Band mapping — L5/L7:
//   Thermal : ST_B6  | NIR : SR_B4  | Red : SR_B3
//   SWIR1   : SR_B5  | Green : SR_B2
// ============================================================

var CITY_NAME = 'Chittoor';
var ROI = ee.Geometry.Rectangle([79.0538, 13.1720, 79.1468, 13.2624]);
var START_YEAR = 2000;
var END_YEAR   = 2012;

var THERMAL_B = 'ST_B6';
var NIR_B     = 'SR_B4';
var RED_B     = 'SR_B3';
var SWIR1_B   = 'SR_B5';
var GREEN_B   = 'SR_B2';

var L5 = ee.ImageCollection('LANDSAT/LT05/C02/T1_L2');
var L7 = ee.ImageCollection('LANDSAT/LE07/C02/T1_L2');
var L5L7 = L5.merge(L7);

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
  var annual = L5L7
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
                   sensorGen: 'L5_L7', sceneCount: sceneCount });
  });
});

var allData = ee.FeatureCollection(yearlyResults).flatten();

print('=== 02_DataExtraction_L5L7_Chittoor ===');
print('Total rows:', allData.size());
print('Expected: ~36,134');

Export.table.toDrive({
  collection:  allData,
  description: 'SUHI_Chittoor_L5L7_2000_2012_MNDWI',
  folder:      'Surface_UHI',
  fileFormat:  'CSV'
});
print('Export task created: SUHI_Chittoor_L5L7_2000_2012_MNDWI.csv');
