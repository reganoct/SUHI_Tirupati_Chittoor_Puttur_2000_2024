// ============================================================
// 05_DataExtraction_L8L9_Chittoor.js
// Surface UHI Study — Tirupati–Chittoor–Puttur Corridor
// ============================================================
// Sensor era : Landsat 8 OLI/TIRS + Landsat 9 OLI-2/TIRS-2
//              (2013–2024)
// City        : Chittoor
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
// DATA QUALITY NOTE — CHITTOOR 2024:
//   Only 5 Landsat scenes pass the 20% cloud filter for
//   April-June 2024 in this ROI. This limits the annual
//   composite quality for that year. Relaxing to 30% adds
//   one scene but increases cloud-edge contamination.
//   The 20% threshold result is retained. This limitation
//   is documented in the manuscript Section 4.4 and 5.4.
//
// Output: SUHI_Chittoor_L8L9_2013_2024_MNDWI.csv
//
// Band mapping — L8/L9:
//   Thermal : ST_B10 | NIR : SR_B5 | Red : SR_B4
//   SWIR1   : SR_B6  | Green : SR_B3
// ============================================================

var CITY_NAME = 'Chittoor';
var ROI = ee.Geometry.Rectangle([79.0538, 13.1720, 79.1468, 13.2624]);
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

print('=== 05_DataExtraction_L8L9_Chittoor ===');
print('Total rows:', allData.size());
print('Expected: ~34,222');
print('2024 scene count (expect 5 at cloud<20%):', L8L9
  .filterBounds(ROI)
  .filterDate('2024-04-01','2024-06-30')
  .filter(ee.Filter.lt('CLOUD_COVER', 20)).size());

Export.table.toDrive({
  collection:  allData,
  description: 'SUHI_Chittoor_L8L9_2013_2024_MNDWI',
  folder:      'Surface_UHI',
  fileFormat:  'CSV'
});
print('Export task created: SUHI_Chittoor_L8L9_2013_2024_MNDWI.csv');
