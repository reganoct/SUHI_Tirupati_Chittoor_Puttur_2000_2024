// ==========================================================================
// 01e_extract_chittoor_L8L9.js
// Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
// --------------------------------------------------------------------------
// Purpose : Per-pixel sample of LST, NDVI, NDBI and MNDWI for Chittoor,
//           Landsat 8/9 era (2013-2024), April-June composites.
// Method  : Collection 2 Level-2 reflectance is scaled (DN x 0.0000275 - 0.2)
//           before NDVI, NDBI and MNDWI are computed; LST is ST x 0.00341802
//           + 149 - 273.15. Scenes with CLOUD_COVER < 20 % are composited by
//           annual median and pixels outside 20-60 C are masked.
// Bands   : ST_B10 (thermal), SR_B5 (NIR), SR_B4 (red), SR_B6 (SWIR1), SR_B3 (green)
// Note    : Only five scenes pass the cloud filter for April-June 2024
//           (Section 3.1).
// Output  : SUHI_Chittoor_L8L9_2013_2024_MNDWI_SCALED.csv (Drive export)
// Used in : Master table (Section 3.5)
// Run     : Once, as is.
// ==========================================================================

var CITY_NAME = 'Chittoor';
var ROI = ee.Geometry.Rectangle([79.0538, 13.1720, 79.1468, 13.2624]);
var START_YEAR = 2013;
var END_YEAR   = 2024;

var THERMAL_B = 'ST_B10';
var NIR_B     = 'SR_B5';
var RED_B     = 'SR_B4';
var SWIR1_B   = 'SR_B6';
var GREEN_B   = 'SR_B3';

var REFL_SCALE  = 0.0000275;
var REFL_OFFSET = -0.2;

var L8 = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2');
var L9 = ee.ImageCollection('LANDSAT/LC09/C02/T1_L2');
var L8L9 = L8.merge(L9);

function computeIndices(median) {
  var lst = median.select(THERMAL_B)
    .multiply(0.00341802).add(149).subtract(273.15)
    .rename('LST');

  var scaled = median.select([RED_B, NIR_B, SWIR1_B, GREEN_B])
    .multiply(REFL_SCALE).add(REFL_OFFSET);

  var ndvi  = scaled.normalizedDifference([NIR_B, RED_B]).rename('NDVI');
  var ndbi  = scaled.normalizedDifference([SWIR1_B, NIR_B]).rename('NDBI');
  var mndwi = scaled.normalizedDifference([GREEN_B, SWIR1_B]).rename('NDWI');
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

print('=== 01e_extract_chittoor_L8L9 ===');
print('Indices computed from PROPERLY SCALED reflectance (not raw DN)');
print('Total rows:', allData.size());
print('Expected: ~34,222');
print('2024 scene count (expect 5 at cloud<20%):', L8L9
  .filterBounds(ROI)
  .filterDate('2024-04-01','2024-06-30')
  .filter(ee.Filter.lt('CLOUD_COVER', 20)).size());

var check2020 = L8L9
  .filterBounds(ROI)
  .filterDate('2020-04-01','2020-06-30')
  .filter(ee.Filter.lt('CLOUD_COVER', 20))
  .median().clip(ROI);

var ndvi_raw = check2020.normalizedDifference([NIR_B, RED_B]);
var scaled_check = check2020.select([RED_B, NIR_B, SWIR1_B, GREEN_B])
  .multiply(REFL_SCALE).add(REFL_OFFSET);
var ndvi_scaled  = scaled_check.normalizedDifference([NIR_B, RED_B]);
var mndwi_scaled = scaled_check.normalizedDifference([GREEN_B, SWIR1_B]);

print('');
print('--- SPOT CHECK: 2020 (raw vs scaled) ---');
print('NDVI mean, raw DN, for comparison:', ndvi_raw.reduceRegion({
  reducer: ee.Reducer.mean(), geometry: ROI, scale: 30, maxPixels: 1e9
}));
print('NDVI mean, PROPERLY SCALED (this script):', ndvi_scaled.reduceRegion({
  reducer: ee.Reducer.mean(), geometry: ROI, scale: 30, maxPixels: 1e9
}));
print('MNDWI mean, PROPERLY SCALED (this script):', mndwi_scaled.reduceRegion({
  reducer: ee.Reducer.mean(), geometry: ROI, scale: 30, maxPixels: 1e9
}));
print('Compare ratio against L5/L7-era results (~2.0-2.1x) for consistency.');

Export.table.toDrive({
  collection:  allData,
  description: 'SUHI_Chittoor_L8L9_2013_2024_MNDWI_SCALED',
  folder:      'SUHI_outputs',
  fileFormat:  'CSV'
});
print('Export task created: SUHI_Chittoor_L8L9_2013_2024_MNDWI_SCALED.csv');