// ==========================================================================
// 01g_puttur_sample_count_check.js
// Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
// --------------------------------------------------------------------------
// Purpose : Recounts the Puttur Landsat 8/9 sample (rows and scenes) to
//           document the 33,421 vs 33,457 observation difference.
// Output  : Console only.
// Used in : Section 3.5
// Run     : Once, as is.
// ==========================================================================

var REFL_SCALE = 0.0000275;
var REFL_OFFSET = -0.2;

var cities = {
  Tirupati: {roi: ee.Geometry.Rectangle([79.3727,13.5836,79.4657,13.6740])},
  Chittoor: {roi: ee.Geometry.Rectangle([79.0538,13.1720,79.1468,13.2624])},
  Puttur:   {roi: ee.Geometry.Rectangle([79.5012,13.3976,79.5942,13.4880])}
};

var L8 = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2');
var L9 = ee.ImageCollection('LANDSAT/LC09/C02/T1_L2');
var L8L9 = L8.merge(L9);

print('=== PART 1: MEAN SCALED REFLECTANCE PER CITY (2020, L8/L9) ===');

Object.keys(cities).forEach(function(city) {
  var roi = cities[city].roi;
  var comp = L8L9.filterBounds(roi)
    .filterDate('2020-04-01','2020-06-30')
    .filter(ee.Filter.lt('CLOUD_COVER', 20))
    .median().clip(roi);
  var scaled = comp.select(['SR_B4','SR_B5'])
    .multiply(REFL_SCALE).add(REFL_OFFSET);
  var stats = scaled.reduceRegion({
    reducer: ee.Reducer.mean(), geometry: roi, scale: 30, maxPixels: 1e9
  });
  print(city + ' mean scaled Red/NIR reflectance:', stats);
});

print('');
print('=== PART 2: PUTTUR L8/L9 SCENE LIST (full 2013-2024) ===');

var puttarROI = cities.Puttur.roi;
var puttarScenes = L8L9
  .filterBounds(puttarROI)
  .filterDate('2013-04-01','2024-06-30')
  .filter(ee.Filter.calendarRange(4,6,'month'))
  .filter(ee.Filter.lt('CLOUD_COVER', 20));

print('Total scene count (all years, cloud<20%):', puttarScenes.size());
print('Full scene ID and date list:');
print(puttarScenes.aggregate_array('LANDSAT_PRODUCT_ID'));

print('');
print('--- Per-year scene count, Puttur L8/L9 ---');
var years = ee.List.sequence(2013, 2024);
years.evaluate(function(yrList) {
  yrList.forEach(function(yr) {
    var count = L8L9.filterBounds(puttarROI)
      .filter(ee.Filter.calendarRange(yr, yr, 'year'))
      .filter(ee.Filter.calendarRange(4,6,'month'))
      .filter(ee.Filter.lt('CLOUD_COVER', 20))
      .size();
    print(yr + ':', count);
  });
});