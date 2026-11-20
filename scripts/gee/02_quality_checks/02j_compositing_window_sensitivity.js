// ==========================================================================
// 02j_compositing_window_sensitivity.js
// Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
// --------------------------------------------------------------------------
// Purpose : Compares 2024 LST and NDVI from the full April-June window
//           with a narrower 1 April - 15 May window.
// Output  : Console only.
// Used in : Section 3.1
// Run     : Once, as is.
// ==========================================================================

var cities = {
  Tirupati: {roi: ee.Geometry.Rectangle([79.3727,13.5836,79.4657,13.6740])},
  Chittoor: {roi: ee.Geometry.Rectangle([79.0538,13.1720,79.1468,13.2624])},
  Puttur:   {roi: ee.Geometry.Rectangle([79.5012,13.3976,79.5942,13.4880])}
};

var REFL_SCALE  = 0.0000275;
var REFL_OFFSET = -0.2;

var L8L9 = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
  .merge(ee.ImageCollection('LANDSAT/LC09/C02/T1_L2'));

function computeStats(collection, roi, label) {
  var count = collection.size();
  var composite = collection.median().clip(roi);

  var lst = composite.select('ST_B10')
    .multiply(0.00341802).add(149).subtract(273.15)
    .rename('LST');

  var scaled = composite.select(['SR_B4','SR_B5'])
    .multiply(REFL_SCALE).add(REFL_OFFSET);
  var ndvi = scaled.normalizedDifference(['SR_B5', 'SR_B4']).rename('NDVI');

  var mask = lst.gte(20).and(lst.lte(60));
  var img = ee.Image([lst, ndvi]).updateMask(mask);

  var stats = img.reduceRegion({
    reducer: ee.Reducer.mean().combine({reducer2: ee.Reducer.stdDev(), sharedInputs: true}),
    geometry: roi, scale: 30, maxPixels: 1e9
  });

  print(label + ' — scene count:', count);
  print(label + ' — LST/NDVI mean/stdDev:', stats);
  return stats;
}

Object.keys(cities).forEach(function(city) {
  var roi = cities[city].roi;
  print('=== ' + city + ' — SCENE TIMING SENSITIVITY (2024) ===');

  var fullWindow = L8L9.filterBounds(roi)
    .filterDate('2024-04-01', '2024-06-30')
    .filter(ee.Filter.lt('CLOUD_COVER', 20));

  var narrowWindow = L8L9.filterBounds(roi)
    .filterDate('2024-04-01', '2024-05-15')
    .filter(ee.Filter.lt('CLOUD_COVER', 20));

  print('--- FULL WINDOW (April 1 - June 30, as used in manuscript) ---');
  computeStats(fullWindow, roi, city + ' full');

  print('--- NARROW WINDOW (April 1 - May 15) ---');
  var narrowCount = narrowWindow.size();
  narrowCount.evaluate(function(n) {
    if (n === 0) {
      print(city + ' narrow window: 0 scenes — cannot compute, window too restrictive for this city');
    } else if (n < 2) {
      print(city + ' narrow window: only ' + n + ' scene — result will be noisy, interpret with caution');
    }
  });
  computeStats(narrowWindow, roi, city + ' narrow');

  print('');
  print('INTERPRETATION: compare full vs narrow LST mean. A difference');
  print('of >1-2C would suggest timing sensitivity is a real concern');
  print('worth acknowledging in the manuscript. A small difference');
  print('(<1C) suggests the full-season composite is robust to this.');
  print('');
});