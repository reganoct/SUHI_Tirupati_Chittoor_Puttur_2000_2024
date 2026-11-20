// ==========================================================================
// 05a_ndvi_ndbi_change_table.js
// Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
// --------------------------------------------------------------------------
// Purpose : NDVI and NDBI change between the Landsat 8 baseline (April-June
//           2013-2016) and 2024, on scaled reflectance: mean change and the
//           share of each region with a decrease or increase.
// Output  : Console only.
// Used in : Table 6
// Run     : Once per city (edit selectedCity).
// ==========================================================================

// ── CONFIG -- change these 3 lines only between runs ──────────────────
var selectedCity = 'Tirupati';
var roi = ee.Geometry.Rectangle([79.3727, 13.5836, 79.4657, 13.6740]);
// var selectedCity = 'Chittoor';
// var roi = ee.Geometry.Rectangle([79.0538, 13.1720, 79.1468, 13.2624]);
// var selectedCity = 'Puttur';
// var roi = ee.Geometry.Rectangle([79.5012, 13.3976, 79.5942, 13.4880]);
// ─────────────────────────────────────────────────────────────────────

var REFL_SCALE  = 0.0000275;
var REFL_OFFSET = -0.2;

print('=== NDVI/NDBI change, Table 6: ' + selectedCity + ' ===');

function scaledIndices(startDate, endDate) {
  var col = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
    .merge(ee.ImageCollection('LANDSAT/LC09/C02/T1_L2'))
    .filterBounds(roi)
    .filterDate(startDate, endDate)
    .filter(ee.Filter.calendarRange(4, 6, 'month'))  // April-June only
    .filter(ee.Filter.lt('CLOUD_COVER', 20))
    .map(function(img) {
      var scaled = img.select(['SR_B4','SR_B5','SR_B6'])
        .multiply(REFL_SCALE).add(REFL_OFFSET);
      var ndvi = scaled.normalizedDifference(['SR_B5','SR_B4']).rename('NDVI');
      var ndbi = scaled.normalizedDifference(['SR_B6','SR_B5']).rename('NDBI');
      return ndvi.addBands(ndbi).copyProperties(img, ['system:time_start']);
    });
  print('Scene count ' + startDate + ' to ' + endDate + ':', col.size());
  return col.median().clip(roi);
}

var baseline = scaledIndices('2013-01-01', '2016-12-31');
var current  = scaledIndices('2024-01-01', '2024-12-31');

var ndviChange = current.select('NDVI').subtract(baseline.select('NDVI')).rename('NDVI_change');
var ndbiChange = current.select('NDBI').subtract(baseline.select('NDBI')).rename('NDBI_change');

var ndviDeclineFrac = ndviChange.lt(0).reduceRegion({
  reducer: ee.Reducer.mean(), geometry: roi, scale: 30, maxPixels: 1e9
}).get('NDVI_change');

var ndbiIncreaseFrac = ndbiChange.gt(0).reduceRegion({
  reducer: ee.Reducer.mean(), geometry: roi, scale: 30, maxPixels: 1e9
}).get('NDBI_change');

var ndviChangeMean = ndviChange.reduceRegion({
  reducer: ee.Reducer.mean(), geometry: roi, scale: 30, maxPixels: 1e9
}).get('NDVI_change');

var ndbiChangeMean = ndbiChange.reduceRegion({
  reducer: ee.Reducer.mean(), geometry: roi, scale: 30, maxPixels: 1e9
}).get('NDBI_change');

var baselineNdviMean = baseline.select('NDVI').reduceRegion({
  reducer: ee.Reducer.mean(), geometry: roi, scale: 30, maxPixels: 1e9
}).get('NDVI');

var baselineNdbiMean = baseline.select('NDBI').reduceRegion({
  reducer: ee.Reducer.mean(), geometry: roi, scale: 30, maxPixels: 1e9
}).get('NDBI');

print('');
print('--- RESCALED TABLE 6 STATS ---');
print('Baseline NDVI mean (scaled):', baselineNdviMean);
print('Baseline NDBI mean (scaled):', baselineNdbiMean);
print('NDVI change mean (2024 - baseline, scaled):', ndviChangeMean);
print('NDBI change mean (2024 - baseline, scaled):', ndbiChangeMean);
print('Region fraction with NDVI decline (scaled):', ndviDeclineFrac);
print('Region fraction with NDBI increase (scaled):', ndbiIncreaseFrac);
print('');