// ==========================================================================
// 05b_ndvi_ndbi_change_maps.js
// Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
// --------------------------------------------------------------------------
// Purpose : Baseline and change rasters of NDVI and NDBI on the same
//           composite as 05a (indices computed per scene, then median).
// Check   : Printed mean changes should match Table 6 within 0.0005
//           (NDVI -0.019 / +0.024 / -0.013; NDBI +0.005 / +0.017 / +0.017
//           for Tirupati / Chittoor / Puttur).
// Output  : NDVI/NDBI_Baseline_<City>_T6BASIS and NDVI/NDBI_Change_<City>
//           _T6BASIS rasters (Drive export).
// Used in : Figure 6
// Run     : Once per city (edit selectedCity).
// ==========================================================================

// ── CONFIG — change these 2 lines only between runs ──────────────────
var selectedCity = 'Tirupati';
var roi = ee.Geometry.Rectangle([79.3727, 13.5836, 79.4657, 13.6740]);
// var selectedCity = 'Chittoor';
// var roi = ee.Geometry.Rectangle([79.0538, 13.1720, 79.1468, 13.2624]);
// var selectedCity = 'Puttur';
// var roi = ee.Geometry.Rectangle([79.5012, 13.3976, 79.5942, 13.4880]);
// ─────────────────────────────────────────────────────────────────────

var EXPECTED = {
  Tirupati: {ndvi: -0.019, ndbi: 0.005},
  Chittoor: {ndvi:  0.024, ndbi: 0.017},
  Puttur:   {ndvi: -0.013, ndbi: 0.017}
};
var TOL = 0.0005;

var REFL_SCALE  = 0.0000275;
var REFL_OFFSET = -0.2;

print('=== NDVI/NDBI change maps — ' + selectedCity + ' ===');

// Same composite as 05a (index per scene, then median)
function scaledIndices(startDate, endDate) {
  var col = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
    .merge(ee.ImageCollection('LANDSAT/LC09/C02/T1_L2'))
    .filterBounds(roi)
    .filterDate(startDate, endDate)
    .filter(ee.Filter.calendarRange(4, 6, 'month'))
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

var ndvi_baseline = baseline.select('NDVI').rename('NDVI_Baseline');
var ndbi_baseline = baseline.select('NDBI').rename('NDBI_Baseline');
var ndvi_change = current.select('NDVI').subtract(baseline.select('NDVI')).rename('NDVI_Change');
var ndbi_change = current.select('NDBI').subtract(baseline.select('NDBI')).rename('NDBI_Change');

function regionMean(img, name) {
  return ee.Number(img.reduceRegion({
    reducer: ee.Reducer.mean(), geometry: roi, scale: 30, maxPixels: 1e9
  }).get(name));
}

var ndviMean = regionMean(ndvi_change, 'NDVI_Change');
var ndbiMean = regionMean(ndbi_change, 'NDBI_Change');
var ndviDecl = regionMean(ndvi_change.lt(0), 'NDVI_Change').multiply(100);
var ndbiIncr = regionMean(ndbi_change.gt(0), 'NDBI_Change').multiply(100);

print('NDVI change mean (2024 - baseline, scaled):', ndviMean);
print('NDBI change mean (2024 - baseline, scaled):', ndbiMean);
print('Region % with NDVI decline:', ndviDecl);
print('Region % with NDBI increase:', ndbiIncr);

var exp = EXPECTED[selectedCity];
var pass = ndviMean.subtract(exp.ndvi).abs().lt(TOL)
  .and(ndbiMean.subtract(exp.ndbi).abs().lt(TOL));
print('Check vs Table 6 (05a), tolerance 0.0005 (expected NDVI ' + exp.ndvi +
      ', NDBI ' + exp.ndbi + '): ', ee.String(ee.Algorithms.If(pass, 'PASS', 'CHECK - do not export')));

// ── EXPORTS (run only after PASS) ────────────────────────────────────
Export.image.toDrive({
  image: ndvi_baseline, description: 'NDVI_Baseline_' + selectedCity + '_T6BASIS',
  folder: 'SUHI_outputs', scale: 30, region: roi, maxPixels: 1e9, fileFormat: 'GeoTIFF'
});
Export.image.toDrive({
  image: ndbi_baseline, description: 'NDBI_Baseline_' + selectedCity + '_T6BASIS',
  folder: 'SUHI_outputs', scale: 30, region: roi, maxPixels: 1e9, fileFormat: 'GeoTIFF'
});
Export.image.toDrive({
  image: ndvi_change, description: 'NDVI_Change_' + selectedCity + '_T6BASIS',
  folder: 'SUHI_outputs', scale: 30, region: roi, maxPixels: 1e9, fileFormat: 'GeoTIFF'
});
Export.image.toDrive({
  image: ndbi_change, description: 'NDBI_Change_' + selectedCity + '_T6BASIS',
  folder: 'SUHI_outputs', scale: 30, region: roi, maxPixels: 1e9, fileFormat: 'GeoTIFF'
});
print('4 export tasks created for ' + selectedCity + ' (suffix _T6BASIS).');
