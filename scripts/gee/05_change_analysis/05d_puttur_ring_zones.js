// ==========================================================================
// 05d_puttur_ring_zones.js
// Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
// --------------------------------------------------------------------------
// Purpose : Puttur NDBI and NDVI change in 1 km rings around the region
//           centroid (beyond 5 km = corners), without and with a water mask
//           (MNDWI > 0 in either period).
// Method  : Baseline L8 April-June 2013-2016, current L8+L9 April-June
//           2024, CLOUD_COVER < 20, per-image QA_PIXEL mask, scaled
//           reflectance, indices per image, then median.
// Output  : Console only.
// Used in : Supplementary Table S9, Supplementary Figure S4
// Run     : Once, as is.
// ==========================================================================

var roi = ee.Geometry.Rectangle([79.5012, 13.3976, 79.5942, 13.4880]);
var centroid = roi.centroid(1);

function maskL2(img) {
  var qa = img.select('QA_PIXEL');
  var m = qa.bitwiseAnd(1 << 1).eq(0)   // dilated cloud
    .and(qa.bitwiseAnd(1 << 2).eq(0))   // cirrus
    .and(qa.bitwiseAnd(1 << 3).eq(0))   // cloud
    .and(qa.bitwiseAnd(1 << 4).eq(0))   // cloud shadow
    .and(qa.bitwiseAnd(1 << 5).eq(0));  // snow
  return img.updateMask(m);
}

function indices(img) {
  var s = img.select(['SR_B3', 'SR_B4', 'SR_B5', 'SR_B6'])
    .multiply(0.0000275).add(-0.2);
  return s.normalizedDifference(['SR_B5', 'SR_B4']).rename('NDVI')
    .addBands(s.normalizedDifference(['SR_B6', 'SR_B5']).rename('NDBI'))
    .addBands(s.normalizedDifference(['SR_B3', 'SR_B6']).rename('MNDWI'));
}

var baseCol = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
  .filterBounds(roi)
  .filter(ee.Filter.calendarRange(2013, 2016, 'year'))
  .filter(ee.Filter.calendarRange(4, 6, 'month'))
  .filter(ee.Filter.lt('CLOUD_COVER', 20))
  .map(maskL2).map(indices);

var curCol = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
  .merge(ee.ImageCollection('LANDSAT/LC09/C02/T1_L2'))
  .filterBounds(roi)
  .filterDate('2024-04-01', '2024-06-30')
  .filter(ee.Filter.lt('CLOUD_COVER', 20))
  .map(maskL2).map(indices);

print('Baseline scenes (expect 23):', baseCol.size());
print('2024 scenes (expect 14):', curCol.size());
print('Centroid (expect ~79.5477, 13.4428):', centroid.coordinates());

var base = baseCol.median().clip(roi);
var cur  = curCol.median().clip(roi);

var dNDBI = cur.select('NDBI').subtract(base.select('NDBI')).rename('dNDBI');
var dNDVI = cur.select('NDVI').subtract(base.select('NDVI')).rename('dNDVI');
var stack = dNDBI.addBands(dNDVI).addBands(dNDBI.gt(0).rename('posNDBI'));

// Water in either period (MNDWI > 0, Xu 2006)
var water = base.select('MNDWI').gt(0).or(cur.select('MNDWI').gt(0)).rename('water');
var notWater = water.not();

// ---- Zones -----------------------------------------------------------------
function ring(r0, r1) {
  var outer = centroid.buffer(r1 * 1000, 1);
  var g = r0 === 0 ? outer : outer.difference(centroid.buffer(r0 * 1000, 1), 1);
  return g.intersection(roi, 1);
}
var zones = ee.FeatureCollection([
  ee.Feature(ring(0, 1), {zone: '0-1 km',  order: 1}),
  ee.Feature(ring(1, 2), {zone: '1-2 km',  order: 2}),
  ee.Feature(ring(2, 3), {zone: '2-3 km',  order: 3}),
  ee.Feature(ring(3, 4), {zone: '3-4 km',  order: 4}),
  ee.Feature(ring(4, 5), {zone: '4-5 km',  order: 5}),
  ee.Feature(roi.difference(centroid.buffer(5000, 1), 1), {zone: 'Corners', order: 6}),
  ee.Feature(roi, {zone: 'Whole ROI', order: 7})
]);

function zoneStats(f) {
  var g = f.geometry();
  var a = stack.reduceRegion({reducer: ee.Reducer.mean(), geometry: g,
                              scale: 30, maxPixels: 1e9});
  var b = stack.updateMask(notWater).reduceRegion({reducer: ee.Reducer.mean(),
                              geometry: g, scale: 30, maxPixels: 1e9});
  var w = water.reduceRegion({reducer: ee.Reducer.mean(), geometry: g,
                              scale: 30, maxPixels: 1e9});
  return f.set({
    A_dNDBI: a.get('dNDBI'), A_dNDVI: a.get('dNDVI'), A_pos: a.get('posNDBI'),
    B_dNDBI: b.get('dNDBI'), B_dNDVI: b.get('dNDVI'), B_pos: b.get('posNDBI'),
    waterFrac: w.get('water')
  });
}
var results = zones.map(zoneStats).sort('order');

// Reference values for RUN A (no water mask, same zones and scenes)
var REF = {
  '0-1 km':   [0.02182233103880226,   -0.03249491805588419,  67.10306053199297],
  '1-2 km':   [0.0155755043063155,    -0.03628662275754044,  63.103978836624954],
  '2-3 km':   [0.0026950713334227315, -0.013197821880138273, 54.598439849731925],
  '3-4 km':   [0.010568558763690708,  -0.006055208948244086, 55.766672751583826],
  '4-5 km':   [0.011408471260587874,  -0.026684378560604592, 57.74564685881208],
  'Corners':  [0.021028684747554576,  -0.04931431376409279,  63.32608745674987],
  'Whole ROI':[0.012831417162662246,  -0.026507440846338052, 58.91594706446558]
};

results.evaluate(function(fc) {
  var f6 = function(x) { return (x >= 0 ? '+' : '') + x.toFixed(6); };
  var p2 = function(x) { return x.toFixed(2); };
  print('===== RUN A (no water mask) vs reference =====');
  var maxDiff = 0;
  fc.features.forEach(function(ft) {
    var p = ft.properties, r = REF[p.zone];
    var d = Math.max(Math.abs(p.A_dNDBI - r[0]), Math.abs(p.A_dNDVI - r[1]),
                     Math.abs(p.A_pos * 100 - r[2]) / 100);
    maxDiff = Math.max(maxDiff, d);
    print(p.zone + ' | dNDBI ' + f6(p.A_dNDBI) + ' | dNDVI ' + f6(p.A_dNDVI) +
          ' | %pos ' + p2(p.A_pos * 100) + ' | max diff vs R3_03 ' + d.toExponential(2));
  });
  print('GATE: max abs diff = ' + maxDiff.toExponential(2) +
        (maxDiff < 1e-4 ? '  -> PASS (reproduces reference values)'
                        : '  -> FAIL (rebuild differs; do NOT use RUN B yet)'));
  print('');
  print('===== RUN B (water masked: MNDWI > 0 in baseline or 2024 removed) =====');
  fc.features.forEach(function(ft) {
    var p = ft.properties;
    print(p.zone + ' | water ' + p2(p.waterFrac * 100) + ' % | dNDBI ' + f6(p.B_dNDBI) +
          ' | dNDVI ' + f6(p.B_dNDVI) + ' | %pos ' + p2(p.B_pos * 100));
  });
});

// ---- Visual check: water mask over the 2024 composite ----------------------
Map.centerObject(roi, 13);
Map.addLayer(cur.select('MNDWI'), {min: -0.6, max: 0.4, palette: ['white', 'blue']}, 'MNDWI 2024', false);
Map.addLayer(water.selfMask(), {palette: ['00FFFF']}, 'Water mask (either period)');
Map.addLayer(zones.style({color: 'yellow', fillColor: '00000000', width: 1}), {}, 'Zones');