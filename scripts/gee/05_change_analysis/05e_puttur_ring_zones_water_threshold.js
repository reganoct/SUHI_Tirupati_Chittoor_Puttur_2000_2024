// ==========================================================================
// 05e_puttur_ring_zones_water_threshold.js
// Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
// --------------------------------------------------------------------------
// Purpose : Water-mask threshold sensitivity for 05d: no mask, MNDWI > 0
//           and MNDWI > -0.1. The first two runs reproduce 05d.
// Method  : As 05d.
// Output  : Console only.
// Used in : Supplementary Table S9 (note)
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

// Water in either period, two thresholds
function waterMask(t) {
  return base.select('MNDWI').gt(t).or(cur.select('MNDWI').gt(t)).rename('water');
}
var water0 = waterMask(0);
var water1 = waterMask(-0.1);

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
  var rr = function(img) {
    return img.reduceRegion({reducer: ee.Reducer.mean(), geometry: g,
                             scale: 30, maxPixels: 1e9});
  };
  var a  = rr(stack);
  var b0 = rr(stack.updateMask(water0.not()));
  var b1 = rr(stack.updateMask(water1.not()));
  var w0 = rr(water0), w1 = rr(water1);
  return f.set({
    A_dNDBI: a.get('dNDBI'),   A_dNDVI: a.get('dNDVI'),   A_pos: a.get('posNDBI'),
    B0_dNDBI: b0.get('dNDBI'), B0_dNDVI: b0.get('dNDVI'), B0_pos: b0.get('posNDBI'),
    B1_dNDBI: b1.get('dNDBI'), B1_dNDVI: b1.get('dNDVI'), B1_pos: b1.get('posNDBI'),
    w0: w0.get('water'), w1: w1.get('water')
  });
}
var results = zones.map(zoneStats).sort('order');

// 05d console output, printed to 6 dp / %pos to 2 dp.
// [A_dNDBI, A_dNDVI, A_pos%, B_dNDBI, B_dNDVI, B_pos%, water%]
var REF05 = {
  '0-1 km':    [0.021749, -0.032487, 67.07, 0.021755, -0.032482, 67.07, 0.00],
  '1-2 km':    [0.015361, -0.035905, 62.95, 0.019681, -0.027994, 64.45, 2.79],
  '2-3 km':    [0.002534, -0.012948, 54.55, 0.003141, -0.010642, 54.79, 0.66],
  '3-4 km':    [0.010493, -0.005860, 55.83, 0.010864, -0.004850, 56.01, 0.41],
  '4-5 km':    [0.012014, -0.027814, 58.00, 0.013585, -0.016726, 58.76, 3.33],
  'Corners':   [0.021043, -0.049779, 63.30, 0.023736, -0.029919, 64.67, 4.99],
  'Whole ROI': [0.012831, -0.026507, 58.92, 0.014352, -0.017531, 59.60, 2.49]
};

results.evaluate(function(fc) {
  var f6 = function(x) { return (x >= 0 ? '+' : '') + x.toFixed(6); };
  var p2 = function(x) { return x.toFixed(2); };
  // Gate: rounded values must match the earlier printout exactly
  var mism = [];
  fc.features.forEach(function(ft) {
    var p = ft.properties, r = REF05[p.zone];
    var now = [f6(p.A_dNDBI), f6(p.A_dNDVI), p2(p.A_pos*100),
               f6(p.B0_dNDBI), f6(p.B0_dNDVI), p2(p.B0_pos*100), p2(p.w0*100)];
    var ref = [f6(r[0]), f6(r[1]), p2(r[2]), f6(r[3]), f6(r[4]), p2(r[5]), p2(r[6])];
    for (var k = 0; k < 7; k++) {
      if (now[k] !== ref[k]) { mism.push(p.zone + ' field ' + k + ': ' + now[k] + ' vs ' + ref[k]); }
    }
  });
  print('GATE vs 05d (RUN A and RUN B0): ' +
        (mism.length === 0 ? 'PASS - all 49 printed values identical'
                           : 'FAIL - ' + mism.length + ' mismatches'));
  mism.forEach(function(m) { print('  ' + m); });
  print('');
  var block = function(title, key, wkey) {
    print('===== ' + title + ' =====');
    fc.features.forEach(function(ft) {
      var p = ft.properties;
      var w = wkey ? ' | water ' + p2(p[wkey]*100) + ' %' : '';
      print(p.zone + w + ' | dNDBI ' + f6(p[key + '_dNDBI']) + ' | dNDVI ' +
            f6(p[key + '_dNDVI']) + ' | %pos ' + p2(p[key + '_pos']*100));
    });
    print('');
  };
  block('RUN A  (no water mask)', 'A', null);
  block('RUN B0 (MNDWI > 0 in either period removed)', 'B0', 'w0');
  block('RUN B1 (MNDWI > -0.1 in either period removed)', 'B1', 'w1');
});

// ---- Visual check: water mask over the 2024 composite ----------------------
Map.centerObject(roi, 13);
Map.addLayer(cur.select('MNDWI'), {min: -0.6, max: 0.4, palette: ['white', 'blue']}, 'MNDWI 2024', false);
Map.addLayer(water1.selfMask(), {palette: ['FF00FF']}, 'Water mask MNDWI > -0.1');
Map.addLayer(water0.selfMask(), {palette: ['00FFFF']}, 'Water mask MNDWI > 0');
Map.addLayer(zones.style({color: 'yellow', fillColor: '00000000', width: 1}), {}, 'Zones');