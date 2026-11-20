// ==========================================================================
// 03c_overlap_optical_indices.js
// Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
// --------------------------------------------------------------------------
// Purpose : L8 minus L7 NDVI, NDBI and MNDWI differences on the same scene
//           pairs and mask as 03b.
// Check   : Puttur pair 0 (2014-04-01 / 2014-04-02) should give valid
//           pixels L7 76549, L8 34252 and LST difference -3.6394 (n 23272).
// Output  : Console only.
// Used in : Section 4.1
// Run     : Once per city (edit selectedCity).
// ==========================================================================

var selectedCity = 'Puttur';   // 'Tirupati' | 'Chittoor' | 'Puttur'
var CLEAN_FRAC = 0.70;

var CFG = {
  Tirupati: {
    roi: [79.3727, 13.5836, 79.4657, 13.6740],
    pairs: [
      {l7: '2014-04-17', l8: '2014-04-25'}, {l7: '2014-05-03', l8: '2014-04-25'},
      {l7: '2014-05-03', l8: '2014-05-11'}, {l7: '2015-04-20', l8: '2015-04-28'},
      {l7: '2015-05-06', l8: '2015-04-28'}, {l7: '2015-05-22', l8: '2015-05-30'},
      {l7: '2015-06-07', l8: '2015-05-30'}, {l7: '2016-04-06', l8: '2016-04-14'},
      {l7: '2016-04-22', l8: '2016-04-14'}, {l7: '2016-04-22', l8: '2016-04-30'},
      {l7: '2016-05-24', l8: '2016-06-01'}, {l7: '2017-04-09', l8: '2017-04-01'},
      {l7: '2017-04-09', l8: '2017-04-17'}, {l7: '2017-04-25', l8: '2017-04-17'},
      {l7: '2017-04-25', l8: '2017-05-03'}
    ]
  },
  Chittoor: {
    roi: [79.0538, 13.1720, 79.1468, 13.2624],
    pairs: [
      {l7: '2014-04-17', l8: '2014-04-25'}, {l7: '2014-05-03', l8: '2014-04-25'},
      {l7: '2015-06-07', l8: '2015-05-30'}, {l7: '2016-04-06', l8: '2016-04-14'},
      {l7: '2016-04-22', l8: '2016-04-14'}, {l7: '2016-04-22', l8: '2016-04-30'},
      {l7: '2016-05-24', l8: '2016-06-01'}, {l7: '2017-04-09', l8: '2017-04-01'},
      {l7: '2017-04-09', l8: '2017-04-17'}, {l7: '2017-04-25', l8: '2017-04-17'},
      {l7: '2017-04-25', l8: '2017-05-03'}
    ]
  },
  Puttur: {   // 1-day-gap pairs
    roi: [79.5012, 13.3976, 79.5942, 13.4880],
    pairs: [
      {l7: '2014-04-01', l8: '2014-04-02'}, {l7: '2014-04-17', l8: '2014-04-18'},
      {l7: '2014-05-12', l8: '2014-05-11'}, {l7: '2014-05-28', l8: '2014-05-27'},
      {l7: '2015-04-29', l8: '2015-04-28'}, {l7: '2016-04-06', l8: '2016-04-07'},
      {l7: '2016-04-22', l8: '2016-04-23'}, {l7: '2017-04-02', l8: '2017-04-01'},
      {l7: '2017-04-09', l8: '2017-04-10'}, {l7: '2017-04-18', l8: '2017-04-17'},
      {l7: '2017-04-25', l8: '2017-04-26'}, {l7: '2017-05-04', l8: '2017-05-03'},
      {l7: '2017-06-05', l8: '2017-06-04'}
    ]
  }
};
var roi = ee.Geometry.Rectangle(CFG[selectedCity].roi);
var pairs = CFG[selectedCity].pairs;
print('=== L7/L8 overlap, optical indices - ' + selectedCity + ' | pairs: ' + pairs.length + ' ===');

function cloudMask(img) {   // identical to 03b
  var qa = img.select('QA_PIXEL');
  return qa.bitwiseAnd(1 << 3).eq(0).and(qa.bitwiseAnd(1 << 4).eq(0)).and(qa.bitwiseAnd(1 << 0).eq(0));
}
function build(img, g, r, n, s, st) {
  var sr = img.select([g, r, n, s]).multiply(0.0000275).add(-0.2);
  var lst = img.select(st).multiply(0.00341802).add(149).subtract(273.15).rename('LST');
  return ee.Image.cat([
    lst,
    sr.normalizedDifference([n, r]).rename('NDVI'),
    sr.normalizedDifference([s, n]).rename('NDBI'),
    sr.normalizedDifference([g, s]).rename('MNDWI')
  ]).updateMask(cloudMask(img));
}
function getL7(dateStr) {
  var d = ee.Date(dateStr);
  var img = ee.Image(ee.ImageCollection('LANDSAT/LE07/C02/T1_L2').filterBounds(roi)
    .filterDate(d, d.advance(1, 'day')).first());
  return build(img, 'SR_B2', 'SR_B3', 'SR_B4', 'SR_B5', 'ST_B6');
}
function getL8(dateStr) {
  var d = ee.Date(dateStr);
  var img = ee.Image(ee.ImageCollection('LANDSAT/LC08/C02/T1_L2').filterBounds(roi)
    .filterDate(d, d.advance(1, 'day')).first());
  return build(img, 'SR_B3', 'SR_B4', 'SR_B5', 'SR_B6', 'ST_B10');
}

// ROI pixel count on the L8 native grid (independent of footprint), used only for the 70% rule
var l8ref = ee.Image(ee.ImageCollection('LANDSAT/LC08/C02/T1_L2').filterBounds(roi)
  .filterDate('2014-01-01', '2018-01-01').first());
var totalN = ee.Image.constant(1).reproject(l8ref.select('QA_PIXEL').projection())
  .reduceRegion({reducer: ee.Reducer.count(), geometry: roi, scale: 30, maxPixels: 1e9}).get('constant').getInfo();
print('ROI pixel count used as denominator for the clean rule:', totalN);

var statsReducer = ee.Reducer.mean().combine({reducer2: ee.Reducer.stdDev(), sharedInputs: true})
  .combine({reducer2: ee.Reducer.count(), sharedInputs: true});
var BANDS = ['LST', 'NDVI', 'NDBI', 'MNDWI'];
var results = [];
function f(x, n) { return (x === null || x === undefined) ? 'NA' : Number(x).toFixed(n); }

pairs.forEach(function(p, idx) {
  var i7 = getL7(p.l7), i8 = getL8(p.l8);
  var v7 = i7.select('LST').reduceRegion({reducer: ee.Reducer.count(), geometry: roi, scale: 30, maxPixels: 1e9}).get('LST');
  var v8 = i8.select('LST').reduceRegion({reducer: ee.Reducer.count(), geometry: roi, scale: 30, maxPixels: 1e9}).get('LST');
  var st = i8.subtract(i7).reduceRegion({reducer: statsReducer, geometry: roi, scale: 30, maxPixels: 1e9});
  ee.Dictionary({v7: v7, v8: v8, st: st}).evaluate(function(r, err) {
    if (err) { print('Pair ' + idx + ' ERROR', err); results.push({idx: idx, err: true}); }
    else {
      var fr7 = r.v7 / totalN, fr8 = r.v8 / totalN, clean = (fr7 >= CLEAN_FRAC && fr8 >= CLEAN_FRAC);
      var line = 'Pair ' + idx + ' L7=' + p.l7 + ' L8=' + p.l8 + ' | validPx L7=' + r.v7 + ' (' + f(fr7 * 100, 1) +
        '%) L8=' + r.v8 + ' (' + f(fr8 * 100, 1) + '%) | CLEAN=' + clean;
      BANDS.forEach(function(k) {
        line += ' | ' + k + ' diff mean=' + f(r.st[k + '_mean'], 4) + ' sd=' + f(r.st[k + '_stdDev'], 4) + ' n=' + r.st[k + '_count'];
      });
      print(line);
      results.push({idx: idx, l7: p.l7, l8: p.l8, clean: clean, st: r.st});
    }
    if (results.length === pairs.length) summarise();
  });
});

function summarise() {
  var ok = results.filter(function(o) { return !o.err && o.clean; }).sort(function(a, b) { return a.idx - b.idx; });
  print('');
  print('=== SUMMARY - ' + selectedCity + ' ===');
  print('CLEAN pair indices: [' + ok.map(function(o) { return o.idx; }).join(', ') + ']');
  print('GATE: expected - Tirupati [0, 1, 11, 12] | Chittoor [0, 1, 2, 6, 7, 8] | Puttur []');
  var u7 = {}, u8 = {};
  ok.forEach(function(o) { u7[o.l7] = 1; u8[o.l8] = 1; });
  print('Clean pairs: ' + ok.length + ' | distinct L7 scenes: ' + Object.keys(u7).length +
        ' | distinct L8 scenes: ' + Object.keys(u8).length + '  (pairs SHARE scenes: not independent)');
  BANDS.forEach(function(k) {
    var vals = ok.map(function(o) { return o.st[k + '_mean']; }).filter(function(v) { return v !== null && v !== undefined; });
    if (!vals.length) { print(k + ': no clean pairs'); return; }
    var m = vals.reduce(function(s, v) { return s + v; }, 0) / vals.length;
    var sd = Math.sqrt(vals.reduce(function(s, v) { return s + (v - m) * (v - m); }, 0) / Math.max(1, vals.length - 1));
    print(k + ' (L8-L7), clean pairs: n=' + vals.length + ' mean of pair means=' + f(m, 4) + ' sd=' + f(sd, 4) +
          ' min=' + f(Math.min.apply(null, vals), 4) + ' max=' + f(Math.max.apply(null, vals), 4));
  });
  print('Use the values only if every GATE line above matches.');
}