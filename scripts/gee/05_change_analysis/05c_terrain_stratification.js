// ==========================================================================
// 05c_terrain_stratification.js
// Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
// --------------------------------------------------------------------------
// Purpose : UTSI (V0) change and NDVI/NDBI change by elevation and slope
//           tercile (SRTM 30 m), with ESA WorldCover 2021 class shares.
//           Uses the same pipeline as 04d (UTSI) and 05a (NDVI/NDBI).
// Output  : Console only (all three cities in one run).
// Used in : Supplementary Tables S8a and S8b
// Run     : Once, as is.
// ==========================================================================

var CITIES = [
  {name: 'Tirupati', roi: ee.Geometry.Rectangle([79.3727, 13.5836, 79.4657, 13.6740]),
   s8: {eT: '149.5 / 173.4', sT: '1.33 / 3.23',
        e: [-0.0107, -0.0135, -0.0115], s: [-0.0113, -0.0114, -0.0128]},
   t6: {nBase: 15, nCur: 9, dNDVI: -0.019, dNDBI: 0.005, down: 59.0, up: 53.9}},
  {name: 'Chittoor', roi: ee.Geometry.Rectangle([79.0538, 13.1720, 79.1468, 13.2624]),
   s8: {eT: '315 / 337', sT: '2.10 / 3.89',
        e: [-0.0392, -0.0195, -0.0254], s: [-0.0286, -0.0288, -0.0272]},
   t6: {nBase: 8, nCur: 5, dNDVI: 0.024, dNDBI: 0.017, down: 35.2, up: 69.1}},
  {name: 'Puttur', roi: ee.Geometry.Rectangle([79.5012, 13.3976, 79.5942, 13.4880]),
   s8: {eT: '148.5 / 174.5', sT: '1.88 / 3.22',
        e: [-0.0023, -0.0183, -0.0026], s: [-0.0075, -0.0090, -0.0068]},
   t6: {nBase: 23, nCur: 14, dNDVI: -0.013, dNDBI: 0.017, down: 55.5, up: 62.7}}
];

// ── Fixed pooled ranges and V0 weights (as in 04d) ───────────────
var RANGE = {
  LST:  {min: 20.011830, max: 58.580767},
  NDVI: {min: -0.229038, max: 0.964278},
  NDBI: {min: -0.715709, max: 0.309251},
  NDWI: {min: -0.972100, max: 0.606443}   // MNDWI (Xu 2006)
};
var W = {LST: 0.344, NDVI: -0.333, NDBI: 0.316, NDWI: -0.007};

var SC = 0.0000275, OF = -0.2;
var L8 = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2');
var L8L9 = L8.merge(ee.ImageCollection('LANDSAT/LC09/C02/T1_L2'));
var DEM = ee.Image('USGS/SRTMGL1_003').select('elevation');
var SLOPE = ee.Terrain.slope(DEM);
var WC = ee.ImageCollection('ESA/WorldCover/v200').first().select('Map');
var WCN = {10: 'Tree', 20: 'Shrub', 30: 'Grass', 40: 'Crop', 50: 'Built-up',
           60: 'Bare/sparse', 70: 'Snow', 80: 'Water', 90: 'Wetland',
           95: 'Mangrove', 100: 'Moss'};

// UTSI V0 - identical to 04d makeComposite + normFixed + utsiOf
function utsiV0(col, roi) {
  var med = col.median().clip(roi);
  var lst = med.select('ST_B10').multiply(0.00341802).add(149).subtract(273.15).rename('LST');
  var s = med.select(['SR_B3', 'SR_B4', 'SR_B5', 'SR_B6']).multiply(SC).add(OF);
  var img = ee.Image.cat([
    lst,
    s.normalizedDifference(['SR_B5', 'SR_B4']).rename('NDVI'),
    s.normalizedDifference(['SR_B6', 'SR_B5']).rename('NDBI'),
    s.normalizedDifference(['SR_B3', 'SR_B6']).rename('NDWI')
  ]).updateMask(lst.gte(20).and(lst.lte(60)));
  function n(b) { var r = RANGE[b]; return img.select(b).subtract(r.min).divide(r.max - r.min); }
  return ee.Image(0)
    .add(n('LST').multiply(W.LST)).add(n('NDVI').multiply(W.NDVI))
    .add(n('NDBI').multiply(W.NDBI)).add(n('NDWI').multiply(W.NDWI))
    .rename('UTSI');
}

// Table 6 pipeline - per-scene scaled indices
function idx(img) {
  var s = img.select(['SR_B4', 'SR_B5', 'SR_B6']).multiply(SC).add(OF);
  return s.normalizedDifference(['SR_B5', 'SR_B4']).rename('NDVI')
    .addBands(s.normalizedDifference(['SR_B6', 'SR_B5']).rename('NDBI'));
}

function f(x, dp) { return (x === null || x === undefined) ? 'NA' : Number(x).toFixed(dp); }
function ok(a, b, tol) { return (a !== null && a !== undefined && Math.abs(a - b) <= tol) ? 'ok' : 'CHECK'; }

function wcLine(label, hAll, hBoth) {
  var a = (hAll && hAll.Map) || {}, b = (hBoth && hBoth.Map) || {};
  var ta = 0, tb = 0, keys = {};
  Object.keys(a).forEach(function (k) { ta += a[k]; keys[parseInt(k, 10)] = 1; });
  Object.keys(b).forEach(function (k) { tb += b[k]; keys[parseInt(k, 10)] = 1; });
  var get = function (h, k) { return h[k] !== undefined ? h[k] : (h[k + '.0'] !== undefined ? h[k + '.0'] : 0); };
  var parts = Object.keys(keys).map(Number).sort(function (x, y) { return x - y; }).map(function (k) {
    var pa = ta > 0 ? 100 * get(a, k) / ta : 0, pb = tb > 0 ? 100 * get(b, k) / tb : 0;
    return (WCN[k] || k) + ' ' + pa.toFixed(1) + '/' + pb.toFixed(1);
  });
  return '  ' + label + ' (10 m px all=' + Math.round(ta) + ', both=' + Math.round(tb) + '): ' + parts.join('; ');
}

CITIES.forEach(function (c) {
  var roi = c.roi;
  var cur = L8L9.filterBounds(roi).filterDate('2024-04-01', '2024-06-30')
    .filter(ee.Filter.lt('CLOUD_COVER', 20));
  var baseU = L8L9.filterBounds(roi).filter(ee.Filter.calendarRange(4, 6, 'month'))
    .filter(ee.Filter.calendarRange(2013, 2022, 'year')).filter(ee.Filter.lt('CLOUD_COVER', 20));
  var baseT = L8.filterBounds(roi).filter(ee.Filter.calendarRange(4, 6, 'month'))
    .filter(ee.Filter.calendarRange(2013, 2016, 'year')).filter(ee.Filter.lt('CLOUD_COVER', 20));

  var dU = utsiV0(cur, roi).subtract(utsiV0(baseU, roi)).rename('dUTSI');
  var dI = cur.map(idx).median().subtract(baseT.map(idx).median()).clip(roi);
  var dNDVI = dI.select('NDVI').rename('dNDVI');
  var dNDBI = dI.select('NDBI').rename('dNDBI');
  var both = dNDVI.lt(0).and(dNDBI.gt(0));
  var stack = ee.Image.cat([
    dU, dNDVI, dNDBI,
    dNDVI.lt(0).multiply(100).rename('pDown'),
    dNDBI.gt(0).multiply(100).rename('pUp'),
    both.multiply(100).rename('pBoth')
  ]);

  var dem = DEM.clip(roi), slp = SLOPE.clip(roi);
  var pr = ee.Reducer.percentile([100 / 3, 200 / 3], ['lo', 'hi']);
  var eP = dem.reduceRegion({reducer: pr, geometry: roi, scale: 30, maxPixels: 1e9});
  var sP = slp.reduceRegion({reducer: pr, geometry: roi, scale: 30, maxPixels: 1e9});
  var eLo = ee.Number(eP.get('elevation_lo')), eHi = ee.Number(eP.get('elevation_hi'));
  var sLo = ee.Number(sP.get('slope_lo')), sHi = ee.Number(sP.get('slope_hi'));

  var strata = {
    elev_low: dem.lte(eLo), elev_mid: dem.gt(eLo).and(dem.lte(eHi)), elev_high: dem.gt(eHi),
    slope_flat: slp.lte(sLo), slope_mod: slp.gt(sLo).and(slp.lte(sHi)), slope_steep: slp.gt(sHi),
    elev_ge300: dem.gte(300), whole: ee.Image(1).clip(roi)
  };
  var red = ee.Reducer.mean().combine({reducer2: ee.Reducer.count(), sharedInputs: true});
  var hist = ee.Reducer.frequencyHistogram();
  var out = {nCur: cur.size(), nBaseU: baseU.size(), nBaseT: baseT.size(), eP: eP, sP: sP};
  Object.keys(strata).forEach(function (k) {
    out[k] = stack.updateMask(strata[k]).reduceRegion(
      {reducer: red, geometry: roi, scale: 30, maxPixels: 1e9});
  });
  ['elev_low', 'elev_mid', 'elev_high', 'elev_ge300'].forEach(function (k) {
    out['wcA_' + k] = WC.updateMask(strata[k]).reduceRegion(
      {reducer: hist, geometry: roi, scale: 10, maxPixels: 1e10});
    out['wcB_' + k] = WC.updateMask(strata[k].and(both)).reduceRegion(
      {reducer: hist, geometry: roi, scale: 10, maxPixels: 1e10});
  });

  ee.Dictionary(out).evaluate(function (d, err) {
    if (err) { print('=== ' + c.name + ' ERROR: ' + err); return; }
    var L = [];
    L.push('=== Terrain strata, ' + c.name + ' ===');
    L.push('Scenes: 2024=' + d.nCur + ' (Table 6: ' + c.t6.nCur + ') | UTSI baseline 2013-2022=' + d.nBaseU +
           ' | Table 6 baseline L8 2013-2016=' + d.nBaseT + ' (Table 6: ' + c.t6.nBase + ')');
    L.push('Elevation terciles (m): ' + f(d.eP.elevation_lo, 2) + ' / ' + f(d.eP.elevation_hi, 2) + '   [S8: ' + c.s8.eT + ']');
    L.push('Slope terciles (deg):   ' + f(d.sP.slope_lo, 2) + ' / ' + f(d.sP.slope_hi, 2) + '   [S8: ' + c.s8.sT + ']');
    L.push('GATE 1  dUTSI by stratum, this run [S8]:');
    ['elev_low', 'elev_mid', 'elev_high'].forEach(function (k, i) {
      var v = d[k].dUTSI_mean; L.push('  ' + k + '  ' + f(v, 5) + ' [' + c.s8.e[i] + '] ' + ok(v, c.s8.e[i], 0.0005));
    });
    ['slope_flat', 'slope_mod', 'slope_steep'].forEach(function (k, i) {
      var v = d[k].dUTSI_mean; L.push('  ' + k + '  ' + f(v, 5) + ' [' + c.s8.s[i] + '] ' + ok(v, c.s8.s[i], 0.0005));
    });
    var w = d.whole;
    L.push('GATE 2  whole region, this run [Table 6]:');
    L.push('  dNDVI ' + f(w.dNDVI_mean, 4) + ' [' + c.t6.dNDVI + '] ' + ok(w.dNDVI_mean, c.t6.dNDVI, 0.0006) +
           ' | dNDBI ' + f(w.dNDBI_mean, 4) + ' [' + c.t6.dNDBI + '] ' + ok(w.dNDBI_mean, c.t6.dNDBI, 0.0006) +
           ' | %NDVI down ' + f(w.pDown_mean, 2) + ' [' + c.t6.down + '] ' + ok(w.pDown_mean, c.t6.down, 0.06) +
           ' | %NDBI up ' + f(w.pUp_mean, 2) + ' [' + c.t6.up + '] ' + ok(w.pUp_mean, c.t6.up, 0.06));
    L.push('NEW  stratum | n(dNDVI) | dNDVI | dNDBI | %NDVI down | %NDBI up | %both | dUTSI | n(dUTSI)');
    ['elev_low', 'elev_mid', 'elev_high', 'elev_ge300', 'slope_flat', 'slope_mod', 'slope_steep', 'whole'].forEach(function (k) {
      var s = d[k];
      L.push('  ' + k + ' | ' + f(s.dNDVI_count, 0) + ' | ' + f(s.dNDVI_mean, 4) + ' | ' + f(s.dNDBI_mean, 4) +
             ' | ' + f(s.pDown_mean, 2) + ' | ' + f(s.pUp_mean, 2) + ' | ' + f(s.pBoth_mean, 2) +
             ' | ' + f(s.dUTSI_mean, 5) + ' | ' + f(s.dUTSI_count, 0));
    });
    L.push('WorldCover 2021, % of pixels: all / both (NDBI up AND NDVI down)');
    ['elev_low', 'elev_mid', 'elev_high', 'elev_ge300'].forEach(function (k) {
      L.push(wcLine(k, d['wcA_' + k], d['wcB_' + k]));
    });
    print(L.join('\n'));
  });
});

print('Terrain stratification: three city blocks will appear below (order may vary).');