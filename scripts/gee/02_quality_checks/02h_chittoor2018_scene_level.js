// ==========================================================================
// 02h_chittoor2018_scene_level.js
// Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
// --------------------------------------------------------------------------
// Purpose : Per-scene thermal statistics for the two Chittoor 2018 scenes,
//           with Tirupati and Puttur 2018 and Chittoor 2017 and 2019 as
//           controls. Percentages use the sum of the three LST bins.
// Output  : Console and CSV.
// Used in : Supplementary Table S4 (note)
// Run     : Once, as is.
// ==========================================================================

// ---- ROIs: study-region coordinates --------------------------------
var ROIS = {
  Tirupati: ee.Geometry.Rectangle([79.3727, 13.5836, 79.4657, 13.6740]),
  Chittoor: ee.Geometry.Rectangle([79.0538, 13.1720, 79.1468, 13.2624]),
  Puttur:   ee.Geometry.Rectangle([79.5012, 13.3976, 79.5942, 13.4880])
};

var L5L7 = ee.ImageCollection('LANDSAT/LT05/C02/T1_L2')
  .merge(ee.ImageCollection('LANDSAT/LE07/C02/T1_L2'));
var L8L9 = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
  .merge(ee.ImageCollection('LANDSAT/LC09/C02/T1_L2'));

// ---- constants (as in the extraction scripts) ------------------------------
var CLOUD_MAX = 20;
var LST_MULT  = 0.00341802;
var LST_ADD   = 149;
var LST_K2C   = 273.15;
var LST_LO    = 20;
var LST_HI    = 60;
var SCALE     = 30;
var MAXPIX    = 1e9;
var ROI_TOTAL = 115575;

// ---- targets --------------------------------------------------------
var TARGETS = [
  {year: 2018, cities: ['Chittoor', 'Tirupati', 'Puttur']},  // target + controls
  {year: 2017, cities: ['Chittoor']},                        // adjacent clean
  {year: 2019, cities: ['Chittoor']}                         // adjacent clean
];

// ---- helper ---------------------------------------------------------
function countPix(img, roi) {
  var v = img.reduceRegion({
    reducer: ee.Reducer.count(), geometry: roi,
    scale: SCALE, maxPixels: MAXPIX
  }).get('LST');
  return ee.Number(ee.Algorithms.If(v, v, 0));
}

// ---- per-scene records ----------------------------------------------
function sceneRecords(cityName, year) {
  var roi     = ROIS[cityName];
  var isEarly = year < 2013;
  var band    = isEarly ? 'ST_B6' : 'ST_B10';
  var coll    = (isEarly ? L5L7 : L8L9)
    .filterBounds(roi)
    .filterDate(year + '-04-01', year + '-06-30')
    .filter(ee.Filter.lt('CLOUD_COVER', CLOUD_MAX));

  return coll.map(function (img) {
    var lst = img.select(band)
      .multiply(LST_MULT).add(LST_ADD).subtract(LST_K2C)
      .rename('LST').clip(roi);

    var stats = lst.reduceRegion({
      reducer: ee.Reducer.min()
        .combine({reducer2: ee.Reducer.mean(),   sharedInputs: true})
        .combine({reducer2: ee.Reducer.max(),    sharedInputs: true})
        .combine({reducer2: ee.Reducer.stdDev(), sharedInputs: true})
        .combine({reducer2: ee.Reducer.count(),  sharedInputs: true}),
      geometry: roi, scale: SCALE, maxPixels: MAXPIX
    });

    var nRaw   = ee.Number(ee.Algorithms.If(
      stats.get('LST_count'), stats.get('LST_count'), 0));
    // all three bins from the SAME masked lineage -> they partition exactly
    var nBelow = countPix(lst.updateMask(lst.lt(LST_LO)), roi);
    var nAbove = countPix(lst.updateMask(lst.gt(LST_HI)), roi);
    var nValid = countPix(
      lst.updateMask(lst.gte(LST_LO).and(lst.lte(LST_HI))), roi);
    var nSum   = nBelow.add(nValid).add(nAbove);

    function pct(n) {
      return ee.Number(ee.Algorithms.If(
        nSum.gt(0), n.divide(nSum).multiply(100), 0));
    }

    var pA = pct(nAbove);
    var pB = pct(nBelow);
    var flag = ee.Algorithms.If(
      pA.gt(10), 'HOT',
      ee.Algorithms.If(pB.gt(10), 'COLD',
        ee.Algorithms.If(pA.add(pB).gt(0.5), 'marginal', 'OK')));

    return ee.Feature(null, {
      city:          cityName,
      year:          year,
      date:          img.date().format('YYYY-MM-dd'),
      scene_id:      img.get('LANDSAT_PRODUCT_ID'),
      satellite:     img.get('SPACECRAFT_ID'),
      wrs_path:      img.get('WRS_PATH'),
      wrs_row:       img.get('WRS_ROW'),
      cloud_cover:   img.get('CLOUD_COVER'),
      sun_elevation: img.get('SUN_ELEVATION'),
      lst_min:       stats.get('LST_min'),
      lst_mean:      stats.get('LST_mean'),
      lst_max:       stats.get('LST_max'),
      lst_sd:        stats.get('LST_stdDev'),
      n_bins_sum:    nSum,
      n_data_raw:    nRaw,
      edge_diff:     nRaw.subtract(nSum),      // surfaced, not hidden
      roi_coverage:  nSum.divide(ROI_TOTAL).multiply(100),
      n_below20:     nBelow,
      n_valid:       nValid,
      n_above60:     nAbove,
      pct_below20:   pB,
      pct_valid:     pct(nValid),
      pct_above60:   pA,
      flag:          flag
    });
  });
}

// ---- assemble -------------------------------------------------------
var all = ee.FeatureCollection([]);
TARGETS.forEach(function (t) {
  t.cities.forEach(function (c) { all = all.merge(sceneRecords(c, t.year)); });
});

// ---- console --------------------------------------------------------
print('================================================================');
print('Chittoor 2018 scene-level diagnostic');
print('================================================================');
print('PREDICTION: Chittoor 2018 has TWO scenes -- expect one roughly');
print('  NORMAL (mean ~46 C, max ~55 C) and one badly COLD (mean ~15.7 C,');
print('  max ~35 C). Their per-pixel median IS their mean with n=2, which');
print('  reproduces the observed composite (mean 30.86, max 44.81).');
print('  If BOTH scenes are instead mildly cloudy (~30 C each), this');
print('  explanation is WRONG and the cause lies elsewhere.');
print('');
print('Percentages are of n_bins_sum (below + valid + above), so they sum');
print('to exactly 100. edge_diff = n_data_raw - n_bins_sum exposes the');
print('~1-pixel ROI-edge resampling difference instead of hiding it.');
print('----------------------------------------------------------------');

var SEL = ['city', 'year', 'date', 'satellite', 'wrs_path', 'wrs_row',
           'cloud_cover', 'sun_elevation', 'lst_min', 'lst_mean',
           'lst_max', 'lst_sd', 'roi_coverage', 'pct_below20',
           'pct_valid', 'pct_above60', 'flag', 'edge_diff'];

print('Total scene-records:', all.size());

print('--- TARGET: Chittoor 2018, every contributing scene ---',
      all.filter(ee.Filter.and(ee.Filter.eq('city', 'Chittoor'),
                               ee.Filter.eq('year', 2018)))
         .select(SEL, null, false));

print('--- CONTROL: Tirupati + Puttur 2018 (both 100% valid in S4) ---',
      all.filter(ee.Filter.and(ee.Filter.neq('city', 'Chittoor'),
                               ee.Filter.eq('year', 2018)))
         .select(SEL, null, false));

print('--- CONTROL: Chittoor 2017 and 2019 (adjacent clean years) ---',
      all.filter(ee.Filter.and(ee.Filter.eq('city', 'Chittoor'),
                               ee.Filter.inList('year', [2017, 2019])))
         .select(SEL, null, false));

print('--- any scene flagged HOT or COLD ---',
      all.filter(ee.Filter.inList('flag', ['HOT', 'COLD']))
         .select(SEL, null, false));

// ---- CSV export -----------------------------------------------------
Export.table.toDrive({
  collection: all,
  description: 'Diag_Chittoor2018_SceneLevel',
  folder: 'SUHI_outputs',
  fileFormat: 'CSV',
  selectors: ['city', 'year', 'date', 'scene_id', 'satellite', 'wrs_path',
              'wrs_row', 'cloud_cover', 'sun_elevation', 'lst_min',
              'lst_mean', 'lst_max', 'lst_sd', 'n_bins_sum', 'n_data_raw',
              'edge_diff', 'roi_coverage', 'n_below20', 'n_valid',
              'n_above60', 'pct_below20', 'pct_valid', 'pct_above60', 'flag']
});

print('');
print('Export task "Diag_Chittoor2018_SceneLevel" created -> SUHI_outputs.');
print('Diagnostic only. Locates the anomaly; does not establish its cause.');