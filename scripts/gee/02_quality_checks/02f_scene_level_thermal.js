// ==========================================================================
// 02f_scene_level_thermal.js
// Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
// --------------------------------------------------------------------------
// Purpose : Per-scene ROI thermal statistics for the anomalous city-years
//           (hot: 2000, Puttur 2005; cold: 2013), with Tirupati 2005 and
//           2002 as controls. Percentages are of pixels with thermal data.
// Output  : Console only.
// Used in : Section 4.1, Supplementary Table S4 (note)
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
var ROI_TOTAL = 115575;      // geographic-grid ROI total at nominal 30 m

// ---- target set -----------------------------------------------------
// 2000  : the HOT cluster, all three cities
// 2002  : clean-year control, all three cities
// 2005  : Puttur HOT case + Tirupati same-year clean control
// 2013  : the COLD cluster, all three cities
var TARGETS = [
  {year: 2000, cities: ['Tirupati', 'Chittoor', 'Puttur']},
  {year: 2002, cities: ['Tirupati', 'Chittoor', 'Puttur']},
  {year: 2005, cities: ['Tirupati', 'Puttur']},
  {year: 2013, cities: ['Tirupati', 'Chittoor', 'Puttur']}
];

// ---- helper ---------------------------------------------------------
function countPix(img, roi) {
  var v = img.reduceRegion({
    reducer: ee.Reducer.count(), geometry: roi,
    scale: SCALE, maxPixels: MAXPIX
  }).get('LST');
  return ee.Number(ee.Algorithms.If(v, v, 0));
}

// ---- per-scene records for one city-year ----------------------------
function sceneRecords(cityName, year) {
  var roi     = ROIS[cityName];
  var isEarly = year < 2013;
  var band    = isEarly ? 'ST_B6' : 'ST_B10';
  var coll    = (isEarly ? L5L7 : L8L9)
    .filterBounds(roi)
    .filterDate(year + '-04-01', year + '-06-30')
    .filter(ee.Filter.lt('CLOUD_COVER', CLOUD_MAX));

  return coll.map(function (img) {
    // single-scene LST over the ROI -- NO median
    var lst = img.select(band)
      .multiply(LST_MULT).add(LST_ADD).subtract(LST_K2C)
      .rename('LST').clip(roi);

    var stats = lst.reduceRegion({
      reducer: ee.Reducer.min()
        .combine({reducer2: ee.Reducer.mean(),  sharedInputs: true})
        .combine({reducer2: ee.Reducer.max(),   sharedInputs: true})
        .combine({reducer2: ee.Reducer.count(), sharedInputs: true}),
      geometry: roi, scale: SCALE, maxPixels: MAXPIX
    });

    var nData  = ee.Number(ee.Algorithms.If(
      stats.get('LST_count'), stats.get('LST_count'), 0));
    var nBelow = countPix(lst.updateMask(lst.lt(LST_LO)), roi);
    var nAbove = countPix(lst.updateMask(lst.gt(LST_HI)), roi);
    var nValid = countPix(
      lst.updateMask(lst.gte(LST_LO).and(lst.lte(LST_HI))), roi);

    function pctOfData(n) {
      return ee.Number(ee.Algorithms.If(
        nData.gt(0), n.divide(nData).multiply(100), 0));
    }
    var pA = pctOfData(nAbove);
    var pB = pctOfData(nBelow);

    // scene-level verdict on the same bounds as the operative mask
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
      thermalBand:   band,
      lst_min:       stats.get('LST_min'),
      lst_mean:      stats.get('LST_mean'),
      lst_max:       stats.get('LST_max'),
      n_data:        nData,
      roi_coverage:  nData.divide(ROI_TOTAL).multiply(100),
      n_below20:     nBelow,
      n_valid:       nValid,
      n_above60:     nAbove,
      pct_below20:   pB,
      pct_above60:   pA,
      flag:          flag,
      countCheck:    nData.subtract(nBelow).subtract(nAbove).subtract(nValid)
    });
  });
}

// ---- assemble -------------------------------------------------------
var all = ee.FeatureCollection([]);
TARGETS.forEach(function (t) {
  t.cities.forEach(function (c) {
    all = all.merge(sceneRecords(c, t.year));
  });
});

// ---- console --------------------------------------------------------
print('================================================================');
print('Scene-level thermal diagnostic');
print('================================================================');
print('Denominator for all percentages: n_data (pixels of THIS scene');
print('with thermal data inside the ROI). ROI total = 115,575.');
print('roi_coverage < 100% means the scene clips the ROI or carries');
print('SLC-off gaps.');
print('');
print('flag:  HOT      >10% of this scene above 60 C');
print('       COLD     >10% below 20 C');
print('       marginal >0.5% combined out-of-range');
print('       OK       within bounds');
print('countCheck must be 0 on every row.');
print('----------------------------------------------------------------');
print('WHAT TO READ:');
print('1. Single-scene city-years (Chittoor 2000, Tirupati 2013,');
print('   Chittoor 2013) must reproduce their composite values --');
print('   consistency check on the whole chain.');
print('2. Puttur 2005: how many of its 9 scenes are flagged HOT? If');
print('   only a minority, the composite median should NOT have been');
print('   hot, and the compositing step needs re-examination.');
print('3. Shared scene_ids across cities: same scene hot over one ROI');
print('   and OK over another => spatial. Hot everywhere => the');
print('   acquisition itself.');
print('4. 2005 Tirupati (clean, same year/sensor) vs 2005 Puttur.');
print('----------------------------------------------------------------');

var SEL = ['city', 'year', 'date', 'satellite', 'wrs_path', 'wrs_row',
           'cloud_cover', 'lst_min', 'lst_mean', 'lst_max',
           'roi_coverage', 'pct_below20', 'pct_above60', 'flag',
           'countCheck'];

print('Total scene-records:', all.size());

[2000, 2002, 2005, 2013].forEach(function (yr) {
  print('--- year ' + yr + ' : every contributing scene ---',
        all.filter(ee.Filter.eq('year', yr)).select(SEL, null, false));
});

print('--- scenes flagged HOT or COLD ---',
      all.filter(ee.Filter.inList('flag', ['HOT', 'COLD']))
         .select(SEL, null, false));

// ---- CSV export -----------------------------------------------------
Export.table.toDrive({
  collection: all,
  description: 'Diag_SceneLevel_Thermal',
  folder: 'SUHI_outputs',
  fileFormat: 'CSV',
  selectors: ['city', 'year', 'date', 'scene_id', 'satellite',
              'wrs_path', 'wrs_row', 'cloud_cover', 'sun_elevation',
              'thermalBand', 'lst_min', 'lst_mean', 'lst_max',
              'n_data', 'roi_coverage', 'n_below20', 'n_valid',
              'n_above60', 'pct_below20', 'pct_above60', 'flag',
              'countCheck']
});

print('');
print('Export task "Diag_SceneLevel_Thermal" created -> SUHI_outputs.');
print('Diagnostic only. Locates the anomaly; does not establish cause.');