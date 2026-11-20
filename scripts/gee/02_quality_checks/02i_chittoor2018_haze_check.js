// ==========================================================================
// 02i_chittoor2018_haze_check.js
// Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
// --------------------------------------------------------------------------
// Purpose : SR_QA_AEROSOL levels, sun elevation and date for the Chittoor
//           2018 scenes and the 2017/2019 controls.
// Output  : Console and CSV.
// Used in : Supplementary Table S4 (note)
// Run     : Once, as is.
// ==========================================================================

var ROI = ee.Geometry.Rectangle([79.0538, 13.1720, 79.1468, 13.2624]); // Chittoor

var L8L9 = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
  .merge(ee.ImageCollection('LANDSAT/LC09/C02/T1_L2'));

var CLOUD_MAX = 20;
var LST_MULT  = 0.00341802;
var LST_ADD   = 149;
var LST_K2C   = 273.15;
var SCALE     = 30;
var MAXPIX    = 1e9;
var ROI_TOTAL = 115575;

// aerosol level bits 6-7 of SR_QA_AEROSOL (Collection-2 L2 SP convention)
var AEROSOL_BITSTART = 6;
function aerosolLevel(img) {
  return img.select('SR_QA_AEROSOL')
    .rightShift(AEROSOL_BITSTART).bitwiseAnd(3)
    .rename('AEROSOL_LEVEL'); // 0 climatology, 1 low, 2 medium, 3 high
}

var YEARS = [2018, 2017, 2019]; // target + adjacent clean controls, Chittoor only

function sceneRecords(year) {
  var coll = L8L9
    .filterBounds(ROI)
    .filterDate(year + '-04-01', year + '-06-30')
    .filter(ee.Filter.lt('CLOUD_COVER', CLOUD_MAX));

  return coll.map(function (img) {
    var lst = img.select('ST_B10')
      .multiply(LST_MULT).add(LST_ADD).subtract(LST_K2C)
      .rename('LST').clip(ROI);

    var aero = aerosolLevel(img).clip(ROI);

    var lstStats = lst.reduceRegion({
      reducer: ee.Reducer.min()
        .combine({reducer2: ee.Reducer.mean(), sharedInputs: true})
        .combine({reducer2: ee.Reducer.max(),  sharedInputs: true})
        .combine({reducer2: ee.Reducer.count(), sharedInputs: true}),
      geometry: ROI, scale: SCALE, maxPixels: MAXPIX
    });

    var nTotal = ee.Number(ee.Algorithms.If(
      lstStats.get('LST_count'), lstStats.get('LST_count'), 0));

    function countLevel(level) {
      var v = aero.updateMask(aero.eq(level)).reduceRegion({
        reducer: ee.Reducer.count(), geometry: ROI,
        scale: SCALE, maxPixels: MAXPIX
      }).get('AEROSOL_LEVEL');
      return ee.Number(ee.Algorithms.If(v, v, 0));
    }

    var nClim = countLevel(0);
    var nLow  = countLevel(1);
    var nMed  = countLevel(2);
    var nHigh = countLevel(3);
    var nAeroSum = nClim.add(nLow).add(nMed).add(nHigh);

    function pct(n) {
      return ee.Number(ee.Algorithms.If(
        nAeroSum.gt(0), n.divide(nAeroSum).multiply(100), 0));
    }

    return ee.Feature(null, {
      year:            year,
      date:            img.date().format('YYYY-MM-dd'),
      scene_id:        img.get('LANDSAT_PRODUCT_ID'),
      satellite:       img.get('SPACECRAFT_ID'),
      cloud_cover:     img.get('CLOUD_COVER'),
      sun_elevation:   img.get('SUN_ELEVATION'),
      lst_mean:        lstStats.get('LST_mean'),
      lst_min:         lstStats.get('LST_min'),
      lst_max:         lstStats.get('LST_max'),
      n_lst_pixels:    nTotal,
      n_aerosol_total: nAeroSum,
      pct_climatology: pct(nClim),
      pct_low:         pct(nLow),
      pct_medium:      pct(nMed),
      pct_high:        pct(nHigh),
      pct_med_plus_high: pct(nMed).add(pct(nHigh)),
      is_cold_flag:    lstStats.get('LST_mean')
    });
  });
}

var all = ee.FeatureCollection([]);
YEARS.forEach(function (y) { all = all.merge(sceneRecords(y)); });

print('================================================================');
print('Chittoor 2018 haze/aerosol diagnostic (SR_QA_AEROSOL, independent of QA_PIXEL)');
print('================================================================');
print('PREDICTION: the COLD 2018 scene shows a materially higher');
print('  pct_med_plus_high than its NORMAL 2018 companion and the 2017/2019');
print('  controls. If aerosol fractions are similar across all scenes,');
print('  haze is NOT the explanation for the cold reading.');
print('Also reported: sun_elevation and date, to rule out a trivial');
print('  low-sun-angle effect before attributing anything to aerosols.');
print('----------------------------------------------------------------');

var SEL = ['year', 'date', 'satellite', 'cloud_cover', 'sun_elevation',
           'lst_mean', 'lst_min', 'lst_max', 'n_lst_pixels',
           'pct_climatology', 'pct_low', 'pct_medium', 'pct_high',
           'pct_med_plus_high'];

print('All scenes (2018 target + 2017/2019 controls), sorted by date:',
      all.sort('date').select(SEL, null, false));

print('--- 2018 only (identifies which is the cold scene by lst_mean) ---',
      all.filter(ee.Filter.eq('year', 2018)).select(SEL, null, false));

Export.table.toDrive({
  collection: all,
  description: 'Diag_Chittoor2018_HazeCheck',
  folder: 'SUHI_outputs',
  fileFormat: 'CSV',
  selectors: ['year', 'date', 'scene_id', 'satellite', 'cloud_cover',
              'sun_elevation', 'lst_mean', 'lst_min', 'lst_max',
              'n_lst_pixels', 'n_aerosol_total', 'pct_climatology',
              'pct_low', 'pct_medium', 'pct_high', 'pct_med_plus_high']
});

print('');
print('Export task "Diag_Chittoor2018_HazeCheck" created -> SUHI_outputs.');
print('Diagnostic only. Tests the haze hypothesis; does not modify the pipeline.');