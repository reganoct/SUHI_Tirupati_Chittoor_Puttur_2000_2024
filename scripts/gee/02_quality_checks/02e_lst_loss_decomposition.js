// ==========================================================================
// 02e_lst_loss_decomposition.js
// Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
// --------------------------------------------------------------------------
// Purpose : For every city-year, splits the pixels removed by the 20-60 C
//           mask into those below 20 C, above 60 C and without data.
// Output  : Console summary and a CSV of all 75 city-years.
// Used in : Supplementary Table S4 (scene counts, % valid of pixels with
//           data, masked mean LST) and the anomalous city-years tested in
//           Supplementary Table S5
// Run     : Once, as is.
// ==========================================================================

// ---- ROIs: study-region coordinates --------------------------------
var ROIS = {
  Tirupati: ee.Geometry.Rectangle([79.3727, 13.5836, 79.4657, 13.6740]),
  Chittoor: ee.Geometry.Rectangle([79.0538, 13.1720, 79.1468, 13.2624]),
  Puttur:   ee.Geometry.Rectangle([79.5012, 13.3976, 79.5942, 13.4880])
};

// ---- Collections (C2L2) ---------------------------------------------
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

var CITIES    = ['Tirupati', 'Chittoor', 'Puttur'];
var ALL_YEARS = [];
for (var y = 2000; y <= 2024; y++) { ALL_YEARS.push(y); }

// years printed to the console for immediate reading
var PRINT_YEARS = [2002, 2005, 2012, 2018, 2020];

// ---- helper ----------------------------------------------------------
function countPix(img, roi) {
  var v = img.reduceRegion({
    reducer: ee.Reducer.count(), geometry: roi,
    scale: SCALE, maxPixels: MAXPIX
  }).get('LST');
  return ee.Number(ee.Algorithms.If(v, v, 0));
}

// ---- per city x year decomposition -----------------------------------
function diagnose(cityName, year) {
  var roi     = ROIS[cityName];
  var isEarly = year < 2013;
  var coll    = (isEarly ? L5L7 : L8L9)
    .filterBounds(roi)
    .filterDate(year + '-04-01', year + '-06-30')
    .filter(ee.Filter.lt('CLOUD_COVER', CLOUD_MAX));
  var band = isEarly ? 'ST_B6' : 'ST_B10';

  // median composite -> LST, mask NOT applied
  var lst = coll.median().clip(roi).select(band)
    .multiply(LST_MULT).add(LST_ADD).subtract(LST_K2C)
    .rename('LST');

  var stats = lst.reduceRegion({
    reducer: ee.Reducer.min()
      .combine({reducer2: ee.Reducer.mean(),   sharedInputs: true})
      .combine({reducer2: ee.Reducer.max(),    sharedInputs: true})
      .combine({reducer2: ee.Reducer.stdDev(), sharedInputs: true}),
    geometry: roi, scale: SCALE, maxPixels: MAXPIX
  });

  var nWithData = countPix(lst, roi);
  var nBelow    = countPix(lst.updateMask(lst.lt(LST_LO)), roi);
  var nAbove    = countPix(lst.updateMask(lst.gt(LST_HI)), roi);
  var validOnly = lst.updateMask(lst.gte(LST_LO).and(lst.lte(LST_HI)));
  var nValid    = countPix(validOnly, roi);

  var maskedMean = validOnly.reduceRegion({
    reducer: ee.Reducer.mean(), geometry: roi,
    scale: SCALE, maxPixels: MAXPIX
  }).get('LST');

  function pct(n) {
    return ee.Number(ee.Algorithms.If(
      nWithData.gt(0), n.divide(nWithData).multiply(100), 0));
  }

  // dominant loss direction, so the table can be scanned quickly
  var lossType = ee.Algorithms.If(
    nBelow.add(nAbove).eq(0), 'none',
    ee.Algorithms.If(nAbove.gt(nBelow), 'HOT (>60)', 'COLD (<20)'));

  return ee.Feature(null, {
    city:            cityName,
    year:            year,
    sensorEra:       isEarly ? 'L5/L7' : 'L8/L9',
    thermalBand:     band,
    sceneCount:      coll.size(),
    unmasked_min:    stats.get('LST_min'),
    unmasked_mean:   stats.get('LST_mean'),
    unmasked_max:    stats.get('LST_max'),
    unmasked_stdDev: stats.get('LST_stdDev'),
    nWithData:       nWithData,
    nBelow20:        nBelow,
    nAbove60:        nAbove,
    nValid:          nValid,
    pctBelow20:      pct(nBelow),
    pctAbove60:      pct(nAbove),
    pctValid:        pct(nValid),
    lossType:        lossType,
    masked_mean:     maskedMean,
    countCheck:      nWithData.subtract(nBelow).subtract(nAbove).subtract(nValid)
  });
}

// ---- build all 75 records -------------------------------------------
var records = ee.List([]);
ALL_YEARS.forEach(function (yr) {
  CITIES.forEach(function (c) { records = records.add(diagnose(c, yr)); });
});
var fc = ee.FeatureCollection(ee.List(records));

// ---- console: priority years only -----------------------------------
print('================================================================');
print('All-years LST decomposition');
print('================================================================');
print('lossType reads the DOMINANT direction of loss:');
print('   HOT (>60)   upper-bound loss  -- the year-2000 signature');
print('   COLD (<20)  lower-bound loss  -- the 2013 / cloud signature');
print('   none        no pixels outside 20-60 C');
print('Data GAPS show as nWithData below the ROI total (115,575).');
print('countCheck must be 0 on every row.');
print('----------------------------------------------------------------');

var SEL = ['city', 'year', 'sceneCount', 'unmasked_min', 'unmasked_mean',
           'unmasked_max', 'nWithData', 'pctBelow20', 'pctAbove60',
           'pctValid', 'lossType', 'masked_mean', 'countCheck'];

PRINT_YEARS.forEach(function (yr) {
  print('--- year ' + yr + ' ---',
        fc.filter(ee.Filter.eq('year', yr)).select(SEL, null, false));
});

// every city-year where any pixel falls outside the validity range
print('--- all city-years with ANY out-of-range loss ---',
      fc.filter(ee.Filter.lt('pctValid', 99.999)).select(SEL, null, false));

// ---- CSV export: all 75 city-years ---------
Export.table.toDrive({
  collection: fc,
  description: 'Diag_AllYears_LST_Decomposition',
  folder: 'SUHI_outputs',
  fileFormat: 'CSV',
  selectors: ['city', 'year', 'sensorEra', 'thermalBand', 'sceneCount',
              'unmasked_min', 'unmasked_mean', 'unmasked_max',
              'unmasked_stdDev', 'nWithData', 'nBelow20', 'nAbove60',
              'nValid', 'pctBelow20', 'pctAbove60', 'pctValid',
              'lossType', 'masked_mean', 'countCheck']
});

print('');
print('Export task "Diag_AllYears_LST_Decomposition" created -> SUHI_outputs.');
print('Diagnostic only.');