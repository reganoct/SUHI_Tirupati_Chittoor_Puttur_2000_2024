// ==========================================================================
// 02d_year2000_lst_distribution.js
// Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
// --------------------------------------------------------------------------
// Purpose : Unmasked LST distribution for 2000, with 2002 as a clean
//           control and 2013 as a known cold case. Counts pixels above
//           60 C, below 20 C and without data separately.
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

// ---- Collections (C2L2) ---------------------------------------------
var L5L7 = ee.ImageCollection('LANDSAT/LT05/C02/T1_L2')
  .merge(ee.ImageCollection('LANDSAT/LE07/C02/T1_L2'));
var L8L9 = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
  .merge(ee.ImageCollection('LANDSAT/LC09/C02/T1_L2'));

// ---- constants (as in the extraction scripts) ------------------------------
var CLOUD_MAX = 20;          // scene-level pre-screen
var LST_MULT  = 0.00341802;
var LST_ADD   = 149;
var LST_K2C   = 273.15;
var LST_LO    = 20;          // operative validity range (lower)
var LST_HI    = 60;          // operative validity range (upper)
var SCALE     = 30;
var MAXPIX    = 1e9;

var DIAG_YEARS = [2000, 2002, 2013];
var CITIES     = ['Tirupati', 'Chittoor', 'Puttur'];

// ---- helper: count pixels of a single-band masked image --------------
function countPix(img, roi) {
  var v = img.reduceRegion({
    reducer: ee.Reducer.count(), geometry: roi,
    scale: SCALE, maxPixels: MAXPIX
  }).get('LST');
  return ee.Number(ee.Algorithms.If(v, v, 0));
}

// ---- per city x year diagnostic --------------------------------------
function diagnose(cityName, year) {
  var roi     = ROIS[cityName];
  var isEarly = year < 2013;                       // client-side literal
  var coll    = (isEarly ? L5L7 : L8L9)
    .filterBounds(roi)
    .filterDate(year + '-04-01', year + '-06-30')
    .filter(ee.Filter.lt('CLOUD_COVER', CLOUD_MAX));
  var band = isEarly ? 'ST_B6' : 'ST_B10';

  // median composite -> LST, as in the extraction composite,
  // but WITHOUT the validity mask so we can see the raw distribution.
  var lst = coll.median().clip(roi).select(band)
    .multiply(LST_MULT).add(LST_ADD).subtract(LST_K2C)
    .rename('LST');

  // unmasked distribution stats
  var stats = lst.reduceRegion({
    reducer: ee.Reducer.min()
      .combine({reducer2: ee.Reducer.mean(),   sharedInputs: true})
      .combine({reducer2: ee.Reducer.max(),    sharedInputs: true})
      .combine({reducer2: ee.Reducer.stdDev(), sharedInputs: true}),
    geometry: roi, scale: SCALE, maxPixels: MAXPIX
  });

  // decomposition -- all four counts on the LST band's own grid,
  // so they are directly comparable (nWithData is the reference).
  var nWithData = countPix(lst, roi);
  var nBelow    = countPix(lst.updateMask(lst.lt(LST_LO)), roi);
  var nAbove    = countPix(lst.updateMask(lst.gt(LST_HI)), roi);
  var nValid    = countPix(
    lst.updateMask(lst.gte(LST_LO).and(lst.lte(LST_HI))), roi);

  // masked (operative) mean -- the value that reaches the master CSV
  var maskedMean = lst
    .updateMask(lst.gte(LST_LO).and(lst.lte(LST_HI)))
    .reduceRegion({
      reducer: ee.Reducer.mean(), geometry: roi,
      scale: SCALE, maxPixels: MAXPIX
    }).get('LST');

  var pctAbove = ee.Number(ee.Algorithms.If(
    nWithData.gt(0), nAbove.divide(nWithData).multiply(100), 0));
  var pctBelow = ee.Number(ee.Algorithms.If(
    nWithData.gt(0), nBelow.divide(nWithData).multiply(100), 0));
  var pctValid = ee.Number(ee.Algorithms.If(
    nWithData.gt(0), nValid.divide(nWithData).multiply(100), 0));

  return ee.Feature(null, {
    city:        cityName,
    year:        year,
    sensorEra:   isEarly ? 'L5/L7' : 'L8/L9',
    thermalBand: band,
    sceneCount:  coll.size(),
    // raw, unmasked distribution -- THE KEY NUMBERS
    unmasked_min:    stats.get('LST_min'),
    unmasked_mean:   stats.get('LST_mean'),
    unmasked_max:    stats.get('LST_max'),
    unmasked_stdDev: stats.get('LST_stdDev'),
    // decomposition of why pixels are lost
    nWithData:   nWithData,
    nBelow20:    nBelow,
    nAbove60:    nAbove,
    nValid:      nValid,
    pctBelow20:  pctBelow,
    pctAbove60:  pctAbove,
    pctValid:    pctValid,
    // the value that actually reaches the master CSV
    masked_mean: maskedMean,
    // integrity check: should be 0
    countCheck:  nWithData.subtract(nBelow).subtract(nAbove).subtract(nValid)
  });
}

// ---- run ------------------------------------------------------------
print('================================================================');
print('Year-2000 LST distribution diagnostic');
print('================================================================');
print('Reading the result:');
print('  pctAbove60 large  -> HOT artifact: mask truncates the top,');
print('                       surviving mean clings to the 60 C ceiling.');
print('                       Confirms the L7 early-mission hypothesis.');
print('  pctBelow20 large  -> COLD artifact (the Tirupati-2013 pattern).');
print('  both small, but nWithData << ROI total (~112,000)');
print('                    -> cloud GAPS in the median, not a thermal');
print('                       value problem at all.');
print('  countCheck must be 0 for every row.');
print('');
print('Validation anchor: Tirupati 2013 should show the COLD pattern');
print('(manuscript: mean below 0 C, max below 18 C). If it does not,');
print('distrust this diagnostic before interpreting year 2000.');
print('----------------------------------------------------------------');

var records = ee.List([]);
DIAG_YEARS.forEach(function (yr) {
  CITIES.forEach(function (c) {
    records = records.add(diagnose(c, yr));
  });
});
var fc = ee.FeatureCollection(ee.List(records));

print('All 9 diagnostic records:', fc);

// focused views, so the decisive numbers are easy to read off
DIAG_YEARS.forEach(function (yr) {
  print('--- year ' + yr + ' ---',
        fc.filter(ee.Filter.eq('year', yr))
          .select(['city', 'sceneCount', 'unmasked_min', 'unmasked_mean',
                   'unmasked_max', 'nWithData', 'pctBelow20', 'pctAbove60',
                   'pctValid', 'masked_mean', 'countCheck'], null, false));
});

print('');
print('No exports created -- console diagnostic only.');