// ==========================================================================
// 02g_qa_pixel_efficacy.js
// Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
// --------------------------------------------------------------------------
// Purpose : Rebuilds the anomalous composites with no QA mask, with the
//           fill/cloud/shadow bits, and with the conventional Collection 2
//           cloud mask, and compares the results.
// Output  : Console and CSV.
// Used in : Sections 3.1 and 4.1
// Run     : Once, as is.
// ==========================================================================

var ROIS = {
  Tirupati: ee.Geometry.Rectangle([79.3727, 13.5836, 79.4657, 13.6740]),
  Chittoor: ee.Geometry.Rectangle([79.0538, 13.1720, 79.1468, 13.2624]),
  Puttur:   ee.Geometry.Rectangle([79.5012, 13.3976, 79.5942, 13.4880])
};

var L5L7 = ee.ImageCollection('LANDSAT/LT05/C02/T1_L2')
  .merge(ee.ImageCollection('LANDSAT/LE07/C02/T1_L2'));
var L8L9 = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
  .merge(ee.ImageCollection('LANDSAT/LC09/C02/T1_L2'));

var CLOUD_MAX = 20;
var LST_MULT  = 0.00341802;
var LST_ADD   = 149;
var LST_K2C   = 273.15;
var LST_LO    = 20;
var LST_HI    = 60;
var SCALE     = 30;
var MAXPIX    = 1e9;
var ROI_TOTAL = 115575;   // geographic-grid ROI total at nominal 30 m

// ---- test set -------------------------------------------------------
var TESTS = [
  // COLD cluster
  {city: 'Tirupati', year: 2013, group: 'COLD'},
  {city: 'Chittoor', year: 2013, group: 'COLD'},
  {city: 'Puttur',   year: 2013, group: 'COLD'},
  {city: 'Chittoor', year: 2018, group: 'COLD'},
  // HOT cluster
  {city: 'Tirupati', year: 2000, group: 'HOT'},
  {city: 'Chittoor', year: 2000, group: 'HOT'},
  {city: 'Puttur',   year: 2000, group: 'HOT'},
  {city: 'Puttur',   year: 2005, group: 'HOT'},
  // clean controls
  {city: 'Tirupati', year: 2002, group: 'control'},
  {city: 'Chittoor', year: 2002, group: 'control'},
  {city: 'Puttur',   year: 2002, group: 'control'},
  {city: 'Chittoor', year: 2017, group: 'control'}
];
var VARIANTS = ['none', 'methods', 'standard'];

// ---- QA mask --------------------------------------------------------
function maskBits(variant, isEarly) {
  if (variant === 'none')    return [];
  if (variant === 'methods') return [0, 3, 4];
  return isEarly ? [0, 1, 3, 4] : [0, 1, 2, 3, 4];   // standard
}

function applyQA(img, bits) {
  if (bits.length === 0) return img;
  var qa = img.select('QA_PIXEL');
  var keep = ee.Image(1);
  bits.forEach(function (b) {
    keep = keep.and(qa.bitwiseAnd(1 << b).eq(0));
  });
  return img.updateMask(keep);
}

function countPix(img, roi) {
  var v = img.reduceRegion({
    reducer: ee.Reducer.count(), geometry: roi,
    scale: SCALE, maxPixels: MAXPIX
  }).get('LST');
  return ee.Number(ee.Algorithms.If(v, v, 0));
}

// ---- one city-year under one variant --------------------------------
function evaluate(t, variant) {
  var roi     = ROIS[t.city];
  var isEarly = t.year < 2013;
  var band    = isEarly ? 'ST_B6' : 'ST_B10';
  var bits    = maskBits(variant, isEarly);

  var coll = (isEarly ? L5L7 : L8L9)
    .filterBounds(roi)
    .filterDate(t.year + '-04-01', t.year + '-06-30')
    .filter(ee.Filter.lt('CLOUD_COVER', CLOUD_MAX))
    .map(function (img) { return applyQA(img, bits); });

  // same compositing as the extraction scripts: per-pixel median, then LST
  var lst = coll.median().clip(roi).select(band)
    .multiply(LST_MULT).add(LST_ADD).subtract(LST_K2C)
    .rename('LST');

  var stats = lst.reduceRegion({
    reducer: ee.Reducer.min()
      .combine({reducer2: ee.Reducer.mean(), sharedInputs: true})
      .combine({reducer2: ee.Reducer.max(),  sharedInputs: true}),
    geometry: roi, scale: SCALE, maxPixels: MAXPIX
  });

  var nData  = countPix(lst, roi);
  var nBelow = countPix(lst.updateMask(lst.lt(LST_LO)), roi);
  var nAbove = countPix(lst.updateMask(lst.gt(LST_HI)), roi);
  var valid  = lst.updateMask(lst.gte(LST_LO).and(lst.lte(LST_HI)));
  var nValid = countPix(valid, roi);

  var annual = valid.reduceRegion({
    reducer: ee.Reducer.mean(), geometry: roi,
    scale: SCALE, maxPixels: MAXPIX
  }).get('LST');

  function pctOf(n, d) {
    return ee.Number(ee.Algorithms.If(d.gt(0), n.divide(d).multiply(100), 0));
  }

  return ee.Feature(null, {
    group:          t.group,
    city:           t.city,
    year:           t.year,
    variant:        variant,
    qa_bits:        bits.join(','),
    sceneCount:     coll.size(),
    n_data:         nData,
    pct_roi_kept:   pctOf(nData, ee.Number(ROI_TOTAL)),
    unmasked_min:   stats.get('LST_min'),
    unmasked_mean:  stats.get('LST_mean'),
    unmasked_max:   stats.get('LST_max'),
    pct_below20:    pctOf(nBelow, nData),
    pct_above60:    pctOf(nAbove, nData),
    pct_valid:      pctOf(nValid, nData),
    annual_mean:    annual,          // the value that would reach the series
    countCheck:     nData.subtract(nBelow).subtract(nAbove).subtract(nValid)
  });
}

// ---- assemble -------------------------------------------------------
var recs = ee.List([]);
TESTS.forEach(function (t) {
  VARIANTS.forEach(function (v) { recs = recs.add(evaluate(t, v)); });
});
var fc = ee.FeatureCollection(ee.List(recs));

// ---- console --------------------------------------------------------
print('================================================================');
print('QA_PIXEL efficacy test -- none vs methods vs standard');
print('================================================================');
print('pct_roi_kept : share of the ROI with any data after masking');
print('pct_below20 / pct_above60 / pct_valid : of pixels WITH data');
print('annual_mean  : 20-60 C masked mean -- what would enter the series');
print('countCheck must be 0 on every row (median composites).');
print('');
print('READ:  COLD rows -- does pct_below20 collapse, and is the');
print('       annual_mean back in range?');
print('       HOT rows   -- does pct_above60 PERSIST? (predicted: yes)');
print('       controls   -- essentially unchanged? (predicted: yes)');
print('----------------------------------------------------------------');

var SEL = ['city', 'year', 'variant', 'sceneCount', 'pct_roi_kept',
           'unmasked_min', 'unmasked_mean', 'unmasked_max',
           'pct_below20', 'pct_above60', 'pct_valid', 'annual_mean',
           'countCheck'];

['COLD', 'HOT', 'control'].forEach(function (g) {
  print('--- ' + g + ' ---',
        fc.filter(ee.Filter.eq('group', g)).select(SEL, null, false));
});

Export.table.toDrive({
  collection: fc,
  description: 'Diag_QAPIXEL_Efficacy',
  folder: 'SUHI_outputs',
  fileFormat: 'CSV',
  selectors: ['group', 'city', 'year', 'variant', 'qa_bits', 'sceneCount',
              'n_data', 'pct_roi_kept', 'unmasked_min', 'unmasked_mean',
              'unmasked_max', 'pct_below20', 'pct_above60', 'pct_valid',
              'annual_mean', 'countCheck']
});

print('');
print('Export task "Diag_QAPIXEL_Efficacy" created -> SUHI_outputs.');
print('Diagnostic only. Nothing downstream modified.');