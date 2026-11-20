// ==========================================================================
// 03b_overlap_lst_comparison.js
// Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
// --------------------------------------------------------------------------
// Purpose : Pixel-by-pixel L8 minus L7 LST difference for matched scene
//           pairs after QA_PIXEL fill, cloud and shadow masking; reports
//           the valid-pixel fraction of each scene.
// Output  : Console only.
// Used in : Section 4.1
// Run     : Once per city (edit selectedCity).
// ==========================================================================

// ── CONFIG — change this block only between city runs ────────────────
var selectedCity = 'Tirupati';
var roi = ee.Geometry.Rectangle([79.3727, 13.5836, 79.4657, 13.6740]);
var pairs = [
  {l7: '2014-04-17', l8: '2014-04-25'},
  {l7: '2014-05-03', l8: '2014-04-25'},
  {l7: '2014-05-03', l8: '2014-05-11'},
  {l7: '2015-04-20', l8: '2015-04-28'},
  {l7: '2015-05-06', l8: '2015-04-28'},
  {l7: '2015-05-22', l8: '2015-05-30'},
  {l7: '2015-06-07', l8: '2015-05-30'},
  {l7: '2016-04-06', l8: '2016-04-14'},
  {l7: '2016-04-22', l8: '2016-04-14'},
  {l7: '2016-04-22', l8: '2016-04-30'},
  {l7: '2016-05-24', l8: '2016-06-01'},
  {l7: '2017-04-09', l8: '2017-04-01'},
  {l7: '2017-04-09', l8: '2017-04-17'},
  {l7: '2017-04-25', l8: '2017-04-17'},
  {l7: '2017-04-25', l8: '2017-05-03'}
];

// Chittoor:
// var selectedCity = 'Chittoor';
// var roi = ee.Geometry.Rectangle([79.0538, 13.1720, 79.1468, 13.2624]);
// var pairs = [
//   {l7: '2014-04-17', l8: '2014-04-25'},
//   {l7: '2014-05-03', l8: '2014-04-25'},
//   {l7: '2015-06-07', l8: '2015-05-30'},
//   {l7: '2016-04-06', l8: '2016-04-14'},
//   {l7: '2016-04-22', l8: '2016-04-14'},
//   {l7: '2016-04-22', l8: '2016-04-30'},
//   {l7: '2016-05-24', l8: '2016-06-01'},
//   {l7: '2017-04-09', l8: '2017-04-01'},
//   {l7: '2017-04-09', l8: '2017-04-17'},
//   {l7: '2017-04-25', l8: '2017-04-17'},
//   {l7: '2017-04-25', l8: '2017-05-03'}
// ];

// Puttur (1-day-gap pairs — strongest comparison):
// var selectedCity = 'Puttur';
// var roi = ee.Geometry.Rectangle([79.5012, 13.3976, 79.5942, 13.4880]);
// var pairs = [
//   {l7: '2014-04-01', l8: '2014-04-02'},
//   {l7: '2014-04-17', l8: '2014-04-18'},
//   {l7: '2014-05-12', l8: '2014-05-11'},
//   {l7: '2014-05-28', l8: '2014-05-27'},
//   {l7: '2015-04-29', l8: '2015-04-28'},
//   {l7: '2016-04-06', l8: '2016-04-07'},
//   {l7: '2016-04-22', l8: '2016-04-23'},
//   {l7: '2017-04-02', l8: '2017-04-01'},
//   {l7: '2017-04-09', l8: '2017-04-10'},
//   {l7: '2017-04-18', l8: '2017-04-17'},
//   {l7: '2017-04-25', l8: '2017-04-26'},
//   {l7: '2017-05-04', l8: '2017-05-03'},
//   {l7: '2017-06-05', l8: '2017-06-04'}
// ];
// ─────────────────────────────────────────────────────────────────────

print('=== L7/L8 overlap, LST — ' + selectedCity + ' ===');
print('Testing ' + pairs.length + ' near-coincident pairs, April-June only, QA-masked');

// QA_PIXEL bit positions are IDENTICAL for L7 and L8 Collection 2
function cloudMask(img) {
  var qa = img.select('QA_PIXEL');
  var cloud = qa.bitwiseAnd(1 << 3).eq(0);       // bit 3 = cloud
  var shadow = qa.bitwiseAnd(1 << 4).eq(0);      // bit 4 = cloud shadow
  var fill = qa.bitwiseAnd(1 << 0).eq(0);        // bit 0 = fill
  return cloud.and(shadow).and(fill);
}

function getL7LST(dateStr, roi) {
  var d = ee.Date(dateStr);
  var img = ee.ImageCollection('LANDSAT/LE07/C02/T1_L2')
    .filterBounds(roi)
    .filterDate(d, d.advance(1, 'day'))
    .first();
  img = ee.Image(img);
  var mask = cloudMask(img);
  var lst = img.select('ST_B6')
    .multiply(0.00341802).add(149).subtract(273.15)
    .rename('LST_L7')
    .updateMask(mask);
  return lst;
}

function getL8LST(dateStr, roi) {
  var d = ee.Date(dateStr);
  var img = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
    .filterBounds(roi)
    .filterDate(d, d.advance(1, 'day'))
    .first();
  img = ee.Image(img);
  var mask = cloudMask(img);
  var lst = img.select('ST_B10')
    .multiply(0.00341802).add(149).subtract(273.15)
    .rename('LST_L8')
    .updateMask(mask);
  return lst;
}

pairs.forEach(function(pair, i) {
  var lst_l7 = getL7LST(pair.l7, roi);
  var lst_l8 = getL8LST(pair.l8, roi);

  // Report valid pixel counts so contamination is visible, not hidden
  var validL7 = lst_l7.reduceRegion({
    reducer: ee.Reducer.count(), geometry: roi, scale: 30, maxPixels: 1e9
  });
  var validL8 = lst_l8.reduceRegion({
    reducer: ee.Reducer.count(), geometry: roi, scale: 30, maxPixels: 1e9
  });

  var stats_l7 = lst_l7.reduceRegion({
    reducer: ee.Reducer.mean(), geometry: roi, scale: 30, maxPixels: 1e9
  });
  var stats_l8 = lst_l8.reduceRegion({
    reducer: ee.Reducer.mean(), geometry: roi, scale: 30, maxPixels: 1e9
  });

  // Pixel-level difference requires BOTH images valid at same pixel --
  // updateMask on both, then combine, so diff only computed where
  // both scenes are cloud-free at that location
  var diff = lst_l8.subtract(lst_l7).rename('LST_diff');
  var diffStats = diff.reduceRegion({
    reducer: ee.Reducer.mean().combine({reducer2: ee.Reducer.stdDev(), sharedInputs: true})
      .combine({reducer2: ee.Reducer.count(), sharedInputs: true}),
    geometry: roi, scale: 30, maxPixels: 1e9
  });

  print('Pair ' + i + ':  L7=' + pair.l7 + '  L8=' + pair.l8);
  print('  Valid pixels — L7:', validL7.get('LST_L7'), ' L8:', validL8.get('LST_L8'));
  print('  L7 mean LST (masked):', stats_l7.get('LST_L7'));
  print('  L8 mean LST (masked):', stats_l8.get('LST_L8'));
  print('  Pixel-level L8-minus-L7 mean/stdDev/n:', diffStats);
  print('  (If valid pixel count is near 0, this pair is fully cloud-contaminated');
  print('   in at least one scene — exclude from interpretation entirely)');
});

print('');
print('=== INTERPRETATION GUIDE ===');
print('First check valid pixel counts per pair -- exclude any pair where');
print('either scene has near-zero valid pixels (fully clouded).');
print('THEN look at the pattern of L8-minus-L7 differences across');
print('remaining clean pairs. A consistent step of about 3.4-3.7 C');
print('(L8 cooler) would appear as same-sign differences; a scattered,');
print('low-magnitude or bidirectional pattern among clean pairs would');
print('not support such a step.');