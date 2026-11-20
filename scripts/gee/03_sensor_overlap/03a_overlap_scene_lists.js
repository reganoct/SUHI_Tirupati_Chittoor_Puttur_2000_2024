// ==========================================================================
// 03a_overlap_scene_lists.js
// Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
// --------------------------------------------------------------------------
// Purpose : Lists near-coincident Landsat 7 and Landsat 8 acquisitions
//           over each region during the 2013-2017 overlap.
// Output  : Console only (date lists used by 03b and 03c).
// Used in : Section 4.1
// Run     : Once, as is.
// ==========================================================================

var cities = {
  Tirupati: {roi: ee.Geometry.Rectangle([79.3727,13.5836,79.4657,13.6740])},
  Chittoor: {roi: ee.Geometry.Rectangle([79.0538,13.1720,79.1468,13.2624])},
  Puttur:   {roi: ee.Geometry.Rectangle([79.5012,13.3976,79.5942,13.4880])}
};

// Overlap window: L8 operational from Feb 2013; L7 continued throughout.
// Search full year range, not just April-June, to maximize chance of
// finding close-in-time pairs (widening season is a deliberate choice
// to find ANY usable pairs -- results will need separate seasonal
// interpretation, not assumed comparable to the April-June study season)
var START = '2013-01-01';
var END   = '2017-12-31';

var MAX_DAY_GAP = 16; // Landsat revisit cycle -- scenes within one
                        // orbital cycle of each other are the closest
                        // achievable "near-coincident" pairs

Object.keys(cities).forEach(function(city) {
  var roi = cities[city].roi;
  print('=== ' + city + ' — L7/L8 SCENES, ' + START + ' to ' + END + ' ===');

  var l7 = ee.ImageCollection('LANDSAT/LE07/C02/T1_L2')
    .filterBounds(roi).filterDate(START, END)
    .filter(ee.Filter.lt('CLOUD_COVER', 20));
  var l8 = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
    .filterBounds(roi).filterDate(START, END)
    .filter(ee.Filter.lt('CLOUD_COVER', 20));

  print('L7 scene count:', l7.size());
  print('L8 scene count:', l8.size());

  var l7dates = l7.aggregate_array('system:time_start');
  var l8dates = l8.aggregate_array('system:time_start');

  print('L7 dates (epoch ms):', l7dates);
  print('L8 dates (epoch ms):', l8dates);
  print('--- Convert above to calendar dates manually to find pairs within '
    + MAX_DAY_GAP + ' days of each other ---');
});