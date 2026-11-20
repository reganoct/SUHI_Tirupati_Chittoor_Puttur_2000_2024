// ==========================================================================
// 02c_year2000_scene_dates.js
// Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
// --------------------------------------------------------------------------
// Purpose : Lists acquisition dates and scene IDs of the 2000 Landsat 5/7
//           scenes (CLOUD_COVER < 20) for each region.
// Output  : Console only.
// Used in : Section 4.1 (year-2000 composites)
// Run     : Once, as is.
// ==========================================================================

// ── ROIs (study-region coordinates) ─────────────────────────────────────
var rois = {
  Tirupati: ee.Geometry.Rectangle([79.3727, 13.5836, 79.4657, 13.6740]),
  Chittoor: ee.Geometry.Rectangle([79.0538, 13.1720, 79.1468, 13.2624]),
  Puttur:   ee.Geometry.Rectangle([79.5012, 13.3976, 79.5942, 13.4880])
};

// ── Landsat 5 & 7 collections (Collection 2 Level 2) ─────────────────────
var l5 = ee.ImageCollection('LANDSAT/LT05/C02/T1_L2');
var l7 = ee.ImageCollection('LANDSAT/LE07/C02/T1_L2');

// ── Query each city ──────────────────────────────────────────────────────
var cities = ['Tirupati', 'Chittoor', 'Puttur'];

cities.forEach(function(city) {
  var roi = rois[city];

  var scenes = l5.merge(l7)
    .filterBounds(roi)
    .filterDate('2000-01-01', '2000-12-31')
    .filter(ee.Filter.lt('CLOUD_COVER', 20));

  // Print count
  print(city + ' — scene count:', scenes.size());

  // Print each scene's date, ID, cloud cover, and satellite
  var info = scenes.map(function(img) {
    return ee.Feature(null, {
      city: city,
      date: img.date().format('YYYY-MM-dd'),
      scene_id: img.get('LANDSAT_PRODUCT_ID'),
      satellite: img.get('SPACECRAFT_ID'),
      cloud_cover: img.get('CLOUD_COVER'),
      sun_elevation: img.get('SUN_ELEVATION')
    });
  });

  print(city + ' — scene details:', info);
});