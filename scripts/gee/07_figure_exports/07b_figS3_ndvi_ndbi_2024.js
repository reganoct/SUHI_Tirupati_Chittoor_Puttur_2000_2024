// ==========================================================================
// 07b_figS3_ndvi_ndbi_2024.js
// Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
// --------------------------------------------------------------------------
// Purpose : April-June 2024 NDVI and NDBI composites (absolute values).
//           Same scenes and reflectance scaling as 04a, but indices are
//           computed per scene and then median-composited, with no LST
//           mask (as in 05a / Table 6). Regional means therefore differ
//           slightly from the 04a/04d composite used in Table 5.
// Output  : <City>_NDVI_2024_SCALED and <City>_NDBI_2024_SCALED rasters
//           (Drive export).
// Used in : Supplementary Figure S3
// Run     : Once per city (edit city).
// ==========================================================================

// ---- 1. Study-area ROIs (same as the other scripts) -----------
var ROIS = {
  Tirupati: ee.Geometry.Rectangle([79.3727, 13.5836, 79.4657, 13.6740]),
  Chittoor: ee.Geometry.Rectangle([79.0538, 13.1720, 79.1468, 13.2624]),
  Puttur:   ee.Geometry.Rectangle([79.5012, 13.3976, 79.5942, 13.4880])
};

// ---- 2. Fixed parameters (same as the other scripts) ----------------------------
var YEAR        = 2024;
var START_DATE  = YEAR + '-04-01';
var END_DATE    = YEAR + '-06-30';
var CLOUD_MAX   = 20;                 // CLOUD_COVER < 20 (scene pre-filter)
var CRS         = 'EPSG:32644';
var SCALE_M     = 30;
var DRIVE_FOLDER = 'SUHI_outputs';

// L8/L9 Collection 2 Level-2, band assignment per Supplementary Table S2
var L8L9 = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
  .merge(ee.ImageCollection('LANDSAT/LC09/C02/T1_L2'));

// ---- 3. Scaling + index functions ------------------------------------------
// Reflectance scaling: DN x 0.0000275 - 0.2, applied BEFORE any index
// (Methods, Section 3.2)
function scaleAndIndex(img) {
  var sr = img.select(['SR_B2','SR_B3','SR_B4','SR_B5','SR_B6','SR_B7'])
              .multiply(0.0000275).add(-0.2);
  var ndvi = sr.normalizedDifference(['SR_B5', 'SR_B4']).rename('NDVI'); // (NIR-Red)/(NIR+Red)
  var ndbi = sr.normalizedDifference(['SR_B6', 'SR_B5']).rename('NDBI'); // (SWIR1-NIR)/(SWIR1+NIR)
  return img.addBands(ndvi).addBands(ndbi);
}

// ---- 4. Per-city composite + export ----------------------------------------
var cities = Object.keys(ROIS);

cities.forEach(function(city) {
  var roi = ROIS[city];

  var coll = L8L9
    .filterBounds(roi)
    .filterDate(START_DATE, END_DATE)
    .filter(ee.Filter.lt('CLOUD_COVER', CLOUD_MAX))
    .map(scaleAndIndex);

  // console check: scene count and IDs, so the export is traceable
  print(city + ' 2024 Apr-Jun scene count (CLOUD_COVER<20):', coll.size());
  print(city + ' 2024 scene IDs:', coll.aggregate_array('system:index'));

  // Median composite per pixel (Methods §3.1), clipped to ROI
  var composite = coll.select(['NDVI', 'NDBI']).median().clip(roi);

  // console check: per-city mean NDVI/NDBI, for cross-checking before export
  var stats = composite.reduceRegion({
    reducer: ee.Reducer.mean().combine(ee.Reducer.minMax(), '', true),
    geometry: roi,
    scale: SCALE_M,
    maxPixels: 1e9
  });
  print(city + ' 2024 NDVI/NDBI stats (mean/min/max):', stats);

  Export.image.toDrive({
    image: composite.select('NDVI'),
    description: city + '_NDVI_2024_SCALED',
    folder: DRIVE_FOLDER,
    fileNamePrefix: city + '_NDVI_2024_SCALED',
    region: roi,
    scale: SCALE_M,
    crs: CRS,
    maxPixels: 1e9
  });

  Export.image.toDrive({
    image: composite.select('NDBI'),
    description: city + '_NDBI_2024_SCALED',
    folder: DRIVE_FOLDER,
    fileNamePrefix: city + '_NDBI_2024_SCALED',
    region: roi,
    scale: SCALE_M,
    crs: CRS,
    maxPixels: 1e9
  });
});

// =============================================================================
// After running:
// 1. Check the console output (scene counts, scene IDs, and the
//    mean/min/max stats block for each city) so the composite can be
//    verified before any map is built from it.
// 2. Go to Tasks in the GEE Code Editor and run the 6 export tasks
//    (3 cities x NDVI/NDBI). They land in Drive -> SUHI_outputs ->
//    <City>_NDVI_2024_SCALED.tif / <City>_NDBI_2024_SCALED.tif.
// 3. Download the six files for mapping.
// =============================================================================