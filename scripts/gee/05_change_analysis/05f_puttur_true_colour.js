// ==========================================================================
// 05f_puttur_true_colour.js
// Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
// --------------------------------------------------------------------------
// Purpose : True-colour (B4/B3/B2) composites of Puttur for the 2013-2016
//           baseline and 2024, on the same scene selection as 05d.
// Output  : Puttur_TrueColour_Baseline_2013_2016 and Puttur_TrueColour_2024
//           rasters (Drive export).
// Used in : Supplementary Figure S5
// Run     : Once, as is.
// ==========================================================================

var roi = ee.Geometry.Rectangle([79.5012, 13.3976, 79.5942, 13.4880]);

// ---- QA_PIXEL cloud/shadow/cirrus mask (same as 05d) ---------------
function maskL2(img) {
  var qa = img.select('QA_PIXEL');
  var m = qa.bitwiseAnd(1 << 1).eq(0)   // dilated cloud
    .and(qa.bitwiseAnd(1 << 2).eq(0))   // cirrus
    .and(qa.bitwiseAnd(1 << 3).eq(0))   // cloud
    .and(qa.bitwiseAnd(1 << 4).eq(0))   // cloud shadow
    .and(qa.bitwiseAnd(1 << 5).eq(0));  // snow
  return img.updateMask(m);
}

// ---- Scale to reflectance and select true-colour bands ----------------------
function toTrueColour(img) {
  return img.select(['SR_B4', 'SR_B3', 'SR_B2'])
    .multiply(0.0000275).add(-0.2)
    .rename(['Red', 'Green', 'Blue']);
}

// ---- Baseline: L8 Apr–Jun 2013–2016 ----------------------------------------
var base = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
  .filterBounds(roi)
  .filter(ee.Filter.calendarRange(2013, 2016, 'year'))
  .filter(ee.Filter.calendarRange(4, 6, 'month'))
  .filter(ee.Filter.lt('CLOUD_COVER', 20))
  .map(maskL2)
  .map(toTrueColour);

var baseComposite = base.median().clip(roi);

print('Baseline scene count (expect 23):', base.size());

// ---- Current: L8+L9 Apr–Jun 2024 -------------------------------------------
var cur = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
  .merge(ee.ImageCollection('LANDSAT/LC09/C02/T1_L2'))
  .filterBounds(roi)
  .filterDate('2024-04-01', '2024-06-30')
  .filter(ee.Filter.lt('CLOUD_COVER', 20))
  .map(maskL2)
  .map(toTrueColour);

var curComposite = cur.median().clip(roi);

print('2024 scene count (expect 14):', cur.size());

// ---- Visual check on map ----------------------------------------------------
var visParams = {min: 0, max: 0.3, bands: ['Red', 'Green', 'Blue']};

Map.centerObject(roi, 13);
Map.addLayer(baseComposite, visParams, 'Baseline 2013–2016 True Colour');
Map.addLayer(curComposite, visParams, '2024 True Colour');
Map.addLayer(roi, {color: 'yellow'}, 'Puttur ROI', false);

// ---- Export to Drive --------------------------------------------------------
var CRS = 'EPSG:32644';
var SCALE_M = 30;
var DRIVE_FOLDER = 'SUHI_outputs';

Export.image.toDrive({
  image: baseComposite,
  description: 'Puttur_TrueColour_Baseline_2013_2016',
  folder: DRIVE_FOLDER,
  fileNamePrefix: 'Puttur_TrueColour_Baseline_2013_2016',
  region: roi,
  scale: SCALE_M,
  crs: CRS,
  maxPixels: 1e9
});

Export.image.toDrive({
  image: curComposite,
  description: 'Puttur_TrueColour_2024',
  folder: DRIVE_FOLDER,
  fileNamePrefix: 'Puttur_TrueColour_2024',
  region: roi,
  scale: SCALE_M,
  crs: CRS,
  maxPixels: 1e9
});

print('');
print('2 export tasks created. Run them in the Tasks tab.');
print('Files will appear in Drive → SUHI_outputs:');
print('  Puttur_TrueColour_Baseline_2013_2016.tif');
print('  Puttur_TrueColour_2024.tif');