// ==========================================================================
// 04e_utsi_download_urls.js
// Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
// --------------------------------------------------------------------------
// Purpose : Direct download links (getDownloadURL) for the same V0 rasters
//           as 04d, as an alternative to the Drive export.
// Output  : Console URLs.
// Used in : Figures 4 and 5 (input rasters)
// Run     : Once per city (edit the CONFIG block).
// ==========================================================================

// ── CONFIG - run once per city, change these 2 lines each time ──────
// var CITY_NAME = 'Puttur';
// var ROI = ee.Geometry.Rectangle([79.5012, 13.3976, 79.5942, 13.4880]);

// var CITY_NAME = 'Tirupati';
// var ROI = ee.Geometry.Rectangle([79.3727, 13.5836, 79.4657, 13.6740]);

var CITY_NAME = 'Chittoor';
var ROI = ee.Geometry.Rectangle([79.0538, 13.1720, 79.1468, 13.2624]);
// Tirupati: [79.3727, 13.5836, 79.4657, 13.6740]
// Chittoor: [79.0538, 13.1720, 79.1468, 13.2624]
// Puttur:   [79.5012, 13.3976, 79.5942, 13.4880]

var RANGE = {
  LST:  {min:  20.011830, max: 58.580767},
  NDVI: {min:  -0.229038, max:  0.964278},
  NDBI: {min:  -0.715709, max:  0.309251},
  NDWI: {min:  -0.972100, max:  0.606443}
};
var WEIGHTS_V0 = {LST: +0.344, NDVI: -0.333, NDBI: +0.316, NDWI: -0.007};

var REFL_SCALE = 0.0000275, REFL_OFFSET = -0.2;
var L8L9 = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
  .merge(ee.ImageCollection('LANDSAT/LC09/C02/T1_L2'));

function makeComposite(collection, roi) {
  var median = collection.median().clip(roi);
  var lst = median.select('ST_B10').multiply(0.00341802).add(149).subtract(273.15).rename('LST');
  var scaled = median.select(['SR_B3','SR_B4','SR_B5','SR_B6']).multiply(REFL_SCALE).add(REFL_OFFSET);
  var ndvi = scaled.normalizedDifference(['SR_B5','SR_B4']).rename('NDVI');
  var ndbi = scaled.normalizedDifference(['SR_B6','SR_B5']).rename('NDBI');
  var ndwi = scaled.normalizedDifference(['SR_B3','SR_B6']).rename('NDWI');
  var mask = lst.gte(20).and(lst.lte(60));
  return ee.Image.cat([lst, ndvi, ndbi, ndwi]).updateMask(mask);
}
function normFixed(image, bandName) {
  var r = RANGE[bandName];
  return image.select(bandName).subtract(r.min).divide(r.max - r.min).rename(bandName + '_n');
}
function normAll(comp) {
  return ee.Image.cat([normFixed(comp,'LST'), normFixed(comp,'NDVI'),
                        normFixed(comp,'NDBI'), normFixed(comp,'NDWI')]);
}
function utsiV0(normImg) {
  var w = WEIGHTS_V0;
  return normImg.select('LST_n').multiply(w.LST)
    .add(normImg.select('NDVI_n').multiply(w.NDVI))
    .add(normImg.select('NDBI_n').multiply(w.NDBI))
    .add(normImg.select('NDWI_n').multiply(w.NDWI))
    .rename('UTSI_V0');
}

var currentCol = L8L9.filterBounds(ROI).filterDate('2024-04-01','2024-06-30').filter(ee.Filter.lt('CLOUD_COVER',20));
var currentComp = makeComposite(currentCol, ROI);
var currentNorm = normAll(currentComp);
var utsi_cur = utsiV0(currentNorm);

var baselineCol = L8L9.filterBounds(ROI).filter(ee.Filter.calendarRange(4,6,'month'))
  .filter(ee.Filter.calendarRange(2013,2022,'year')).filter(ee.Filter.lt('CLOUD_COVER',20));
var baselineComp = makeComposite(baselineCol, ROI);
var baselineNorm = normAll(baselineComp);
var utsi_base = utsiV0(baselineNorm);

var utsi_chg = utsi_cur.subtract(utsi_base).rename('UTSI_V0_change');

print('=== Direct download links -', CITY_NAME, '===');
print('UTSI_V0_Current_' + CITY_NAME + '_FIXED URL:',
  utsi_cur.getDownloadURL({region: ROI, scale: 30, crs: 'EPSG:32644', format: 'GEO_TIFF'}));
print('UTSI_V0_Change_' + CITY_NAME + '_FIXED URL:',
  utsi_chg.getDownloadURL({region: ROI, scale: 30, crs: 'EPSG:32644', format: 'GEO_TIFF'}));
print('Click each link to download directly to your computer (no Drive, no export task).');