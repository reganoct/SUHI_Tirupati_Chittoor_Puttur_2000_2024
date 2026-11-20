// ==========================================================================
// 07a_fig1_landcover.js
// Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
// --------------------------------------------------------------------------
// Purpose : ESA WorldCover v200 (2021, 10 m) land cover clipped to the
//           three study regions, with the region boundaries.
// Output  : Fig1_LULC_<City> rasters and Fig1_ROI_Boundaries (Drive
//           export); the map layout is composed in QGIS.
// Used in : Figure 1
// Run     : Once, as is.
// ==========================================================================

// --- ROIs: study-region coordinates (0.093° × 0.0904°) ---
var tirupati = ee.Geometry.Rectangle([79.3727, 13.5836, 79.4657, 13.6740]);
var chittoor = ee.Geometry.Rectangle([79.0538, 13.1720, 79.1468, 13.2624]);
var puttur   = ee.Geometry.Rectangle([79.5012, 13.3976, 79.5942, 13.4880]);

var rois = ee.FeatureCollection([
  ee.Feature(tirupati, {name: 'Tirupati'}),
  ee.Feature(chittoor, {name: 'Chittoor'}),
  ee.Feature(puttur,   {name: 'Puttur'})
]);

// --- ESA WorldCover v200 (2021, 10 m) ---
var worldcover = ee.ImageCollection('ESA/WorldCover/v200').first().select('Map');

// --- ESA standard class palette (full 11-class legend for Fig. 1 key) ---
var wcVis = {
  min: 10, max: 100,
  palette: [
    '006400','ffbb22','ffff4c','f096ff','fa0000',
    'b4b4b4','f0f0f0','0064c8','0096a0','00cf75','fae6a0'
  ]
};
var wcLabels = ['Tree cover','Shrubland','Grassland','Cropland','Built-up',
  'Bare/sparse veg.','Snow/ice','Water','Wetland','Mangroves','Moss/lichen'];
var wcCodes = [10,20,30,40,50,60,70,80,90,95,100];

// --- Clip per city ---
var wc_tirupati = worldcover.clip(tirupati);
var wc_chittoor = worldcover.clip(chittoor);
var wc_puttur   = worldcover.clip(puttur);

// --- Preview ---
Map.centerObject(rois, 9);
Map.addLayer(wc_tirupati, wcVis, 'LULC Tirupati');
Map.addLayer(wc_chittoor, wcVis, 'LULC Chittoor');
Map.addLayer(wc_puttur,   wcVis, 'LULC Puttur');
Map.addLayer(rois.style({color: 'black', fillColor: '00000000', width: 2}), {}, 'ROI boundaries');

// --- Class-area stats (for caption/Table S3; verify in console before citing) ---
var computeAreaStats = function(image, roi, cityName) {
  var areaImage = ee.Image.pixelArea().divide(1e6); // km²
  wcCodes.forEach(function(cls, i) {
    var mask = image.eq(cls);
    var area = areaImage.updateMask(mask).reduceRegion({
      reducer: ee.Reducer.sum(), geometry: roi, scale: 10, maxPixels: 1e9
    });
    print(cityName + ' — ' + wcLabels[i] + ' (class ' + cls + ') km²:', area.get('area'));
  });
};
computeAreaStats(worldcover, tirupati, 'Tirupati');
computeAreaStats(worldcover, chittoor, 'Chittoor');
computeAreaStats(worldcover, puttur, 'Puttur');

// --- Export LULC rasters (for QGIS/PyQGIS cartographic finishing) ---
['Tirupati','Chittoor','Puttur'].forEach(function(name, idx) {
  var img = [wc_tirupati, wc_chittoor, wc_puttur][idx];
  var roi = [tirupati, chittoor, puttur][idx];
  Export.image.toDrive({
    image: img,
    description: 'Fig1_LULC_' + name,
    folder: 'SUHI_outputs',
    region: roi,
    scale: 10,
    crs: 'EPSG:32644',
    maxPixels: 1e9,
    fileFormat: 'GeoTIFF'
  });
});

// --- Export ROI boundary vectors (for overlay/graticule alignment in QGIS) ---
Export.table.toDrive({
  collection: rois,
  description: 'Fig1_ROI_Boundaries',
  folder: 'SUHI_outputs',
  fileFormat: 'SHP'
});