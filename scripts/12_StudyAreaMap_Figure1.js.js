// =====================================================================
// SCRIPT 5 FINAL: STUDY AREA OVERVIEW MAP — Figure 1
// =====================================================================
// PURPOSE : Generates Figure 1 — study area location map showing all
//           three city ROIs against Landsat true-colour background
//           with SRTM elevation context for Eastern Ghats.
//
// FIXES FROM PREVIOUS VERSION:
//   1. Background image date range widened to 2023-01-01 to 2024-06-30
//      and cloud threshold relaxed to 20% — prevents empty mosaic
//   2. Export folder changed to Surface_UHI — consistent with all
//      other script outputs for QGIS processing
//   3. ee.Image(0) retained — correct fix for ROI outline rendering
//
// OUTPUT (1 GeoTIFF → Surface_UHI folder):
//   Study_Area_Mosaic_AllCities.tif  →  Figure 1 in manuscript
//
// HOW TO RUN: Paste and run once — no city-switching needed.
// =====================================================================

// ── ROI DEFINITIONS — confirmed validated bounds ─────────────────────
var tirupati = ee.Geometry.Rectangle([79.3727, 13.5836, 79.4657, 13.6740]);
var chittoor = ee.Geometry.Rectangle([79.0538, 13.1720, 79.1468, 13.2624]);
var puttur   = ee.Geometry.Rectangle([79.5012, 13.3976, 79.5942, 13.4880]);

var studyAreas = ee.FeatureCollection([
  ee.Feature(tirupati, {name: 'Tirupati', color: 'FF0000'}),
  ee.Feature(chittoor, {name: 'Chittoor', color: '0000FF'}),
  ee.Feature(puttur,   {name: 'Puttur',   color: '00AA00'})
]);

// 10 km buffer around all three cities combined
var fullExtent = studyAreas.geometry().bounds().buffer(10000);
Map.centerObject(fullExtent, 9);

// ── LANDSAT 9 TRUE-COLOUR BACKGROUND ─────────────────────────────────
// FIX: date range widened to 18 months and cloud threshold relaxed
// to ensure sufficient scenes for a clean mosaic over the corridor
var background = ee.ImageCollection('LANDSAT/LC09/C02/T1_L2')
  .filterBounds(fullExtent)
  .filterDate('2023-01-01', '2024-06-30')        // widened from 6 months
  .filter(ee.Filter.lt('CLOUD_COVER', 20))        // relaxed from 10%
  .median()
  .clip(fullExtent);

var sceneCount = ee.ImageCollection('LANDSAT/LC09/C02/T1_L2')
  .filterBounds(fullExtent)
  .filterDate('2023-01-01', '2024-06-30')
  .filter(ee.Filter.lt('CLOUD_COVER', 20))
  .size();
print('L9 background scenes available:', sceneCount);
print('Expected: 15–40 scenes — if less than 10 widen date range further');

// Surface reflectance scaling: × 0.0000275 + (−0.2)
var trueColour = background
  .select(['SR_B4', 'SR_B3', 'SR_B2'])
  .multiply(0.0000275).add(-0.2)
  .visualize({min: 0.02, max: 0.25, gamma: 1.2});

// ── ROI OUTLINES ──────────────────────────────────────────────────────
// ee.Image(0) — correct approach for painting vector outlines
var outlines = ee.Image(0)
  .paint({featureCollection: studyAreas.filter(ee.Filter.eq('name', 'Tirupati')), color: 1, width: 3})
  .paint({featureCollection: studyAreas.filter(ee.Filter.eq('name', 'Chittoor')), color: 2, width: 3})
  .paint({featureCollection: studyAreas.filter(ee.Filter.eq('name', 'Puttur')),   color: 3, width: 3});

var outlineVis = outlines.visualize({
  min: 0, max: 3,
  palette: ['000000', 'FF0000', '0000FF', '00AA00']
  // 0=black background (masked), 1=Tirupati red, 2=Chittoor blue, 3=Puttur green
});

// Mask value=0 pixels so satellite image shows through
var outlineMasked = outlineVis.updateMask(outlines.gt(0));

// Blend satellite background with city outlines
var finalMap = trueColour.blend(outlineMasked);

// ── MAP LAYERS ────────────────────────────────────────────────────────
Map.addLayer(trueColour,    {}, 'Landsat 9 True Colour Background');
Map.addLayer(outlineMasked, {}, 'City ROI Outlines (Red=Tirupati | Blue=Chittoor | Green=Puttur)');
Map.addLayer(finalMap,      {}, 'Study Area Overview — Figure 1');

// SRTM elevation — Eastern Ghats context (toggle off by default)
var srtm = ee.Image('USGS/SRTMGL1_003').clip(fullExtent);
Map.addLayer(srtm,
  {min: 0, max: 1000, palette: ['006633','E5FFCC','662A00','D8CDCB','F5F5F5']},
  'SRTM Elevation — Eastern Ghats', false);

// ── ROI AREA STATISTICS — Table 1 ────────────────────────────────────
print('');
print('=== ROI AREA STATISTICS FOR TABLE 1 ===');
print('Tirupati ROI area (km²):', tirupati.area(1).divide(1e6));
print('Chittoor ROI area (km²):', chittoor.area(1).divide(1e6));
print('Puttur ROI area (km²):',   puttur.area(1).divide(1e6));
print('Expected: ~78–82 km² each (0.09° × 0.09° at 13°N latitude)');

// ── EXPORT ────────────────────────────────────────────────────────────
Export.image.toDrive({
  image:       finalMap,
  description: 'Study_Area_Mosaic_AllCities',
  folder:      'Surface_UHI',              // consistent with all other outputs
  scale:       30,
  region:      fullExtent,
  crs:         'EPSG:32644',               // UTM Zone 44N — correct for 79°E
  maxPixels:   1e9,
  fileFormat:  'GeoTIFF'
});

print('');
print('=== SCRIPT 5 COMPLETE ===');
print('Export task created: Study_Area_Mosaic_AllCities');
print('Go to Tasks tab → click RUN');
print('Output: Google Drive → Surface_UHI → Study_Area_Mosaic_AllCities.tif');
print('This file = Figure 1 in the manuscript');


// ---

// ### Action order
// ```
// Step 1 → Re-run Script 4 v4 for Chittoor only
//         Check NDBI baseline stats and NDBI fraction appear
//         If OK → click RUN on 4 Chittoor export tasks

// Step 2 → Click RUN on 4 Tirupati export tasks    ← already confirmed
// Step 3 → Click RUN on 4 Puttur export tasks      ← already confirmed

// Step 4 → Run Script 5 (Study Area Map)
//         Check scene count > 10 in console
//         Click RUN on export task

// Step 5 → Proceed to Script 6 (Mann-Kendall)