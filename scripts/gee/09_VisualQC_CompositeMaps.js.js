// =====================================================================
// SCRIPT 3 FINAL: VISUAL QC — ALL THREE CITIES
// =====================================================================
// PURPOSE : Visual quality-control only — no file exports.
//           Verifies Script 2 GeoTIFFs are spatially correct before
//           writing Figures 2, 5, 7, 8 in manuscript.
//
// FIXES FROM PREVIOUS VERSION:
//   1. Beta now hardcoded from Script 7 confirmed values — same values
//      used in Script 2 exports. Eliminates Tirumala Hills elevation
//      gradient problem that was giving wrong beta for Tirupati.
//   2. CV computed dynamically — no hardcoded city-specific reference
//   3. Cooling reference values updated to Script 2 confirmed outputs
//   4. SCEI palette corrected: min −0.7 to max +0.6 (covers negatives)
//   5. Cloud filter kept at 20 to exactly match Script 2 composite
//
// HOW TO RUN:
//   Change the 2 lines in CONFIG block below.
//   Run 3 times — once per city. No Tasks to click.
// =====================================================================

// ── CONFIG — change these 2 lines only between runs ──────────────────
// var selectedCity = 'Tirupati';
// var roi = ee.Geometry.Rectangle([79.3727, 13.5836, 79.4657, 13.6740]);

// var selectedCity = 'Chittoor';
//             var roi = ee.Geometry.Rectangle([79.0538, 13.1720, 79.1468, 13.2624]);
var selectedCity = 'Puttur';
            var roi = ee.Geometry.Rectangle([79.5012, 13.3976, 79.5942, 13.4880]);
// ─────────────────────────────────────────────────────────────────────

var studyYear = 2024;

print('=== SCRIPT 3 FINAL: VISUAL QC FOR ' + selectedCity + ' ===');

// ── STEP 1: REBUILD COMPOSITE — must match Script 2 exactly ──────────
// CLOUD_COVER < 20 — identical to Script 2
var composite = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
  .merge(ee.ImageCollection('LANDSAT/LC09/C02/T1_L2'))
  .filterBounds(roi)
  .filterDate(studyYear + '-04-01', studyYear + '-06-30')
  .filter(ee.Filter.lt('CLOUD_COVER', 20))
  .median()
  .clip(roi);

var sceneCount = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
  .merge(ee.ImageCollection('LANDSAT/LC09/C02/T1_L2'))
  .filterBounds(roi)
  .filterDate(studyYear + '-04-01', studyYear + '-06-30')
  .filter(ee.Filter.lt('CLOUD_COVER', 20))
  .size();
print('Scene count (must match Script 2):',  sceneCount);
print('Expected — Tirupati: 9  |  Chittoor: 5  |  Puttur: 14');

// ── STEP 2: INDICES ───────────────────────────────────────────────────
var lst  = composite.select('ST_B10')
             .multiply(0.00341802).add(149).subtract(273.15)
             .rename('LST');
var ndvi = composite.normalizedDifference(['SR_B5', 'SR_B4']).rename('NDVI');
var ndbi = composite.normalizedDifference(['SR_B6', 'SR_B5']).rename('NDBI');
var ndwi = composite.normalizedDifference(['SR_B3', 'SR_B5']).rename('NDWI');

// ── STEP 3: NORMALISE ─────────────────────────────────────────────────
function normalise(image, bandName) {
  var stats = image.select(bandName).reduceRegion({
    reducer: ee.Reducer.minMax(), geometry: roi, scale: 30, maxPixels: 1e9
  });
  var mn = ee.Number(stats.get(bandName + '_min'));
  var mx = ee.Number(stats.get(bandName + '_max'));
  return image.select(bandName)
    .subtract(mn)
    .divide(mx.subtract(mn).max(0.0001))
    .rename(bandName + '_norm');
}
var lst_n  = normalise(lst,  'LST');
var ndvi_n = normalise(ndvi, 'NDVI');
var ndbi_n = normalise(ndbi, 'NDBI');
var ndwi_n = normalise(ndwi, 'NDWI');

// ── STEP 4: UTSI — PCA weights (same as Script 2) ────────────────────
var w_lst  =  0.152;
var w_ndbi =  0.273;
var w_ndvi = -0.299;
var w_ndwi =  0.276;

var utsi_current = lst_n.multiply(w_lst)
  .add(ndbi_n.multiply(w_ndbi))
  .add(ndvi_n.multiply(w_ndvi))
  .add(ndwi_n.multiply(w_ndwi))
  .rename('UTSI_Current');

// ── STEP 5: BETA — HARDCODED FROM SCRIPT 7 CONFIRMED VALUES ──────────
// DO NOT use reduceRegion + linearFit here.
// Tirupati: Tirumala Hills elevation gradient dominates full-ROI
// regression and gives physically wrong values (−22 to −26).
// Script 7 random sample (n=1000, seed=42) correctly isolates urban
// thermal cooling response for all three cities.
// These are the same values used in Script 2 exports.
var betaLookup = {
  'Tirupati': -10.69,
  'Chittoor': -11.39,
  'Puttur':    -9.34
};
var beta = ee.Number(betaLookup[selectedCity]);

print('');
print('--- BETA COEFFICIENT ---');
print('Beta used (°C per NDVI unit):', beta);
print('Source: Script 7 random sample n=1000 seed=42');
print('Tirupati −10.69 | Chittoor −11.39 | Puttur −9.34');
print('Same values used in Script 2 exports — visual will match TIFFs');

// ── STEP 6: MITIGATION SIMULATION (+20% NDVI) ────────────────────────
var delta_ndvi     = ndvi.multiply(0.20);
var ndvi_mitigated = ndvi.add(delta_ndvi);
var lst_mitigated  = lst.add(delta_ndvi.multiply(beta));

var utsi_mitigated = normalise(lst_mitigated, 'LST').multiply(w_lst)
  .add(ndbi_n.multiply(w_ndbi))
  .add(normalise(ndvi_mitigated, 'NDVI').multiply(w_ndvi))
  .add(ndwi_n.multiply(w_ndwi))
  .rename('UTSI_Mitigated');

var lst_cooling = delta_ndvi.multiply(beta).abs().rename('LST_Cooling');
var delta_utsi  = utsi_current.subtract(utsi_mitigated).rename('delta_UTSI');

// ── STEP 7: SCEI ──────────────────────────────────────────────────────
var scei = delta_utsi
  .divide(delta_ndvi.where(delta_ndvi.abs().lt(0.001), 0.001))
  .rename('SCEI');

// ── STEP 8: QC STATS — compare against Script 2 reference values ─────
print('');
print('--- QC STATS vs SCRIPT 2 REFERENCE ---');

var lstStats = lst.reduceRegion({
  reducer: ee.Reducer.mean()
    .combine({reducer2: ee.Reducer.stdDev(), sharedInputs: true}),
  geometry: roi, scale: 30, maxPixels: 1e9
});
print('LST mean / stdDev:', lstStats);
print('Reference — Tirupati: 41.76°C | Chittoor: 40.88°C | Puttur: 42.62°C');

var utsiStats = utsi_current.reduceRegion({
  reducer: ee.Reducer.mean()
    .combine({reducer2: ee.Reducer.max(),    sharedInputs: true})
    .combine({reducer2: ee.Reducer.stdDev(), sharedInputs: true}),
  geometry: roi, scale: 30, maxPixels: 1e9
});
print('');
print('UTSI mean / max / stdDev:', utsiStats);
print('Reference — Tirupati: 0.218/0.530 | Chittoor: 0.178/0.503 | Puttur: 0.183/0.472');

var sceiStats = scei.reduceRegion({
  reducer: ee.Reducer.mean()
    .combine({reducer2: ee.Reducer.stdDev(), sharedInputs: true})
    .combine({reducer2: ee.Reducer.min(),    sharedInputs: true})
    .combine({reducer2: ee.Reducer.max(),    sharedInputs: true}),
  geometry: roi, scale: 30, maxPixels: 1e9
});
print('');
print('SCEI mean / stdDev / min / max:', sceiStats);

// Dynamic CV — no hardcoded city reference
var sceiMean   = ee.Number(sceiStats.get('SCEI_mean'));
var sceiStdDev = ee.Number(sceiStats.get('SCEI_stdDev'));
var sceiCV     = sceiStdDev.abs().divide(sceiMean.abs()).multiply(100);
print('SCEI CV (%) — must be > 25%:', sceiCV);
print('Reference — Tirupati: 126.2% | Chittoor: 44.7% | Puttur: 29.8%');

var coolingStats = lst_cooling.reduceRegion({
  reducer: ee.Reducer.mean()
    .combine({reducer2: ee.Reducer.max(), sharedInputs: true}),
  geometry: roi, scale: 30, maxPixels: 1e9
});
print('');
print('LST Cooling mean / max (°C):', coolingStats);
print('Reference — Tirupati: 0.389/1.076 | Chittoor: 0.359/0.841 | Puttur: 0.376/0.837');

// ── STEP 9: MAP SETUP ─────────────────────────────────────────────────
Map.centerObject(roi, 13);

// ── COLOUR PALETTES ───────────────────────────────────────────────────
var palLST     = {min:30,   max:50,  palette:['#313695','#74add1','#ffffbf','#f46d43','#a50026']};
var palNDVI    = {min:-0.1, max:0.6, palette:['#d73027','#fee08b','#1a9850']};
var palNDBI    = {min:-0.3, max:0.5, palette:['#1a9850','#ffffbf','#d73027']};
var palNDWI    = {min:-0.3, max:0.3, palette:['#d73027','#ffffbf','#4575b4']};
var palUTSI    = {min:0,    max:0.6, palette:['#2166ac','#92c5de','#fddbc7','#d6604d','#b2182b']};
var palCooling = {min:0,    max:1.2, palette:['#ffffff','#c6dbef','#4292c6','#08306b']};
// SCEI: min −0.7 covers negative values (water/rock pixels)
// max +0.6 covers highest priority greening zones
var palSCEI    = {min:-0.7, max:0.6, palette:['#d73027','#f4a582','#ffffbf','#a6d96a','#1a9850','#006837']};
var palChange  = {min:-0.4, max:0.4, palette:['#2166ac','#f7f7f7','#b2182b']};

// ── MAP LAYERS ────────────────────────────────────────────────────────

// Figure 2 — current surface conditions
Map.addLayer(lst,            palLST,     'LST Current (°C) — Fig 2');
Map.addLayer(ndvi,           palNDVI,    'NDVI Current — Fig 2');
Map.addLayer(ndbi,           palNDBI,    'NDBI Current — Fig 2');
Map.addLayer(ndwi,           palNDWI,    'NDWI Current — Fig 2');

// Figure 5 — UTSI current vs mitigated
Map.addLayer(utsi_current,   palUTSI,    'UTSI Current — Fig 5');
Map.addLayer(utsi_mitigated, palUTSI,    'UTSI Mitigated +20% NDVI — Fig 5');

// UTSI Change — positive=stress up (red), negative=stress down (blue)
Map.addLayer(delta_utsi,     palChange,  'UTSI Change — Fig 5');

// Figure 8 — LST cooling from greening scenario
Map.addLayer(lst_cooling,    palCooling, 'LST Cooling (°C) from +20% NDVI — Fig 8');

// Figure 7 — SCEI priority zones (KEY NOVELTY OUTPUT)
// Dark green = highest priority greening zones (built-up hotspots)
// Yellow = near-zero SCEI
// Red = water/bare rock — greening not thermally beneficial
Map.addLayer(scei,           palSCEI,    'SCEI Priority Zones — Fig 7');

// ── STEP 10: FIGURE CHECKLIST ─────────────────────────────────────────
print('');
print('--- FIGURE CHECKLIST ---');
print('Fig 2 : Toggle LST / NDVI / NDBI / NDWI layers');
print('        Confirm: urban core hot (red LST), periphery green (green NDVI)');
print('Fig 5 : Toggle UTSI Current vs Mitigated');
print('        Confirm: hotspot core cools noticeably after +20% NDVI');
print('        Toggle UTSI Change: blue = areas where stress decreased since 2013');
print('Fig 7 : Toggle SCEI layer');
print('        Confirm: dark green clusters in built-up core = Discussion priority zones');
print('        Red pixels = water bodies and bare rock — expected, not an error');
print('Fig 8 : Toggle LST Cooling layer');
print('        Confirm: mean cooling in range 0.35–0.45°C for semi-arid corridor');
print('');
print('--- BETA CONFIRMATION ---');
print('Beta used in this visualization:', beta);
print('Must match Script 2 value for same city:');
print('  Tirupati: −10.69 | Chittoor: −11.39 | Puttur: −9.34');
print('If maps look wrong (no colour variation in SCEI): recheck selectedCity name');
print('');
print('Script 3 QC complete for: ' + selectedCity);
print('No export tasks — this script produces no files.');
print('Proceed to Script 4 after all 3 cities verified.');