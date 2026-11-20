// ==========================================================================
// 02a_tirupati_2013_qa_check.js
// Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
// --------------------------------------------------------------------------
// Purpose : QA_PIXEL and QA_RADSAT check of the Tirupati 2013 scenes at
//           the < 20 % and < 50 % cloud thresholds, compared with Chittoor
//           and Puttur in the same season.
// Output  : Console only.
// Used in : Section 3.1
// Run     : Once, as is.
// ==========================================================================

var cities = {
  Tirupati: {roi: ee.Geometry.Rectangle([79.3727,13.5836,79.4657,13.6740])},
  Chittoor: {roi: ee.Geometry.Rectangle([79.0538,13.1720,79.1468,13.2624])},
  Puttur:   {roi: ee.Geometry.Rectangle([79.5012,13.3976,79.5942,13.4880])}
};

// ── PART 1: TIRUPATI — SINGLE SCENE AT <20% (main pipeline threshold) ──
print('=== PART 1: TIRUPATI 2013, <20% CLOUD (MAIN PIPELINE SCENE) ===');

var L8_strict = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
  .filterBounds(cities.Tirupati.roi)
  .filterDate('2013-04-01', '2013-06-30')
  .filter(ee.Filter.lt('CLOUD_COVER', 20));

print('Scene count:', L8_strict.size());
print('Scene ID(s):', L8_strict.aggregate_array('LANDSAT_PRODUCT_ID'));
print('CLOUD_COVER metadata value(s):', L8_strict.aggregate_array('CLOUD_COVER'));

var strictImg = L8_strict.first();

// QA_PIXEL bitmask: bit 3 = cloud, bit 4 = cloud shadow, bit 0 = fill
var qaPixelStrict = strictImg.select('QA_PIXEL');
var cloudFlag        = qaPixelStrict.bitwiseAnd(1 << 3).neq(0);
var cloudShadowFlag  = qaPixelStrict.bitwiseAnd(1 << 4).neq(0);
var fillFlag         = qaPixelStrict.bitwiseAnd(1 << 0).neq(0);

var qaStatsStrict = ee.Image([
  cloudFlag.rename('cloud_pct'),
  cloudShadowFlag.rename('cloudshadow_pct'),
  fillFlag.rename('fill_pct')
]).reduceRegion({
  reducer: ee.Reducer.mean(), geometry: cities.Tirupati.roi,
  scale: 30, maxPixels: 1e9
});
print('QA_PIXEL flag fractions (single scene, <20%):', qaStatsStrict);
print('(Values are 0-1 fractions of ROI; multiply by 100 for %)');

// QA_RADSAT: any band saturated
var qaRadsatStrict = strictImg.select('QA_RADSAT');
var radsatStats = qaRadsatStrict.reduceRegion({
  reducer: ee.Reducer.mean().combine({reducer2: ee.Reducer.max(), sharedInputs: true}),
  geometry: cities.Tirupati.roi, scale: 30, maxPixels: 1e9
});
print('QA_RADSAT (saturation flag bits) mean/max:', radsatStats);
print('Non-zero values indicate radiometric saturation in one or more bands');

// ── PART 2: TIRUPATI — SIX-SCENE COMPOSITE AT <50% (recovery attempt) ──
print('');
print('=== PART 2: TIRUPATI 2013, <50% CLOUD (6-SCENE RECOVERY ATTEMPT) ===');

var L8_relaxed = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
  .filterBounds(cities.Tirupati.roi)
  .filterDate('2013-04-01', '2013-06-30')
  .filter(ee.Filter.lt('CLOUD_COVER', 50));

print('Scene count:', L8_relaxed.size());
print('Scene IDs:', L8_relaxed.aggregate_array('LANDSAT_PRODUCT_ID'));
print('CLOUD_COVER metadata values:', L8_relaxed.aggregate_array('CLOUD_COVER'));

// Per-scene QA check — cloud fraction for EACH of the 6 scenes individually,
// not just the composite, so we can see if one bad scene dominates
var sceneList = L8_relaxed.toList(L8_relaxed.size());
var nScenes = sceneList.size().getInfo();
print('--- Per-scene cloud/fill fraction (individual, before compositing) ---');
for (var i = 0; i < nScenes; i++) {
  var img = ee.Image(sceneList.get(i));
  var qa = img.select('QA_PIXEL');
  var cFlag = qa.bitwiseAnd(1 << 3).neq(0);
  var sFlag = qa.bitwiseAnd(1 << 4).neq(0);
  var fFlag = qa.bitwiseAnd(1 << 0).neq(0);
  var perSceneStats = ee.Image([cFlag.rename('cloud'), sFlag.rename('shadow'), fFlag.rename('fill')])
    .reduceRegion({reducer: ee.Reducer.mean(), geometry: cities.Tirupati.roi, scale: 30, maxPixels: 1e9});
  print('Scene ' + i + ' (' + img.get('LANDSAT_PRODUCT_ID').getInfo() + '):', perSceneStats);
}

// ── PART 3: COMPARISON — CHITTOOR AND PUTTUR 2013, SAME CRITERIA ──────
print('');
print('=== PART 3: CHITTOOR AND PUTTUR 2013 — SAME QA CHECK FOR COMPARISON ===');
print('(same season and cloud threshold, for comparison)');

['Chittoor', 'Puttur'].forEach(function(city) {
  var roi = cities[city].roi;
  var col = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
    .filterBounds(roi)
    .filterDate('2013-04-01', '2013-06-30')
    .filter(ee.Filter.lt('CLOUD_COVER', 20));

  print(city + ' scene count (<20%):', col.size());
  print(city + ' scene IDs:', col.aggregate_array('LANDSAT_PRODUCT_ID'));

  var img = col.first();
  var lstCheck = img.select('ST_B10').multiply(0.00341802).add(149).subtract(273.15);
  var lstStats = lstCheck.reduceRegion({
    reducer: ee.Reducer.mean().combine({reducer2: ee.Reducer.minMax(), sharedInputs: true}),
    geometry: roi, scale: 30, maxPixels: 1e9
  });
  print(city + ' 2013 LST mean/min/max (unmasked, for comparison):', lstStats);
});

print('');
print('=== INTERPRETATION GUIDE (not a conclusion — read the actual numbers) ===');
print('- If Part 1/2 cloud+shadow+fill fractions are high (>0.3-0.5), that');
print('  supports "masking/compositing artifact" rather than sensor calibration.');
print('- If QA_RADSAT shows non-zero saturation over meaningful area, that');
print('  points to a genuine sensor/radiometric issue in this specific scene.');
print('- If Chittoor/Puttur 2013 LST (Part 3) looks physically normal with');
print('  similar or lower cloud fractions, that argues against a corridor-wide');
print('  calibration problem and toward something specific to this Tirupati scene.');