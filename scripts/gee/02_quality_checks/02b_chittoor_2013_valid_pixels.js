// ==========================================================================
// 02b_chittoor_2013_valid_pixels.js
// Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
// --------------------------------------------------------------------------
// Purpose : Valid-pixel count for the Chittoor 2013 composite after the
//           20-60 C mask.
// Output  : Console only.
// Used in : Section 3.1
// Run     : Once, as is.
// ==========================================================================

var ROI = ee.Geometry.Rectangle([79.0538, 13.1720, 79.1468, 13.2624]);

print('=== CHITTOOR 2013 — POST-MASK VALID PIXEL CHECK ===');

var scene = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
  .filterBounds(ROI)
  .filterDate('2013-04-01', '2013-06-30')
  .filter(ee.Filter.lt('CLOUD_COVER', 20))
  .first();

print('Scene ID:', scene.get('LANDSAT_PRODUCT_ID'));

// ── Total pixel count in ROI, for reference ───────────────────────────
var totalCount = ee.Image(1).clip(ROI).reduceRegion({
  reducer: ee.Reducer.count(), geometry: ROI, scale: 30, maxPixels: 1e9
});
print('Total pixels in ROI (reference):', totalCount);

// ── Raw LST, unmasked ──────────────────────────────────────────────────
var lst_raw = scene.select('ST_B10')
  .multiply(0.00341802).add(149).subtract(273.15);

// ── Apply the SAME 20-60C mask the main pipeline uses ─────────────────
var validMask = lst_raw.gte(20).and(lst_raw.lte(60));
var lst_masked = lst_raw.updateMask(validMask);

var validCount = lst_masked.reduceRegion({
  reducer: ee.Reducer.count(), geometry: ROI, scale: 30, maxPixels: 1e9
});
print('Valid (20-60C) pixel count after mask:', validCount);

var validStats = lst_masked.reduceRegion({
  reducer: ee.Reducer.mean()
    .combine({reducer2: ee.Reducer.minMax(), sharedInputs: true})
    .combine({reducer2: ee.Reducer.stdDev(), sharedInputs: true}),
  geometry: ROI, scale: 30, maxPixels: 1e9
});
print('Valid pixel LST stats (mean/min/max/stdDev):', validStats);

// ── Spatial distribution check — are valid pixels clustered or scattered? ──
// A tight cluster in one corner suggests a small clear patch, not
// representative coverage. Scattered pixels suggest broken cloud, more
// representative even if sparse.
print('');
print('--- QA_PIXEL cloud/shadow fractions for this scene ---');
print('Reference: whole-ROI cloud_pct was found to be 1.0 (100%) in 02a_tirupati_2013_qa_check');
print('for this exact scene ID — check whether ANY pixels escape that flag');

var qa = scene.select('QA_PIXEL');
var cloudFlag = qa.bitwiseAnd(1 << 3).neq(0);
var clearPixelCount = cloudFlag.eq(0).reduceRegion({
  reducer: ee.Reducer.sum(), geometry: ROI, scale: 30, maxPixels: 1e9
});
print('Pixel count NOT flagged as cloud by QA_PIXEL:', clearPixelCount);

print('');
print('--- INTERPRETATION GUIDE ---');
print('- If valid pixel count is a small fraction of total ROI pixels');
print('  (e.g. <10%), Chittoor 2013 is a thin, potentially unrepresentative');
print('  composite.');
print('- If valid pixel count is substantial and spatially reasonable,');
print('  Chittoor 2013 may still be usable despite the same contaminated');
print('  scene, because enough of the ROI escaped cloud cover even though');
print('  the whole-ROI cloud_pct statistic (from a DIFFERENT reducer/band');
print('  combination in 02a) suggested full contamination -- worth');
print('  reconciling if these two checks disagree.');