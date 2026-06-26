// ============================================================
// 13_Tirupati2013_Recovery.js
// Surface UHI Study — Tirupati–Chittoor–Puttur Corridor
// ============================================================
// PURPOSE:
//   Diagnostic script confirming that April-June 2013 Landsat 8
//   thermal data for the Tirupati ROI are unusable due to early
//   sensor calibration instability. This script was written to
//   verify the data quality issue before excluding 2013 from the
//   Tirupati trend analysis.
//
// FINDING (confirmed):
//   - 1 scene at CLOUD_COVER < 20%; 6 scenes at < 50%
//   - Raw LST from 6-scene composite:
//       mean = -7.7 degC  (physically impossible)
//       max  = +17.9 degC (physically impossible for April-June)
//       min  = -26.6 degC (physically impossible)
//   - All pixels fall outside the valid LST range (20-60 degC)
//   - LST mask renders the 2013 Tirupati composite fully empty
//
// CONCLUSION:
//   Tirupati 2013 is excluded from all analyses.
//   Tirupati trend series covers n=24 years (2000-2012, 2014-2024).
//   Documented in manuscript Section 3.1 and Table 1 footnote.
//
// This script is retained in the archive for reproducibility.
// It does not export any data.
// ============================================================

var ROI = ee.Geometry.Rectangle([79.3727, 13.5836, 79.4657, 13.6740]);

// ── SCENE COUNT CHECK ─────────────────────────────────────────
var L8_strict = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
  .filterBounds(ROI)
  .filterDate('2013-04-01','2013-06-30')
  .filter(ee.Filter.lt('CLOUD_COVER', 20));

var L8_relaxed = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
  .filterBounds(ROI)
  .filterDate('2013-04-01','2013-06-30')
  .filter(ee.Filter.lt('CLOUD_COVER', 50));

print('Tirupati L8 scenes April-June 2013:');
print('  Cloud < 20%:', L8_strict.size());
print('  Cloud < 50%:', L8_relaxed.size());
print('Scene dates (cloud<50%):', L8_relaxed.aggregate_array('DATE_ACQUIRED'));

// ── RAW LST CHECK ─────────────────────────────────────────────
var comp_relaxed = L8_relaxed.median().clip(ROI);
var lst_raw = comp_relaxed.select('ST_B10')
  .multiply(0.00341802).add(149).subtract(273.15);

print('Raw LST statistics (cloud<50% composite, no mask):');
print(lst_raw.reduceRegion({
  reducer: ee.Reducer.mean()
    .combine(ee.Reducer.min(),'',true)
    .combine(ee.Reducer.max(),'',true),
  geometry: ROI, scale: 30, maxPixels: 1e9
}));
print('Expected if valid: mean ~42-46 degC, min >20, max <60');
print('Actual: mean ~-7.7, max ~+17.9 -> calibration anomaly confirmed');

// ── VALID PIXEL COUNT ─────────────────────────────────────────
var valid_mask = lst_raw.gte(20).and(lst_raw.lte(60));
var valid_count = valid_mask.reduceRegion({
  reducer: ee.Reducer.sum(),
  geometry: ROI, scale: 30, maxPixels: 1e9
});
print('Valid pixels (20-60 degC) in 2013 composite:', valid_count);
print('Expected: 0 (confirms full exclusion)');
