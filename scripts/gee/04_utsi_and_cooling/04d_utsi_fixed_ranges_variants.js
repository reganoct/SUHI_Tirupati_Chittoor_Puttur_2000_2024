// ==========================================================================
// 04d_utsi_fixed_ranges_variants.js
// Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
// --------------------------------------------------------------------------
// Purpose : UTSI with corridor-wide fixed normalisation ranges taken from
//           the pooled 100,643-pixel Landsat 8/9 sample, and five
//           alternative formulations (V1-V5) for sensitivity.
// Ranges  : LST 20.01-58.58 C, NDVI -0.229-0.964, NDBI -0.716-0.309,
//           MNDWI -0.972-0.606
// Output  : Console statistics for all variants; 2024 index means for all
//           three regions (Table 5); UTSI_V0_Current_<City>_FIXED and
//           UTSI_V0_Change_<City>_FIXED rasters (Drive export).
// Used in : Table 5, Figures 4 and 5, Supplementary Table S7
// Run     : Once per city (edit the CONFIG block).
// ==========================================================================

// ── CONFIG - change these 2 lines between runs ───────────────────────
// var CITY_NAME = 'Tirupati';
// var ROI = ee.Geometry.Rectangle([79.3727, 13.5836, 79.4657, 13.6740]);
var CITY_NAME = 'Chittoor';
var ROI = ee.Geometry.Rectangle([79.0538, 13.1720, 79.1468, 13.2624]);
// var CITY_NAME = 'Puttur';
// var ROI = ee.Geometry.Rectangle([79.5012, 13.3976, 79.5942, 13.4880]);

// ── FIXED NORMALISATION RANGES (pooled L8/L9 sample) ──────────
// Source: data/results/fixed_normalisation_ranges.csv, written by
// scripts/python/04_pca_fixed_ranges_variants.py
var RANGE = {
  LST:  {min:  20.011830, max: 58.580767},
  NDVI: {min:  -0.229038, max:  0.964278},
  NDBI: {min:  -0.715709, max:  0.309251},
  NDWI: {min:  -0.972100, max:  0.606443}   // NDWI here = MNDWI (Xu 2006)
};

// ── V3 orthogonalisation coefficients (pooled sample) ────────────────────────
// NDBI_n = 1.047252 + (-0.675015) * NDVI_n   (OLS, pooled, normalised)
// NDBI_res = NDBI_n - (1.047252 - 0.675015 * NDVI_n)
var V3_INTERCEPT = 1.047252;
var V3_SLOPE    = -0.675015;

// ── SIGNED PC1 WEIGHTS PER VARIANT (pooled sample) ───────────────────────────
// Each row sums to 1 in absolute value; signs are kept exactly as
// the PCA printed them. Note V2 and V3: NDWI came out WEAKLY POSITIVE
// after NDBI was removed from or orthogonalised in the PCA. Values are
// small (+0.025, +0.002), i.e. near zero, so the sign flip is reported
// as given rather than hand-corrected.
var WEIGHTS = {
  V0_current:      {LST: +0.344, NDVI: -0.333, NDBI:    +0.316, NDWI: -0.007},
  V1_noMNDWI:      {LST: +0.346, NDVI: -0.336, NDBI:    +0.318},
  V2_noNDBI:       {LST: +0.547, NDVI: -0.429,                  NDWI: +0.025},
  V3_NDBIorthNDVI: {LST: +0.525, NDVI: -0.391, NDBIres: +0.083, NDWI: +0.002},
  V4_LSTonly:      {LST: +1.000},
  V5_equal:        {LST: +0.25,  NDVI: -0.25,  NDBI:    +0.25,  NDWI: -0.25}
};

// ── Collection and composite (identical to 04a) ──────────────────
var REFL_SCALE  = 0.0000275;
var REFL_OFFSET = -0.2;

var L8L9 = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
  .merge(ee.ImageCollection('LANDSAT/LC09/C02/T1_L2'));

function makeComposite(collection, roi) {
  var median = collection.median().clip(roi);
  var lst = median.select('ST_B10')
    .multiply(0.00341802).add(149).subtract(273.15)
    .rename('LST');
  var scaled = median.select(['SR_B3', 'SR_B4', 'SR_B5', 'SR_B6'])
    .multiply(REFL_SCALE).add(REFL_OFFSET);
  var ndvi = scaled.normalizedDifference(['SR_B5', 'SR_B4']).rename('NDVI');
  var ndbi = scaled.normalizedDifference(['SR_B6', 'SR_B5']).rename('NDBI');
  var ndwi = scaled.normalizedDifference(['SR_B3', 'SR_B6']).rename('NDWI');
  var mask = lst.gte(20).and(lst.lte(60));
  return ee.Image.cat([lst, ndvi, ndbi, ndwi]).updateMask(mask);
}

// ── Fixed-range normalisation (corridor-wide fixed ranges) ────────────────
function normFixed(image, bandName) {
  var r = RANGE[bandName];
  return image.select(bandName)
    .subtract(r.min)
    .divide(r.max - r.min)
    .rename(bandName + '_n');
}

function normAll(comp) {
  var stack = ee.Image.cat([
    normFixed(comp, 'LST'),
    normFixed(comp, 'NDVI'),
    normFixed(comp, 'NDBI'),
    normFixed(comp, 'NDWI')
  ]);
  // V3 residual: NDBI_n - (a + b*NDVI_n) with a = V3_INTERCEPT, b = V3_SLOPE
  var ndbi_n = stack.select('NDBI_n');
  var ndvi_n = stack.select('NDVI_n');
  var ndbi_res = ndbi_n
    .subtract(ndvi_n.multiply(V3_SLOPE).add(V3_INTERCEPT))
    .rename('NDBIres_n');
  return stack.addBands(ndbi_res);
}

function utsiOf(normImg, variantName) {
  var w = WEIGHTS[variantName];
  var out = ee.Image(0);
  if (w.LST     !== undefined) out = out.add(normImg.select('LST_n').multiply(w.LST));
  if (w.NDVI    !== undefined) out = out.add(normImg.select('NDVI_n').multiply(w.NDVI));
  if (w.NDBI    !== undefined) out = out.add(normImg.select('NDBI_n').multiply(w.NDBI));
  if (w.NDWI    !== undefined) out = out.add(normImg.select('NDWI_n').multiply(w.NDWI));
  if (w.NDBIres !== undefined) out = out.add(normImg.select('NDBIres_n').multiply(w.NDBIres));
  return out.rename('UTSI_' + variantName);
}

// ── Build composites ──────────────────────────────────────────────────
var currentCol = L8L9.filterBounds(ROI)
  .filterDate('2024-04-01', '2024-06-30')
  .filter(ee.Filter.lt('CLOUD_COVER', 20));

print('=== UTSI, fixed ranges and variants -', CITY_NAME, '===');
print('2024 scene count:', currentCol.size(),
      '(expect Tirupati 9 / Chittoor 5 / Puttur 14)');

var currentComp = makeComposite(currentCol, ROI);
var currentNorm = normAll(currentComp);

var baselineCol = L8L9.filterBounds(ROI)
  .filter(ee.Filter.calendarRange(4, 6, 'month'))
  .filter(ee.Filter.calendarRange(2013, 2022, 'year'))
  .filter(ee.Filter.lt('CLOUD_COVER', 20));
print('Baseline scene count 2013-2022:', baselineCol.size());

var baselineComp = makeComposite(baselineCol, ROI);
var baselineNorm = normAll(baselineComp);

// ── Compute every variant and print stats ────────────────────────────
var variants = ['V0_current', 'V1_noMNDWI', 'V2_noNDBI',
                'V3_NDBIorthNDVI', 'V4_LSTonly', 'V5_equal'];

variants.forEach(function(v) {
  var cur = utsiOf(currentNorm, v);
  var base = utsiOf(baselineNorm, v);
  var chg = cur.subtract(base).rename('UTSI_' + v + '_change');

  var curStats = cur.reduceRegion({
    reducer: ee.Reducer.mean()
      .combine({reducer2: ee.Reducer.max(), sharedInputs: true}),
    geometry: ROI, scale: 30, maxPixels: 1e9
  });
  var baseStats = base.reduceRegion({
    reducer: ee.Reducer.mean(),
    geometry: ROI, scale: 30, maxPixels: 1e9
  });
  var chgStats = chg.reduceRegion({
    reducer: ee.Reducer.mean(),
    geometry: ROI, scale: 30, maxPixels: 1e9
  });

  print('--- ' + v + ' ---');
  print('  2024 mean / max:', curStats);
  print('  baseline mean (2013-2022):', baseStats);
  print('  change (2024 - baseline):', chgStats);
});

// ── 2024 index means for Table 5, all three regions ─────────────────────
// Same collection, composite, scaling and 20-60 C mask as above. Runs for
// all three regions whatever CITY_NAME is set to. LST should reproduce the
// Table 5 values exactly (it does not depend on reflectance scaling) and
// serves as a check that the composite is the same one.
var ROIS_T5 = {
  Tirupati: ee.Geometry.Rectangle([79.3727, 13.5836, 79.4657, 13.6740]),
  Chittoor: ee.Geometry.Rectangle([79.0538, 13.1720, 79.1468, 13.2624]),
  Puttur:   ee.Geometry.Rectangle([79.5012, 13.3976, 79.5942, 13.4880])
};

print('');
print('=== 2024 index means (scaled reflectance), Table 5 ===');
Object.keys(ROIS_T5).forEach(function(name) {
  var roi = ROIS_T5[name];
  var col = L8L9.filterBounds(roi)
    .filterDate('2024-04-01', '2024-06-30')
    .filter(ee.Filter.lt('CLOUD_COVER', 20));
  var comp = makeComposite(col, roi);
  var means = comp.reduceRegion({
    reducer: ee.Reducer.mean()
      .combine({reducer2: ee.Reducer.count(), sharedInputs: true}),
    geometry: roi, scale: 30, maxPixels: 1e9
  });
  print(name + ' - scenes:', col.size());
  print(name + ' - means and valid pixel counts (NDWI = MNDWI):', means);
});

// ── Export V0 rasters only (replace Fig 4 and Fig 5 inputs) ──────────
// Variant rasters (V1 / V2 / V3) will be exported later if a map figure
// is called for. For now, numbers are enough.
var utsi_V0_cur = utsiOf(currentNorm, 'V0_current');
var utsi_V0_base = utsiOf(baselineNorm, 'V0_current');
var utsi_V0_chg = utsi_V0_cur.subtract(utsi_V0_base).rename('UTSI_V0_change');

Export.image.toDrive({
  image: utsi_V0_cur,
  description: 'UTSI_V0_Current_' + CITY_NAME + '_FIXED',
  folder: 'SUHI_outputs', region: ROI, scale: 30, crs: 'EPSG:32644',
  maxPixels: 1e9, fileFormat: 'GeoTIFF'
});
Export.image.toDrive({
  image: utsi_V0_chg,
  description: 'UTSI_V0_Change_' + CITY_NAME + '_FIXED',
  folder: 'SUHI_outputs', region: ROI, scale: 30, crs: 'EPSG:32644',
  maxPixels: 1e9, fileFormat: 'GeoTIFF'
});

print('');
print('2 export tasks created for', CITY_NAME, '(V0 current, V0 change).');
print('');