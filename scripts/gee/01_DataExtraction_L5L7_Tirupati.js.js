// =====================================================================
// SCRIPT 1-A FINAL v2: L5/L7 ERA  2000–2012  —  TIRUPATI ONLY
// =====================================================================
// CHANGES FROM v1:
//   1. CLOUD_COVER threshold relaxed  30 → 50  (captures 2011 scenes)
//   2. sceneCount threshold relaxed   >=2 → >=1 (allows single-scene years)
//   3. Year coverage diagnostic added before export
//   4. All other logic identical to v1
// =====================================================================

// ── ROI — TIRUPATI ONLY ──────────────────────────────────────────────
var tirupati = ee.Geometry.Rectangle([79.3727, 13.5836, 79.4657, 13.6740]);
// var chittoor = ee.Geometry.Rectangle([79.0538, 13.1720, 79.1468, 13.2624]);
// var puttur   = ee.Geometry.Rectangle([79.5012, 13.3976, 79.5942, 13.4880]);

var cityCollection = ee.FeatureCollection([
  ee.Feature(tirupati, {name: 'Tirupati'}),
  // ee.Feature(chittoor, {name: 'Chittoor'}),
  // ee.Feature(puttur,   {name: 'Puttur'})
]);

// ── YEARS ─────────────────────────────────────────────────────────────
var years = ee.List.sequence(2000, 2012);

// ── SENSOR COLLECTION — L5 + L7 ──────────────────────────────────────
var sensorCollection = ee.ImageCollection('LANDSAT/LT05/C02/T1_L2')
  .merge(ee.ImageCollection('LANDSAT/LE07/C02/T1_L2'));

// ── BANDS: L5/L7 ─────────────────────────────────────────────────────
var SRC_BANDS = ['SR_B1','SR_B2','SR_B3','SR_B4','SR_B5','ST_B6'];
var STD_NAMES = ['blue', 'green','red',  'nir',  'swir1','thermal'];

// ── YEAR MAP ──────────────────────────────────────────────────────────
var allFeatures = years.map(function(y) {
  y = ee.Number(y);
  var start = ee.Date.fromYMD(y, 4, 1);
  var end   = ee.Date.fromYMD(y, 6, 30);

  var cityFeatures = cityCollection.map(function(cityFeat) {
    var cityName = cityFeat.get('name');
    var geom     = cityFeat.geometry();

    var filtered = sensorCollection
      .filterBounds(geom)
      .filterDate(start, end)
      .filter(ee.Filter.lt('CLOUD_COVER', 50));          // ← CHANGED: was 30

    var sceneCount = filtered.size();

    var standardised = filtered.map(function(img) {
      return img.select(SRC_BANDS, STD_NAMES);
    });

    var composite = standardised.median().clip(geom);

    var lst  = composite.select('thermal').multiply(0.00341802).add(149).subtract(273.15).rename('LST');
    var ndvi = composite.normalizedDifference(['nir',  'red'  ]).rename('NDVI');
    var ndbi = composite.normalizedDifference(['swir1','nir'  ]).rename('NDBI');
    var ndwi = composite.normalizedDifference(['green','nir'  ]).rename('NDWI');

    var validMask   = lst.gte(20).and(lst.lte(60));
    var validPixels = validMask.reduceRegion({
      reducer: ee.Reducer.sum(), geometry: geom, scale: 30, maxPixels: 1e9
    }).get('LST');

    var stack   = lst.addBands([ndvi, ndbi, ndwi]).updateMask(validMask);
    var samples = stack.sample({ region: geom, scale: 30, numPixels: 3000, seed: 42, geometries: false });
    var tagged  = samples.map(function(f) {
      return f.set({
        year:        y,
        city:        cityName,
        validPixels: validPixels,
        sceneCount:  sceneCount,
        sensorGen:   'L5_L7'
      });
    });
    var clean = tagged.filter(ee.Filter.notNull(['LST']));

    return ee.FeatureCollection(ee.Algorithms.If(
      sceneCount.gte(1),                                 // ← CHANGED: was gte(2)
      clean,
      ee.FeatureCollection([])
    ));
  });

  return cityFeatures.flatten();
});

// ── CORRECT FLATTEN ───────────────────────────────────────────────────
var masterCollection = ee.FeatureCollection(allFeatures).flatten();

var qualityCollection = masterCollection
  .filter(ee.Filter.notNull(['LST']))
  .filter(ee.Filter.gte('validPixels', 50));

// ── DIAGNOSTICS ───────────────────────────────────────────────────────
print('=== SCRIPT 1-A v2: L5/L7 2000-2012 — Tirupati ===');
print('Total rows (expect ~28,000–39,000):', qualityCollection.size());
print('First feature:', qualityCollection.first());

// ── YEAR COVERAGE CHECK — must show all 13 years before exporting ─────
print('--- YEAR COVERAGE (must show 2000–2012, all 13 years) ---');
print('Years covered:', qualityCollection.aggregate_array('year').distinct().sort());
print('Rows per year:', qualityCollection.reduceColumns({
  reducer:   ee.Reducer.frequencyHistogram(),
  selectors: ['year']
}).get('histogram'));

// ── ONLY CLICK RUN ON EXPORT IF 2011 APPEARS IN YEARS COVERED ABOVE ──
Export.table.toDrive({
  collection:  qualityCollection,
  description: 'SUHI_Tirupati_L5L7_2000_2012',         // overwrites old file
  folder:      'Surface_UHI',
  fileFormat:  'CSV'
});
print('Tasks tab → RUN → SUHI_Tirupati_L5L7_2000_2012');
print('⚠️  Check year coverage above BEFORE clicking RUN');
print('✅  2011 must be present in the years list');
