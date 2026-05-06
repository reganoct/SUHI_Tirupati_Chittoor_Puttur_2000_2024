// =====================================================================
// SCRIPT 1-C FINAL: L8/L9 ERA  2013–2024  (ALL THREE CITIES)
// =====================================================================
// Modified from Script 1-A. Changes made:
//   1. years          → 2013–2024
//   2. sensorCollection → L8 + L9
//   3. SRC_BANDS       → L8/L9 band numbers (B2–B6, B10)
//   4. All three cities uncommented
//   5. sensorGen label → 'L8_L9'
//   6. sceneCount threshold kept at >=2 (same logic)
//   7. Export description updated
// Everything else (scale factors, cloud mask, flatten logic) is IDENTICAL
// =====================================================================

// ── ROI DEFINITIONS ───────────────────────────────────────────────────
// var tirupati = ee.Geometry.Rectangle([79.3727, 13.5836, 79.4657, 13.6740]);
// var chittoor = ee.Geometry.Rectangle([79.0538, 13.1720, 79.1468, 13.2624]); // ← UNCOMMENTED
var puttur   = ee.Geometry.Rectangle([79.5012, 13.3976, 79.5942, 13.4880]); // ← UNCOMMENTED

var cityCollection = ee.FeatureCollection([
  // ee.Feature(tirupati, {name: 'Tirupati'}),
  // ee.Feature(chittoor, {name: 'Chittoor'}),                                 // ← UNCOMMENTED
  ee.Feature(puttur,   {name: 'Puttur'})                                    // ← UNCOMMENTED
]);

// ── YEARS ─────────────────────────────────────────────────────────────
var years = ee.List.sequence(2013, 2024);                                    // ← CHANGED from 2000,2012

// ── SENSOR COLLECTION — L8 + L9 ──────────────────────────────────────
var sensorCollection = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')         // ← CHANGED from LT05
  .merge(ee.ImageCollection('LANDSAT/LC09/C02/T1_L2'));                      // ← CHANGED from LE07

// ── BANDS: L8/L9 BAND NUMBERS ARE DIFFERENT FROM L5/L7 ───────────────
// L5/L7 was: ['SR_B1','SR_B2','SR_B3','SR_B4','SR_B5','ST_B6']
// L8/L9 shifts every optical band up by 1, and thermal moves to B10
var SRC_BANDS = ['SR_B2','SR_B3','SR_B4','SR_B5','SR_B6','ST_B10'];         // ← ALL CHANGED
var STD_NAMES = ['blue', 'green','red',  'nir',  'swir1','thermal'];        // ← UNCHANGED (same standard names)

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
      .filter(ee.Filter.lt('CLOUD_COVER', 30));

    var sceneCount = filtered.size();

    var standardised = filtered.map(function(img) {
      return img.select(SRC_BANDS, STD_NAMES);                              // ← uses new SRC_BANDS above
    });

    var composite = standardised.median().clip(geom);

    // ── INDICES — formulae UNCHANGED because we use standard names ────
    // nir=SR_B5, red=SR_B4, swir1=SR_B6, green=SR_B3 for L8/L9
    var lst  = composite.select('thermal').multiply(0.00341802).add(149).subtract(273.15).rename('LST');
    var ndvi = composite.normalizedDifference(['nir',  'red'  ]).rename('NDVI');
    var ndbi = composite.normalizedDifference(['swir1','nir'  ]).rename('NDBI');
    var ndwi = composite.normalizedDifference(['green','nir'  ]).rename('NDWI');

    var validMask   = lst.gte(20).and(lst.lte(60));
    var validPixels = validMask.reduceRegion({
      reducer: ee.Reducer.sum(), geometry: geom, scale: 30, maxPixels: 1e9
    }).get('LST');

    var stack   = lst.addBands([ndvi, ndbi, ndwi]).updateMask(validMask);
    // var samples = stack.sample({ region: geom, scale: 30, numPixels: 1000, seed: 42, geometries: false });
   // Increase to pull more pixels per year
// var samples = stack.sample({ region: geom, scale: 30, numPixels: 3000, seed: 42, geometries: false });
    var samples = stack.sample({ region: geom, scale: 30, numPixels: 3000, seed: 42, geometries: false });
    var tagged  = samples.map(function(f) {
      return f.set({
        year:        y,
        city:        cityName,
        validPixels: validPixels,
        sceneCount:  sceneCount,
        sensorGen:   'L8_L9'                                                // ← CHANGED from 'L5_L7'
      });
    });
    var clean = tagged.filter(ee.Filter.notNull(['LST']));

    return ee.FeatureCollection(ee.Algorithms.If(sceneCount.gte(2), clean, ee.FeatureCollection([])));
  });

  return cityFeatures.flatten();
});

// ── CORRECT FLATTEN — UNCHANGED ───────────────────────────────────────
var masterCollection = ee.FeatureCollection(allFeatures).flatten();

var qualityCollection = masterCollection
  .filter(ee.Filter.notNull(['LST']))
  .filter(ee.Filter.gte('validPixels', 50));

// ── DIAGNOSTICS ───────────────────────────────────────────────────────
print('=== SCRIPT 1-C: L8/L9 2013-2024 — Puttur ===');
print('size (expect ~30,000–42,000):', qualityCollection.size());
print('first feature:', qualityCollection.first());

// ── EXPORT ────────────────────────────────────────────────────────────
Export.table.toDrive({
  collection:  qualityCollection,
  description: 'SUHI_Puttur_L8L9_2013_2024',                            // ← CHANGED
  folder:      'Surface_UHI',
  fileFormat:  'CSV'
});
print('Tasks tab → RUN → SUHI_Puttur_L8L9_2013_2024');