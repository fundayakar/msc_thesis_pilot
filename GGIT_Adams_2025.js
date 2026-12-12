// METU GGIT | Pilot 0 | Adams County, WA | Google Earth Engine Code Editor
var crs = 'EPSG:32611';
var grid = [10, 0, 338000, 0, -10, 5192000];
var aoi = ee.Geometry.Rectangle([338000, 5180000, 350000, 5192000], crs, false);
var bands = ['B2', 'B3', 'B4', 'B8', 'B11', 'B12'];
var folder = 'GGIT_Adams_2025';
var pack = 24;  // Maximum dates per GeoTIFF
var start = '2025-04-01', end = '2025-11-01'; // end exclusive
var qa = ee.ImageCollection('GOOGLE/CLOUD_SCORE_PLUS/V1/S2_HARMONIZED')
  .filterBounds(aoi).filterDate(start, end);
var s2 = ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
  .filterBounds(aoi).filterDate(start, end)
  .linkCollection(qa, ['cs_cdf']);

Map.centerObject(aoi, 11);
Map.addLayer(aoi, {color: 'yellow'}, 'Adams 12 km', false);

// Merge overlapping tiles only within the same UTC day.
function daily(day) {
  var d = ee.Date(day);
  return s2.filterDate(d, d.advance(1, 'day')).sort('system:index')
    .map(function(im) {
      var sr = im.select(bands);
      var ok = sr.mask().reduce(ee.Reducer.min())
        .and(im.select('cs_cdf').gte(0.60));
      return sr.updateMask(ok);
    }).mosaic().clip(aoi);
}

var dates = ee.List(s2.aggregate_array('system:time_start')).map(function(t) {
  return ee.Date(t).format('yyyy-MM-dd');
}).distinct().sort();
var keys = dates.map(function(d) {
  return ee.String('D').cat(ee.Date(d).format('yyyyMMdd'));
});

// One reduction for all days. Missing coverage counts as zero, not as clear.
var masks = ee.ImageCollection.fromImages(dates.map(function(d) {
  return daily(d).select('B2').mask().unmask(0, false).gt(0).rename('ok');
})).toBands().rename(keys);
var fractions = masks.reduceRegion({
  reducer: ee.Reducer.mean(), geometry: aoi, crs: crs,
  crsTransform: grid, maxPixels: 1e8, tileScale: 4
});

print('Checking clear coverage. Wait for the task summary.');
fractions.evaluate(function(values, error) {
  if (error || !values) { print('Coverage error:', error); return; }
  var keep = [], rows = [];
  function part(i) { return 'Adams_S2_2025_P' + (1 + Math.floor(i / pack)); }
  Object.keys(values).sort().forEach(function(key) {
    var day = key.slice(1, 5) + '-' + key.slice(5, 7) + '-' + key.slice(7);
    var f = values[key], i = keep.length;
    var use = f !== null && f >= 0.95;
    rows.push(ee.Feature(null, {
      date: day, clear_fraction: f, selected: use ? 1 : 0,
      file: use ? part(i) : 'excluded',
      first_band_1based: use ? (i % pack) * bands.length + 1 : 0,
      band_order: bands.join('|')
    }));
    if (use) keep.push(day);
  });
  print('All dates:', rows.length);
  print('Selected dates:', keep.length, keep);
  if (!rows.length) { print('No dates found.'); return; }
  Export.table.toDrive({
    collection: ee.FeatureCollection(rows), description: 'Adams_S2_2025_dates',
    folder: folder, fileFormat: 'CSV',
    selectors: ['date', 'clear_fraction', 'selected', 'file',
                'first_band_1based', 'band_order']
  });
  if (!keep.length) { print('No date passed 95%. Export the CSV only.'); return; }
  Map.addLayer(daily(keep[0]), {bands: ['B4','B3','B2'], min: 0, max: 3000}, keep[0]);
  for (var i = 0; i < keep.length; i += pack) {
    var batch = keep.slice(i, i + pack);
    var names = [];
    var images = batch.map(function(day) {
      bands.forEach(function(b) { names.push('D' + day.replace(/-/g, '') + '_' + b); });
      return daily(day);
    });
    var stack = ee.ImageCollection.fromImages(images).toBands().rename(names)
      .toInt16().unmask(-9999, false).clip(aoi);
    Export.image.toDrive({
      image: stack, description: part(i), fileNamePrefix: part(i),
      folder: folder, region: aoi, crs: crs, crsTransform: grid,
      maxPixels: 1e9, fileFormat: 'GeoTIFF', formatOptions: {noData: -9999}
    });
  }
  print('Tasks: 1 CSV + GeoTIFF count:', Math.ceil(keep.length / pack));
});
