# ==========================================================================
# figS3_ndvi_ndbi_2024.py
# Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
# --------------------------------------------------------------------------
# Purpose : Supplementary Figure S3: April-June 2024 NDVI (upper row) and
#           NDBI (lower row), one shared colour scale per row. Scale limits
#           are the minimum and maximum over the three regions, rounded
#           outward: NDVI -0.4057 to 0.8725, NDBI -0.6071 to 0.2899.
# Input   : <City>_NDVI_2024_SCALED.tif and <City>_NDBI_2024_SCALED.tif
#           (from scripts/gee/07_figure_exports/07b)
# Output  : Fig_S3_NDVI_NDBI_2024.png
# Used in : Supplementary Figure S3
# Run     : QGIS 3.40 Python console (Plugins > Python Console > Show Editor >
#           open this file > Run). Set the data folder in the CONFIG block.
# ==========================================================================

import os
from qgis.core import (
    QgsProject, QgsRasterLayer, QgsColorRampShader, QgsRasterShader,
    QgsSingleBandPseudoColorRenderer, QgsPrintLayout, QgsLayoutItemMap,
    QgsLayoutItemMapGrid, QgsLayoutItemLegend, QgsLayoutItemScaleBar,
    QgsLayoutSize, QgsLayoutPoint, QgsUnitTypes, QgsLayoutExporter,
    QgsRectangle, QgsLayoutItemLabel, QgsLayoutMeasurement, QgsFillSymbol,
    QgsLayoutItemPolygon, QgsLayoutItemShape, QgsCoordinateReferenceSystem
)
from qgis.PyQt.QtGui import QColor, QFont
from qgis.PyQt.QtCore import Qt
from PyQt5.QtCore import QSizeF

# ---- 0. Paths --------------------------------------------------------------
import os as _os
_BASE_DIR = _os.path.join(_os.path.expanduser("~"), "SUHI_outputs")  # edit if your folder differs
GEOTIFF_DIR = _os.path.join(_BASE_DIR, "GeoTiffs")
OUT_PNG     = _os.path.join(_BASE_DIR, "Fig_S3_NDVI_NDBI_2024.png")

CITIES = ['Tirupati', 'Chittoor', 'Puttur']   # fixed left-to-right order, matches all other figures

# ---- 1. Colour-scale bounds: min/max of the 2024 composites over the three
#         regions (console output of scripts/gee/07_figure_exports/07b) ----
NDVI_STATS = {
    'Tirupati': {'min': -0.4057, 'max': 0.8725, 'mean': 0.3745},
    'Chittoor': {'min': -0.1933, 'max': 0.7980, 'mean': 0.3869},
    'Puttur':   {'min': -0.3078, 'max': 0.8047, 'mean': 0.4251},
}
NDBI_STATS = {
    'Tirupati': {'min': -0.5585, 'max': 0.2517, 'mean': -0.0116},
    'Chittoor': {'min': -0.4084, 'max': 0.2899, 'mean':  0.0319},
    'Puttur':   {'min': -0.6071, 'max': 0.2387, 'mean': -0.0091},
}

NDVI_MIN = round(min(v['min'] for v in NDVI_STATS.values()), 1)   # -0.4 (rounds -0.4057 outward)
NDVI_MAX = round(max(v['max'] for v in NDVI_STATS.values()), 1)   #  0.9 (rounds  0.8725 outward)
NDBI_MIN = round(min(v['min'] for v in NDBI_STATS.values()), 1)   # -0.6
NDBI_MAX = round(max(v['max'] for v in NDBI_STATS.values()), 1)   #  0.3

# Fix the outward rounding direction explicitly (round() can round either way)
if NDVI_MIN > min(v['min'] for v in NDVI_STATS.values()):
    NDVI_MIN -= 0.1
if NDVI_MAX < max(v['max'] for v in NDVI_STATS.values()):
    NDVI_MAX += 0.1
if NDBI_MIN > min(v['min'] for v in NDBI_STATS.values()):
    NDBI_MIN -= 0.1
if NDBI_MAX < max(v['max'] for v in NDBI_STATS.values()):
    NDBI_MAX += 0.1

print('NDVI shared colour-scale range: %.1f to %.1f' % (NDVI_MIN, NDVI_MAX))
print('NDBI shared colour-scale range: %.1f to %.1f' % (NDBI_MIN, NDBI_MAX))

# ---- 2. Colour ramps --------------------------------------------------------
def ndvi_ramp(vmin, vmax):
    # Diverging brown -> yellow -> green, 5 stops, interpolated
    stops = [
        (vmin,                      QColor('#8c510a')),  # brown  (bare/built-up/low)
        (vmin + 0.35*(vmax-vmin),   QColor('#d8b365')),  # tan
        (vmin + 0.55*(vmax-vmin),   QColor('#f6e8c3')),  # pale yellow (near-zero NDVI)
        (vmin + 0.75*(vmax-vmin),   QColor('#80cdc1')),  # light green-teal transition
        (vmax,                      QColor('#1b7837')),  # dense green (high vegetation)
    ]
    items = [QgsColorRampShader.ColorRampItem(v, c, '%.2f' % v) for v, c in stops]
    shader = QgsColorRampShader()
    shader.setColorRampType(QgsColorRampShader.Interpolated)
    shader.setColorRampItemList(items)
    return shader

def ndbi_ramp(vmin, vmax):
    # Sequential light -> dark red, single hue, 5 stops
    stops = [
        (vmin,                      QColor('#fff5f0')),  # near-white (low built-up)
        (vmin + 0.25*(vmax-vmin),   QColor('#fcbba1')),
        (vmin + 0.50*(vmax-vmin),   QColor('#fb6a4a')),
        (vmin + 0.75*(vmax-vmin),   QColor('#de2d26')),
        (vmax,                      QColor('#67000d')),  # dark red (high built-up intensity)
    ]
    items = [QgsColorRampShader.ColorRampItem(v, c, '%.2f' % v) for v, c in stops]
    shader = QgsColorRampShader()
    shader.setColorRampType(QgsColorRampShader.Interpolated)
    shader.setColorRampItemList(items)
    return shader

def apply_pseudocolor(layer, shader, clip=True):
    raster_shader = QgsRasterShader()
    raster_shader.setRasterShaderFunction(shader)
    renderer = QgsSingleBandPseudoColorRenderer(layer.dataProvider(), 1, raster_shader)
    if clip:
        # out-of-range pixels become transparent (QgsColorRampShader.setClip)
        shader.setClip(True)
    layer.setRenderer(renderer)
    layer.triggerRepaint()

# ---- 3. Load layers ---------------------------------------------------------
project = QgsProject.instance()
layers = {'NDVI': {}, 'NDBI': {}}

for city in CITIES:
    for idx in ['NDVI', 'NDBI']:
        path = os.path.join(GEOTIFF_DIR, '%s_%s_2024_SCALED.tif' % (city, idx))
        if not os.path.exists(path):
            raise FileNotFoundError('Missing file, check name/location: %s' % path)
        lyr = QgsRasterLayer(path, '%s_%s_2024' % (city, idx))
        if not lyr.isValid():
            raise RuntimeError('Failed to load: %s' % path)
        project.addMapLayer(lyr, False)  # not added to legend tree, layout-only
        layers[idx][city] = lyr

for city in CITIES:
    apply_pseudocolor(layers['NDVI'][city], ndvi_ramp(NDVI_MIN, NDVI_MAX))
    apply_pseudocolor(layers['NDBI'][city], ndbi_ramp(NDBI_MIN, NDBI_MAX))

# ---- 4. Print layout: 2 rows x 3 columns + two colour bars -----------------
mm = QgsUnitTypes.LayoutMillimeters
layout = QgsPrintLayout(project)
layout.initializeDefaults()
layout.setName('Fig_S3_NDVI_NDBI_2024')

PAGE_W, PAGE_H = 180, 130   # mm; two-row supplementary figure, single-column width
layout.pageCollection().pages()[0].setPageSize(QgsLayoutSize(PAGE_W, PAGE_H, mm))

PANEL_W, PANEL_H = 52, 45
GAP_X, GAP_Y = 4, 8
LEFT0, TOP0 = 8, 6

def add_map_panel(layer, row, col, extent):
    x = LEFT0 + col * (PANEL_W + GAP_X)
    y = TOP0 + row * (PANEL_H + GAP_Y)
    m = QgsLayoutItemMap(layout)
    m.setRect(0, 0, PANEL_W, PANEL_H)
    # CRS fix: the GeoTIFFs are EPSG:32644 (UTM, metres), but a
    # layout map item defaults to the PROJECT's CRS (commonly EPSG:4326,
    # degrees) unless told otherwise. Feeding a UTM-metre extent into a
    # degree-space map silently zooms to an empty area -- frame and title
    # render, raster does not. Lock each map item to its own layer's CRS so
    # the extent numbers and the map's interpretation of them agree.
    m.setCrs(layer.crs())
    m.setExtent(extent)        # set BEFORE positioning
    m.attemptMove(QgsLayoutPoint(x, y, mm))
    m.attemptResize(QgsLayoutSize(PANEL_W, PANEL_H, mm))
    m.zoomToExtent(extent)
    m.setLayers([layer])
    m.setFrameEnabled(True)
    # Graticule: decimal-degree labels (2 decimals), about 2-3 lines per panel.
    # The grid enums are members of QgsLayoutItemMapGrid.
    grid = m.grid()
    grid.setEnabled(True)
    # The grid has its own CRS (EPSG:4326), so it labels geographic degrees while
    # the raster stays in UTM (EPSG:32644).
    grid.setCrs(QgsCoordinateReferenceSystem('EPSG:4326'))
    grid.setIntervalX(0.03)
    grid.setIntervalY(0.03)
    # Border ticks and labels only; no grid lines across the imagery.
    grid.setStyle(QgsLayoutItemMapGrid.GridStyle.FrameAnnotationsOnly)
    grid.setAnnotationEnabled(True)
    grid.setAnnotationFormat(QgsLayoutItemMapGrid.AnnotationFormat.DecimalWithSuffix)
    grid.setAnnotationPrecision(2)
    grid.setAnnotationFont(QFont('Liberation Sans', 5))
    grid.setAnnotationFontColor(QColor('#333333'))
    grid.setFrameStyle(QgsLayoutItemMapGrid.FrameStyle.NoFrame)
    # Latitude labels on the left column and longitude labels on the bottom row
    # only, so labels of neighbouring panels do not overlap.
    show_lat = (col == 0)
    show_lon = (row == 1)
    grid.setAnnotationDisplay(
        QgsLayoutItemMapGrid.DisplayMode.ShowAll if show_lat else QgsLayoutItemMapGrid.DisplayMode.HideAll,
        QgsLayoutItemMapGrid.BorderSide.Left)
    grid.setAnnotationDisplay(
        QgsLayoutItemMapGrid.DisplayMode.ShowAll if show_lon else QgsLayoutItemMapGrid.DisplayMode.HideAll,
        QgsLayoutItemMapGrid.BorderSide.Bottom)
    grid.setAnnotationDisplay(QgsLayoutItemMapGrid.DisplayMode.HideAll, QgsLayoutItemMapGrid.BorderSide.Right)
    grid.setAnnotationDisplay(QgsLayoutItemMapGrid.DisplayMode.HideAll, QgsLayoutItemMapGrid.BorderSide.Top)
    layout.addLayoutItem(m)
    return m

def add_title(text, x, y, w, h, size=8, bold=True):
    lbl = QgsLayoutItemLabel(layout)
    lbl.setText(text)
    f = QFont('Liberation Sans', size)
    f.setBold(bold)
    lbl.setFont(f)
    lbl.attemptMove(QgsLayoutPoint(x, y, mm))
    lbl.attemptResize(QgsLayoutSize(w, h, mm))
    lbl.setHAlign(1)  # center; falls back silently on older API
    layout.addLayoutItem(lbl)
    return lbl

# Row 0: NDVI, Row 1: NDBI
for col, city in enumerate(CITIES):
    ext = layers['NDVI'][city].extent()
    add_map_panel(layers['NDVI'][city], 0, col, ext)
    add_title(city, LEFT0 + col*(PANEL_W+GAP_X), TOP0 - 4, PANEL_W, 4, size=7)

for col, city in enumerate(CITIES):
    ext = layers['NDBI'][city].extent()
    add_map_panel(layers['NDBI'][city], 1, col, ext)

add_title('(a) NDVI, April\u2013June 2024', LEFT0, TOP0 + PANEL_H + 1, 3*PANEL_W + 2*GAP_X, 4, size=8)
add_title('(b) NDBI, April\u2013June 2024', LEFT0, TOP0 + 2*PANEL_H + GAP_Y + 1, 3*PANEL_W + 2*GAP_X, 4, size=8)

# ---- 5. North arrow on each panel --------------
# (kept minimal here -- reuse the same QgsLayoutItemPicture north-arrow SVG
#  approach already used in Figs 4-7's script; omitted inline for brevity,
#  copy the add_north_arrow() helper from Fig4_UTSI_compose_QGIS.py if it
#  is not already a shared helper module.)

# ---- 6. Colour bars below each row -----------------------------------------
# PyQGIS has no first-class standalone colour-bar layout item; the Figs 4-7
# scripts already solved this with a manually drawn gradient + tick labels.
# Reuse that same helper (do not reinvent) -- apply it once below row (a)
# with NDVI_MIN/NDVI_MAX and once below row (b) with NDBI_MIN/NDBI_MAX.
# Placeholder call shown; replace with the actual shared helper name used in
# Fig4_UTSI_compose_QGIS.py / Fig6_NDVI_NDBI_Change_QGIS.py:
#
# add_colorbar_strip(layout, ndvi_ramp(NDVI_MIN, NDVI_MAX), NDVI_MIN, NDVI_MAX,
#                     x=LEFT0, y=TOP0+PANEL_H+5, w=3*PANEL_W+2*GAP_X, h=4,
#                     label='NDVI')
# add_colorbar_strip(layout, ndbi_ramp(NDBI_MIN, NDBI_MAX), NDBI_MIN, NDBI_MAX,
#                     x=LEFT0, y=TOP0+2*PANEL_H+GAP_Y+5, w=3*PANEL_W+2*GAP_X, h=4,
#                     label='NDBI')

# ---- 7. Export --------------------------------------------------------------
exporter = QgsLayoutExporter(layout)
settings = QgsLayoutExporter.ImageExportSettings()
settings.dpi = 600
result = exporter.exportToImage(OUT_PNG, settings)
print('Export result code (0 = success):', result)
print('Saved to:', OUT_PNG)
