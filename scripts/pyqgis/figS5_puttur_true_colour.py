# ==========================================================================
# figS5_puttur_true_colour.py
# Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
# --------------------------------------------------------------------------
# Purpose : Supplementary Figure S5: true-colour Landsat composites of
#           Puttur, (a) April-June 2013-2016 and (b) April-June 2024, with a
#           shared 2-98th percentile stretch pooled over both rasters
#           (R 0.045245-0.177920, G 0.055173-0.136875, B 0.022668-0.082398),
#           1-5 km distance rings and the region centroid.
# Input   : Puttur_TrueColour_Baseline_2013_2016.tif, Puttur_TrueColour_2024.tif
#           (from scripts/gee/05_change_analysis/05f)
# Check   : Console prints per-band min/max; baseline R 0.032568-0.260075,
#           current R 0.029845-0.277249.
# Output  : Fig_S5_Puttur_TrueColour.png
# Used in : Supplementary Figure S5
# Run     : QGIS 3.40 Python console (Plugins > Python Console > Show Editor >
#           open this file > Run). Set the data folder in the CONFIG block.
# ==========================================================================

import math
import os

from qgis.core import (
    QgsProject, QgsRasterLayer, QgsRectangle, QgsPointXY, QgsGeometry,
    QgsCoordinateReferenceSystem, QgsCoordinateTransform,
    QgsMultiBandColorRenderer, QgsContrastEnhancement,
    QgsPrintLayout, QgsLayoutItemMap, QgsLayoutItemLabel, QgsLayoutItemShape,
    QgsLayoutItemScaleBar,
    QgsLayoutPoint, QgsLayoutSize, QgsLayoutMeasurement,
    QgsUnitTypes, QgsLayoutExporter, QgsLayoutItemMapGrid,
    QgsTextFormat, QgsFillSymbol, QgsVectorLayer, QgsFeature,
    QgsField, QgsFields, QgsSymbol, QgsSingleSymbolRenderer,
    QgsPalLayerSettings, QgsVectorLayerSimpleLabeling,
    QgsMarkerSymbol, QgsTextBufferSettings,
)
from qgis.PyQt.QtGui import QColor, QFont
from qgis.PyQt.QtCore import Qt, QVariant


class StopScript(Exception):
    """Stops THIS script only. Never use SystemExit / sys.exit() inside the
    QGIS Python console: it terminates the whole QGIS application."""


# ============================================================
# CONFIG - EDIT THESE TWO LINES FOR YOUR MACHINE
# ============================================================
BASE    = os.path.join(os.path.expanduser("~"), "SUHI_outputs")
TIF_DIR = os.path.join(BASE, "GeoTiffs")   # GeoTIFF inputs
OUT_PNG = os.path.join(BASE, "Fig_S5_Puttur_TrueColour.png")

# Input rasters use the .tif extension.
F_BASE = os.path.join(TIF_DIR, "Puttur_TrueColour_Baseline_2013_2016.tif")
F_CUR  = os.path.join(TIF_DIR, "Puttur_TrueColour_2024.tif")

# Shared pooled 2nd-98th percentile stretch (see header note — computed from
# the actual verified rasters, not eyeballed).
STRETCH_LOW  = [0.045245, 0.055173, 0.022668]   # R, G, B
STRETCH_HIGH = [0.177920, 0.136875, 0.082398]   # R, G, B

# ROI centroid (same as every Puttur script) -> rings drawn around this point
CEN_LON, CEN_LAT = 79.5477, 13.442801
RING_KM = [1, 2, 3, 4, 5]
RING_LABEL_BEARING_DEG = 45.0   # NE, matches the matplotlib version's placement

PAD_FRACTION = 0.015   # small pad so the 5 km ring isn't clipped at the frame edge

FONT_FAMILY = "Arial"
FS_TITLE = 8.0
FS_SMALL = 6.5
FS_TINY  = 5.5
DPI = 600

GRID_INTERVAL  = 0.02
GRID_PRECISION = 2
CRS4326  = QgsCoordinateReferenceSystem("EPSG:4326")
CRS32644 = QgsCoordinateReferenceSystem("EPSG:32644")

PANELS = [
    ("a", F_BASE, "(a) Baseline: Landsat 8, April\u2013June 2013\u20132016 (23 scenes)"),
    ("b", F_CUR,  "(b) Landsat 8/9, April\u2013June 2024 (14 scenes)"),
]

# ============================================================
# 0. Pre-flight
# ============================================================
print("=" * 64)
print("Supplementary Figure S5 — Puttur true-colour composites (PyQGIS)")
print("=" * 64)

if not os.path.isdir(TIF_DIR):
    raise StopScript(f"GeoTiffs folder not found: {TIF_DIR}")

missing = [p for p in (F_BASE, F_CUR) if not os.path.exists(p)]
if missing:
    print("\nERROR — input raster(s) not found:")
    for m in missing:
        print("   " + m)
    print("\nFiles present in " + TIF_DIR + ":")
    for f in sorted(os.listdir(TIF_DIR)):
        if f.lower().endswith((".tif", ".tiff")):
            print("   " + f)
    raise StopScript("Missing input rasters — nothing was rendered. "
                      "Check filenames: extension is .tif, not .tiff.")

project = QgsProject.instance()

# ============================================================
# 1. Rasters + shared RGB stretch
# ============================================================
def rgb_renderer(layer):
    r = QgsMultiBandColorRenderer(layer.dataProvider(), 1, 2, 3)
    for setter, lo, hi in zip(
        (r.setRedContrastEnhancement, r.setGreenContrastEnhancement,
         r.setBlueContrastEnhancement),
        STRETCH_LOW, STRETCH_HIGH,
    ):
        ce = QgsContrastEnhancement(layer.dataProvider().dataType(1))
        ce.setContrastEnhancementAlgorithm(
            QgsContrastEnhancement.StretchToMinimumMaximum)
        ce.setMinimumValue(lo)
        ce.setMaximumValue(hi)
        setter(ce)
    return r


raster_layers = {}
extent_native = None
print("\n--- raster diagnostics -------------------------------------------")
for key, path, _ in PANELS:
    lyr = QgsRasterLayer(path, f"TrueColour_{key}")
    if not lyr.isValid():
        raise StopScript(f"Raster failed to load: {path}")
    if lyr.crs() != CRS32644:
        print(f"  WARNING {key}: CRS is {lyr.crs().authid()}, expected EPSG:32644")
    lyr.setRenderer(rgb_renderer(lyr))
    lyr.triggerRepaint()
    project.addMapLayer(lyr, False)
    raster_layers[key] = lyr

    for i, name in enumerate(["Red", "Green", "Blue"], start=1):
        st = lyr.dataProvider().bandStatistics(i)
        print(f"  {key} {name:5s} min={st.minimumValue:9.6f} "
              f"max={st.maximumValue:9.6f}  "
              f"(expected ~{STRETCH_LOW[i-1]:.4f}-{STRETCH_HIGH[i-1]:.4f} stretch range)")

    if extent_native is None:
        extent_native = QgsRectangle(lyr.extent())
    else:
        if (round(lyr.extent().width(), 1) != round(extent_native.width(), 1)
                or round(lyr.extent().height(), 1) != round(extent_native.height(), 1)):
            print(f"  WARNING {key}: extent differs from the other panel — "
                  f"rings/centroid were built for one shared extent.")

print(f"\n  Shared extent: {extent_native.toString()}  "
      f"({extent_native.width():.0f} x {extent_native.height():.0f} m)")

# ============================================================
# 2. Centroid in raster CRS (metres) + padded panel extent
# ============================================================
xf = QgsCoordinateTransform(CRS4326, CRS32644, project)
cen_native = xf.transform(QgsPointXY(CEN_LON, CEN_LAT))
cx, cy = cen_native.x(), cen_native.y()
print(f"  Centroid (EPSG:32644): {cx:.1f}, {cy:.1f}")

pad_x = extent_native.width() * PAD_FRACTION
pad_y = extent_native.height() * PAD_FRACTION
panel_extent = QgsRectangle(
    extent_native.xMinimum() - pad_x, extent_native.yMinimum() - pad_y,
    extent_native.xMaximum() + pad_x, extent_native.yMaximum() + pad_y,
)
BOX_W = panel_extent.width()
BOX_H = panel_extent.height()

# ============================================================
# 3. Ring / centroid / ring-label memory layers (shared by both panels)
# ============================================================
def make_rings_layer():
    lyr = QgsVectorLayer(f"Polygon?crs={CRS32644.authid()}", "rings", "memory")
    pr = lyr.dataProvider()
    feats = []
    for r_km in RING_KM:
        geom = QgsGeometry.fromPointXY(QgsPointXY(cx, cy)).buffer(r_km * 1000.0, 90)
        f = QgsFeature()
        f.setGeometry(geom)
        feats.append(f)
    pr.addFeatures(feats)
    lyr.updateExtents()
    sym = QgsFillSymbol.createSimple({
        'color': '0,0,0,0', 'outline_color': 'yellow',
        'outline_width': '0.35', 'outline_width_unit': 'MM',
    })
    lyr.setRenderer(QgsSingleSymbolRenderer(sym))
    return lyr


def make_centroid_layer():
    lyr = QgsVectorLayer(f"Point?crs={CRS32644.authid()}", "centroid", "memory")
    pr = lyr.dataProvider()
    f = QgsFeature()
    f.setGeometry(QgsGeometry.fromPointXY(QgsPointXY(cx, cy)))
    pr.addFeatures([f])
    lyr.updateExtents()
    sym = QgsMarkerSymbol.createSimple({
        'name': 'cross', 'color': 'yellow', 'outline_color': 'yellow',
        'size': '3.2', 'size_unit': 'MM', 'line_width': '0.6',
        'line_width_unit': 'MM',
    })
    lyr.setRenderer(QgsSingleSymbolRenderer(sym))
    return lyr


def make_ring_label_layer():
    fields = QgsFields()
    fields.append(QgsField("lbl", QVariant.String))
    lyr = QgsVectorLayer(f"Point?crs={CRS32644.authid()}", "ring_labels", "memory")
    pr = lyr.dataProvider()
    pr.addAttributes(fields)
    lyr.updateFields()
    theta = math.radians(RING_LABEL_BEARING_DEG)
    feats = []
    for r_km in RING_KM:
        px = cx + r_km * 1000.0 * math.sin(theta)
        py = cy + r_km * 1000.0 * math.cos(theta)
        f = QgsFeature(lyr.fields())
        f.setGeometry(QgsGeometry.fromPointXY(QgsPointXY(px, py)))
        f.setAttribute("lbl", f"{r_km} km")
        feats.append(f)
    pr.addFeatures(feats)
    lyr.updateExtents()

    settings = QgsPalLayerSettings()
    settings.fieldName = "lbl"
    fmt = QgsTextFormat()
    qf = QFont(FONT_FAMILY)
    fmt.setFont(qf)
    fmt.setSize(FS_TINY)
    fmt.setSizeUnit(QgsUnitTypes.RenderPoints)
    fmt.setColor(QColor("yellow"))
    buf = QgsTextBufferSettings()
    buf.setEnabled(True)
    buf.setSize(0.6)
    buf.setColor(QColor("black"))
    fmt.setBuffer(buf)
    settings.setFormat(fmt)
    lyr.setLabeling(QgsVectorLayerSimpleLabeling(settings))
    lyr.setLabelsEnabled(True)
    # Label text only — no visible point marker for these placement points.
    invisible = QgsMarkerSymbol.createSimple({'size': '0', 'outline_style': 'no'})
    lyr.setRenderer(QgsSingleSymbolRenderer(invisible))
    return lyr


rings_layer = make_rings_layer()
centroid_layer = make_centroid_layer()
ring_labels_layer = make_ring_label_layer()
for lyr in (rings_layer, centroid_layer, ring_labels_layer):
    project.addMapLayer(lyr, False)

# ============================================================
# 4. Layout — two panels side by side
# ============================================================
PAGE_W   = 180.0
MARGIN_L = 10.0
PANEL_GAP = 10.0
MARGIN_T = 5.0
TITLE_BAND = 10.5   # tall enough for the longer (a) caption to wrap to 2 lines
                     # without crowding the map frame below it
PANEL_Y  = MARGIN_T + TITLE_BAND
PANEL_W  = (PAGE_W - 2 * MARGIN_L - PANEL_GAP) / 2.0
PANEL_H  = PANEL_W * BOX_H / BOX_W
PAGE_H   = PANEL_Y + PANEL_H + 12.0

mgr = project.layoutManager()
for old in mgr.layouts():
    if old.name() == "FigureS5_Puttur_TrueColour":
        mgr.removeLayout(old)

layout = QgsPrintLayout(project)
layout.initializeDefaults()
layout.setName("FigureS5_Puttur_TrueColour")
layout.pageCollection().page(0).setPageSize(
    QgsLayoutSize(PAGE_W, PAGE_H, QgsUnitTypes.LayoutMillimeters))


def P(x, y):
    return QgsLayoutPoint(x, y, QgsUnitTypes.LayoutMillimeters)


def S(w, h):
    return QgsLayoutSize(w, h, QgsUnitTypes.LayoutMillimeters)


def text_fmt(size, bold=False):
    f = QgsTextFormat()
    qf = QFont(FONT_FAMILY)
    qf.setBold(bold)
    f.setFont(qf)
    f.setSize(size)
    f.setSizeUnit(QgsUnitTypes.RenderPoints)
    return f


def add_label(text, x, y, w, h, size=FS_SMALL, bold=False,
              backing=True, align=Qt.AlignLeft):
    lab = QgsLayoutItemLabel(layout)
    lab.setText(text)
    qf = QFont(FONT_FAMILY, int(size))
    qf.setBold(bold)
    lab.setFont(qf)
    try:
        lab.setTextFormat(text_fmt(size, bold))
    except Exception:
        pass
    try:
        lab.setHAlign(align)
    except Exception:
        pass
    if backing:
        lab.setBackgroundEnabled(True)
        lab.setBackgroundColor(QColor(255, 255, 255, 210))
    lab.attemptMove(P(x, y))
    lab.attemptResize(S(w, h))
    layout.addLayoutItem(lab)
    return lab


panel_maps = []
for i, (key, path, title) in enumerate(PANELS):
    x = MARGIN_L + i * (PANEL_W + PANEL_GAP)
    y = PANEL_Y

    m = QgsLayoutItemMap(layout)
    m.attemptMove(P(x, y))
    m.attemptResize(S(PANEL_W, PANEL_H))
    m.setCrs(CRS32644)
    # raster at the bottom, rings/labels/centroid on top
    m.setLayers([ring_labels_layer, centroid_layer, rings_layer, raster_layers[key]])
    m.setExtent(panel_extent)
    m.setBackgroundColor(QColor(255, 255, 255))
    m.setFrameEnabled(True)
    m.setFrameStrokeWidth(
        QgsLayoutMeasurement(0.2, QgsUnitTypes.LayoutMillimeters))
    layout.addLayoutItem(m)
    panel_maps.append(m)

    g = m.grid()
    g.setEnabled(True)
    g.setCrs(CRS4326)
    g.setIntervalX(GRID_INTERVAL)
    g.setIntervalY(GRID_INTERVAL)
    g.setStyle(QgsLayoutItemMapGrid.FrameAnnotationsOnly)
    g.setAnnotationEnabled(True)
    g.setAnnotationPrecision(GRID_PRECISION)
    g.setAnnotationFontColor(QColor(30, 30, 30))
    try:
        g.setAnnotationFormat(QgsLayoutItemMapGrid.DecimalWithSuffix)
    except Exception:
        pass
    try:
        g.setAnnotationTextFormat(text_fmt(FS_TINY))
    except Exception:
        pass
    g.setAnnotationDisplay(QgsLayoutItemMapGrid.ShowAll, QgsLayoutItemMapGrid.Left)
    g.setAnnotationDisplay(QgsLayoutItemMapGrid.ShowAll, QgsLayoutItemMapGrid.Bottom)
    g.setAnnotationDisplay(QgsLayoutItemMapGrid.HideAll, QgsLayoutItemMapGrid.Top)
    g.setAnnotationDisplay(QgsLayoutItemMapGrid.HideAll, QgsLayoutItemMapGrid.Right)
    g.setAnnotationPosition(QgsLayoutItemMapGrid.OutsideMapFrame, QgsLayoutItemMapGrid.Bottom)
    g.setAnnotationPosition(QgsLayoutItemMapGrid.OutsideMapFrame, QgsLayoutItemMapGrid.Left)
    g.setAnnotationDirection(QgsLayoutItemMapGrid.Horizontal, QgsLayoutItemMapGrid.Left)
    g.setAnnotationDirection(QgsLayoutItemMapGrid.Horizontal, QgsLayoutItemMapGrid.Bottom)
    try:
        g.setAnnotationFrameDistance(1.0)
    except Exception:
        pass
    g.setFrameStyle(QgsLayoutItemMapGrid.NoFrame)

    add_label(title, x, MARGIN_T, PANEL_W, TITLE_BAND - 0.8,
              size=FS_TITLE, bold=True, backing=False, align=Qt.AlignHCenter)

    # North arrow (text style, matches Fig4/Fig5 — version-robust across
    # QGIS releases rather than relying on a north-arrow SVG item)
    na = add_label("N\n\u25b2", x + PANEL_W - 7.0, y + 0.8, 5.5, 7.5,
                   size=FS_SMALL, bold=True, align=Qt.AlignHCenter)
    try:
        na.setVAlign(Qt.AlignTop)
    except Exception:
        pass

    # Scale bar, lower-left, in km (native scale bar item — identical extent
    # on both panels so one setup is representative of both)
    sb = QgsLayoutItemScaleBar(layout)
    sb.setLinkedMap(m)
    sb.setStyle('Single Box')
    sb.setUnits(QgsUnitTypes.DistanceKilometers)
    sb.setNumberOfSegments(2)
    sb.setNumberOfSegmentsLeft(0)
    sb.setUnitsPerSegment(1.0)
    sb.setUnitLabel('km')
    sb.setFont(QFont(FONT_FAMILY, int(FS_TINY)))
    try:
        sb.setTextFormat(text_fmt(FS_TINY))
    except Exception:
        pass
    # Colour bar placed above the lower frame, with a white semi-transparent backing.
    try:
        sb.setBackgroundEnabled(True)
        sb.setBackgroundColor(QColor(255, 255, 255, 215))
    except Exception:
        pass
    sb.update()
    sb.attemptMove(P(x + 2.0, y + PANEL_H - 15.0))
    sb.attemptResize(S(24.0, 6.0))
    layout.addLayoutItem(sb)

# ============================================================
# 5. Export
# ============================================================
mgr.addLayout(layout)

exporter = QgsLayoutExporter(layout)
settings = QgsLayoutExporter.ImageExportSettings()
settings.dpi = DPI
settings.cropToContents = False

res = exporter.exportToImage(OUT_PNG, settings)
if res == QgsLayoutExporter.Success:
    kb = os.path.getsize(OUT_PNG) / 1024.0
    print(f"\nSUCCESS -> {OUT_PNG}")
    print(f"  {PAGE_W:.0f} x {PAGE_H:.1f} mm @ {DPI} dpi  ({kb:.0f} KB)")
else:
    print(f"\nEXPORT FAILED (code {res}) -> {OUT_PNG}")
