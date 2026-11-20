# ==========================================================================
# fig7_cooling.py
# Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
# --------------------------------------------------------------------------
# Purpose : Figure 7: predicted LST cooling under a +20 % NDVI greening
#           scenario, sequential scale from pale yellow (0 C) to dark green
#           (1.80 C and above).
# Input   : LST_Cooling_<City>_SCALED_LiveBeta.tif (from scripts/gee/
#           04_utsi_and_cooling/04a)
# Output  : Fig7_Cooling.png (190 mm wide, 600 dpi)
# Check   : Console prints the raster statistics next to Table 8
#           (mean 0.783 / 0.707 / 0.602 C; peak 1.798 / 1.412 / 1.134 C).
# Used in : Figure 7
# Run     : QGIS 3.40 Python console (Plugins > Python Console > Show Editor >
#           open this file > Run). Set the data folder in the CONFIG block.
# ==========================================================================

import os

from qgis.core import (
    QgsProject, QgsRasterLayer, QgsRectangle,
    QgsCoordinateReferenceSystem, QgsCoordinateTransform,
    QgsSingleBandPseudoColorRenderer, QgsRasterShader, QgsColorRampShader,
    QgsPrintLayout, QgsLayoutItemMap, QgsLayoutItemLabel,
    QgsLayoutItemShape,
    QgsLayoutPoint, QgsLayoutSize, QgsLayoutMeasurement,
    QgsUnitTypes, QgsLayoutExporter, QgsLayoutItemMapGrid,
    QgsTextFormat, QgsFillSymbol,
)
from qgis.PyQt.QtGui import QColor, QFont
from qgis.PyQt.QtCore import Qt


class StopScript(Exception):
    """Stops THIS script only. Never use SystemExit / sys.exit() inside the
    QGIS Python console: it terminates the whole QGIS application."""

# ============================================================
# CONFIG
# ============================================================
BASE    = os.path.join(os.path.expanduser("~"), "SUHI_outputs")
TIF_DIR = os.path.join(BASE, "GeoTiffs")
OUT_PNG = os.path.join(BASE, "Fig7_Cooling.png")

CITIES = ["Tirupati", "Chittoor", "Puttur"]
TIF = {c: os.path.join(TIF_DIR, f"LST_Cooling_{c}_SCALED_LiveBeta.tif")
       for c in CITIES}

# Sequential scale from 0 to COOL_MAX degC. COOL_MAX = 1.80 covers the Table 8
# peaks (1.798 / 1.412 / 1.134 degC); higher values show the darkest green.
COOL_MAX = 1.80
RAMP_MIN, RAMP_MAX = 0.0, COOL_MAX

# ---- page / panel geometry (mm) ----
# 13 mm of clear space on the left of every panel for the y tick labels
PAGE_W      = 190.0
MARGIN_L    = 13.0
PANEL_GAP   = 13.0
MARGIN_T    = 5.0
TITLE_BAND  = 5.5
PANEL_Y     = MARGIN_T + TITLE_BAND
PANEL_W     = (PAGE_W - 2 * MARGIN_L - 2 * PANEL_GAP) / 3.0      # ~46 mm

# Panel padding and grid interval are derived from the measured raster extent.
# The regions span about 0.09 deg, so a fixed 0.1 deg interval would leave at
# most one gridline inside a panel.
PAD_FRACTION = 0.03        # 3% of extent per side -> raster fills ~94%
TARGET_TICKS = 4           # aim for ~4 gridlines per axis, whatever the span
# only steps that print with <=2 decimals ("79.42°E"), never 0.025-style
NICE_STEPS = [0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0]

XLAB_BAND   = 6.0                         # x tick labels sit here

# No scale bar: north arrow, colour bar and degree graticule only
# (0.1 deg of latitude is about 11.1 km).

CBAR_H      = 3.4
CBAR_W      = 52.0
# PANEL_H, CBAR_TOP and PAGE_H depend on the measured raster aspect and are
# computed once build_uniform_extent() has run.

FONT_FAMILY = "Arial"
FS_TITLE    = 8.0
FS_SMALL    = 6.5
FS_TINY     = 5.5
DPI         = 600

GRID_INTERVAL   = 0.10      # placeholder — AUTO-SET from measured extent
GRID_PRECISION  = 1         # placeholder — AUTO-SET with the interval
EXTENT_PAD      = 0.005     # degrees
CRS4326 = QgsCoordinateReferenceSystem("EPSG:4326")

# ============================================================
# 0. Pre-flight
# ============================================================
print("=" * 64)
print("Figure 7 — predicted cooling map")
print("=" * 64)

if not os.path.isdir(TIF_DIR):
    raise StopScript(f"GeoTiffs folder not found: {TIF_DIR}")

missing = [p for p in TIF.values() if not os.path.exists(p)]
if missing:
    print("\nERROR — input raster(s) not found:")
    for m in missing:
        print("   " + m)
    print("\nFiles present in " + TIF_DIR + ":")
    for f in sorted(os.listdir(TIF_DIR)):
        if f.lower().endswith((".tif", ".tiff")):
            print("   " + f)
    raise StopScript("Missing input rasters — nothing was rendered.")

project = QgsProject.instance()

# ============================================================
# 1. Rasters + shared colour ramp
# ============================================================
def ramp_stops():
    """Sequential: pale yellow (no cooling) -> dark green (strongest)."""
    return [
        (0.00, QColor("#FFFFCC")),
        (0.25, QColor("#C2E699")),
        (0.50, QColor("#78C679")),
        (0.75, QColor("#31A354")),
        (1.00, QColor("#006837")),
    ]


def lerp_color(t):
    stops = ramp_stops()
    t = max(0.0, min(1.0, t))
    for i in range(len(stops) - 1):
        t0, c0 = stops[i]
        t1, c1 = stops[i + 1]
        if t0 <= t <= t1:
            f = 0.0 if t1 == t0 else (t - t0) / (t1 - t0)
            return QColor(
                int(round(c0.red()   + f * (c1.red()   - c0.red()))),
                int(round(c0.green() + f * (c1.green() - c0.green()))),
                int(round(c0.blue()  + f * (c1.blue()  - c0.blue()))),
            )
    return stops[-1][1]


def utsi_renderer(layer):
    items = []
    for t, col in ramp_stops():
        val = RAMP_MIN + t * (RAMP_MAX - RAMP_MIN)
        if t == 0.0:
            lbl = f"\u2264 {RAMP_MIN:.2f}"
        elif t == 1.0:
            lbl = f"\u2265 {RAMP_MAX:.2f}"
        else:
            lbl = f"{val:.2f}"
        items.append(QgsColorRampShader.ColorRampItem(val, col, lbl))

    fn = QgsColorRampShader()
    fn.setColorRampType(QgsColorRampShader.Interpolated)
    fn.setColorRampItemList(items)
    try:
        fn.setClip(False)
    except AttributeError:
        pass

    shader = QgsRasterShader()
    shader.setRasterShaderFunction(fn)
    r = QgsSingleBandPseudoColorRenderer(layer.dataProvider(), 1, shader)
    r.setClassificationMin(RAMP_MIN)
    r.setClassificationMax(RAMP_MAX)
    return r


layers, extents_4326 = {}, {}
print("\n--- raster diagnostics -------------------------------------------")
for city in CITIES:
    lyr = QgsRasterLayer(TIF[city], f"UTSI_{city}")
    if not lyr.isValid():
        raise StopScript(f"Raster failed to load: {TIF[city]}")
    lyr.setRenderer(utsi_renderer(lyr))
    lyr.triggerRepaint()
    project.addMapLayer(lyr, False)
    layers[city] = lyr

    st = lyr.dataProvider().bandStatistics(1)
    print(f"  {city:9s} CRS={lyr.crs().authid():12s} "
          f"min={st.minimumValue:8.4f} max={st.maximumValue:8.4f} "
          f"mean={st.mean:8.4f}")

    if lyr.crs().isValid() and lyr.crs() != CRS4326:
        xf = QgsCoordinateTransform(lyr.crs(), CRS4326, project)
        extents_4326[city] = xf.transformBoundingBox(lyr.extent())
    else:
        extents_4326[city] = lyr.extent()

print("\n  Table 8 reference — predicted cooling, +20% NDVI (04a):")
print("    mean  Tirupati 0.783 | Chittoor 0.707 | Puttur 0.602 degC")
print("    peak  Tirupati 1.798 | Chittoor 1.412 | Puttur 1.134 degC")
print(f"  Colour scale 0 to {COOL_MAX} degC; values above it show darkest green.")
print("    -> compare the printed min/max/mean above before using the figure.\n")

# ============================================================
# 2. build_uniform_extent
# ============================================================
def _nice_interval(span, target=TARGET_TICKS):
    """Pick the NICE_STEPS value closest to span/target — so the graticule
    always yields ~`target` ticks whether the map spans 0.09 deg or 5 deg."""
    want = span / float(target + 1)
    return min(NICE_STEPS, key=lambda s: abs(s - want))


def _decimals_for(interval):
    for d in (1, 2, 3, 4):
        if round(interval, d) == round(interval, 6) and interval >= 10 ** (-d):
            return d
    return 4


def _best_shift(center, size, slack, interval, steps=41):
    """
    Nudge a panel's centre within +/- slack to push the outermost gridlines
    as far from the frame edges as possible. Returns (shift, inset_deg,
    n_gridlines). The ROI stays fully inside because slack == the pad.
    """
    import math
    eps = 1e-9
    best_s, best_inset, best_n = 0.0, -1.0, 0
    for i in range(steps):
        s = -slack + 2.0 * slack * i / (steps - 1)
        b0 = center - size / 2.0 + s
        b1 = b0 + size
        k0 = math.ceil(b0 / interval + eps)
        k1 = math.floor(b1 / interval - eps)
        if k1 < k0:
            continue
        inset = min(k0 * interval - b0, b1 - k1 * interval)
        if inset > best_inset:
            best_s, best_inset, best_n = s, inset, (k1 - k0 + 1)
    return best_s, best_inset, best_n


def build_uniform_extent(ext_dict):
    raw_w = max(e.width() for e in ext_dict.values())
    raw_h = max(e.height() for e in ext_dict.values())
    pad_x = raw_w * PAD_FRACTION
    pad_y = raw_h * PAD_FRACTION
    # one box size for all panels -> identical map scale
    box_w = raw_w + 2 * pad_x
    box_h = raw_h + 2 * pad_y

    global GRID_INTERVAL, GRID_PRECISION
    GRID_INTERVAL = _nice_interval(min(box_w, box_h))
    GRID_PRECISION = _decimals_for(GRID_INTERVAL)
    print(f"\n  Measured span {raw_w:.4f} x {raw_h:.4f} deg "
          f"(~{raw_w * 111.3 * 0.973:.1f} x {raw_h * 111.3:.1f} km)")
    print(f"  -> grid interval {GRID_INTERVAL} deg, "
          f"{GRID_PRECISION} decimals  [auto]")

    out = {}
    for name, e in ext_dict.items():
        cx, cy = e.center().x(), e.center().y()
        # Every raster sits centred in its frame;
        # slack=0 -> _best_shift only reports tick count and inset.
        sx, ix, nx = _best_shift(cx, box_w, 0.0, GRID_INTERVAL)
        sy, iy, ny = _best_shift(cy, box_h, 0.0, GRID_INTERVAL)
        x0 = cx - box_w / 2.0 + sx
        y0 = cy - box_h / 2.0 + sy
        box = QgsRectangle(x0, y0, x0 + box_w, y0 + box_h)

        if not box.contains(e):
            print(f"  WARNING {name}: box does not fully contain the raster "
                  f"— increase EXTENT_PAD_DEG.")
        out[name] = box

        # inset in mm, so it can be compared against label width directly
        panel_h = PANEL_W * box_h / box_w          # aspect-locked panel height
        ix_mm = ix / box_w * PANEL_W
        iy_mm = iy / box_h * panel_h
        print(f"  {name:9s} {x0:.3f}-{x0 + box_w:.3f}E "
              f"{y0:.3f}-{y0 + box_h:.3f}N | {nx} lon, {ny} lat ticks | "
              f"edge inset {ix_mm:.1f}/{iy_mm:.1f} mm")

    fill_w = raw_w / box_w * 100
    fill_h = raw_h / box_h * 100
    print(f"  Uniform box {box_w:.4f} x {box_h:.4f} deg — identical scale on "
          f"all panels; raster fills {fill_w:.0f}% x {fill_h:.0f}% of panel.")
    print(f"  (a tick label is ~4 mm half-width; insets above must exceed it)")
    return out, box_w, box_h


extents, BOX_W, BOX_H = build_uniform_extent(extents_4326)

# ---- geometry that depends on the measured box aspect ---------------------
PANEL_H  = PANEL_W * BOX_H / BOX_W        # aspect-locked: no raster distortion
CBAR_TOP = PANEL_Y + PANEL_H + XLAB_BAND + 2.5
PAGE_H   = CBAR_TOP + CBAR_H + 9.0
print(f"  Panels {PANEL_W:.1f} x {PANEL_H:.1f} mm | page {PAGE_W:.0f} x "
      f"{PAGE_H:.1f} mm")

# ============================================================
# 3. Layout
# ============================================================
mgr = project.layoutManager()
for old in mgr.layouts():
    if old.name() == "Figure7_Cooling":
        mgr.removeLayout(old)

layout = QgsPrintLayout(project)
layout.initializeDefaults()
layout.setName("Figure7_Cooling")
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
for i, city in enumerate(CITIES):
    x = MARGIN_L + i * (PANEL_W + PANEL_GAP)
    y = PANEL_Y

    m = QgsLayoutItemMap(layout)
    m.attemptMove(P(x, y))
    m.attemptResize(S(PANEL_W, PANEL_H))
    m.setCrs(CRS4326)
    m.setLayers([layers[city]])
    m.setExtent(extents[city])
    m.setBackgroundColor(QColor(255, 255, 255))
    m.setFrameEnabled(True)
    m.setFrameStrokeWidth(
        QgsLayoutMeasurement(0.2, QgsUnitTypes.LayoutMillimeters))
    layout.addLayoutItem(m)
    panel_maps.append(m)

    # ---- graticule (degrees) --------------------------------------------
    g = m.grid()
    g.setEnabled(True)
    g.setCrs(CRS4326)
    g.setIntervalX(GRID_INTERVAL)
    g.setIntervalY(GRID_INTERVAL)
    g.setStyle(QgsLayoutItemMapGrid.FrameAnnotationsOnly)
    g.setAnnotationEnabled(True)
    g.setAnnotationPrecision(GRID_PRECISION)
    g.setAnnotationFontColor(QColor(30, 30, 30))
    # Ticks read "79.5°E" / "13.5°N".
    try:
        g.setAnnotationFormat(QgsLayoutItemMapGrid.DecimalWithSuffix)
    except Exception:
        pass
    try:
        g.setAnnotationTextFormat(text_fmt(FS_TINY))
    except Exception:
        pass
    # Left/Bottom must be ShowAll EXPLICITLY — the default gave one tick/edge
    g.setAnnotationDisplay(QgsLayoutItemMapGrid.ShowAll,
                           QgsLayoutItemMapGrid.Left)
    g.setAnnotationDisplay(QgsLayoutItemMapGrid.ShowAll,
                           QgsLayoutItemMapGrid.Bottom)
    g.setAnnotationDisplay(QgsLayoutItemMapGrid.HideAll,
                           QgsLayoutItemMapGrid.Top)
    g.setAnnotationDisplay(QgsLayoutItemMapGrid.HideAll,
                           QgsLayoutItemMapGrid.Right)
    g.setAnnotationPosition(QgsLayoutItemMapGrid.OutsideMapFrame,
                            QgsLayoutItemMapGrid.Bottom)
    g.setAnnotationPosition(QgsLayoutItemMapGrid.OutsideMapFrame,
                            QgsLayoutItemMapGrid.Left)
    g.setAnnotationDirection(QgsLayoutItemMapGrid.Horizontal,
                             QgsLayoutItemMapGrid.Left)
    g.setAnnotationDirection(QgsLayoutItemMapGrid.Horizontal,
                             QgsLayoutItemMapGrid.Bottom)
    try:
        g.setAnnotationFrameDistance(1.0)
    except Exception:
        pass
    g.setFrameStyle(QgsLayoutItemMapGrid.NoFrame)

    # ---- region name above the frame, not on the raster ----
    add_label(f"({'abc'[i]}) {city}", x, MARGIN_T, PANEL_W, TITLE_BAND - 0.8,
              size=FS_TITLE, bold=True, backing=False, align=Qt.AlignHCenter)

    # ---- north arrow: plain typographic marker (inside, top-right) ------
    na = add_label("N\n\u25b2", x + PANEL_W - 6.0, y + 0.6, 5.2, 7.0,
                   size=FS_SMALL, bold=True, align=Qt.AlignHCenter)
    try:
        na.setVAlign(Qt.AlignTop)
    except Exception:
        pass

# (no axis titles — the °E / °N suffix on each tick carries the units)

# ============================================================
# 4. Horizontal colour bar (bottom, centred)
# ============================================================
cbar_x = (PAGE_W - CBAR_W) / 2.0
N_SEG = 72
seg_w = CBAR_W / N_SEG

for k in range(N_SEG):
    t = (k + 0.5) / N_SEG
    rect = QgsLayoutItemShape(layout)
    rect.setShapeType(QgsLayoutItemShape.Rectangle)
    rect.setSymbol(QgsFillSymbol.createSimple({
        'color': lerp_color(t).name(),
        'outline_style': 'no',
    }))
    rect.attemptMove(P(cbar_x + k * seg_w, CBAR_TOP))
    rect.attemptResize(S(seg_w + 0.06, CBAR_H))   # overlap kills hairlines
    layout.addLayoutItem(rect)

frame = QgsLayoutItemShape(layout)
frame.setShapeType(QgsLayoutItemShape.Rectangle)
frame.setSymbol(QgsFillSymbol.createSimple({
    'color': '0,0,0,0',
    'outline_color': '#333333',
    'outline_width': '0.15',
}))
frame.attemptMove(P(cbar_x, CBAR_TOP))
frame.attemptResize(S(CBAR_W, CBAR_H))
layout.addLayoutItem(frame)

for v in [0.0, COOL_MAX / 3, 2 * COOL_MAX / 3, COOL_MAX]:
    t = (v - RAMP_MIN) / (RAMP_MAX - RAMP_MIN)
    lx = cbar_x + t * CBAR_W
    if abs(v - RAMP_MIN) < 1e-9:
        txt = "\u2264 0.0"
    elif abs(v - RAMP_MAX) < 1e-9:
        txt = f"\u2265 {v:.1f}"
    else:
        txt = f"{v:.1f}"
    add_label(txt, lx - 6.0, CBAR_TOP + CBAR_H + 0.4, 12.0, 3.4,
              size=FS_TINY, backing=False, align=Qt.AlignHCenter)

add_label("Predicted LST cooling (\u00b0C), +20% NDVI",
          cbar_x - 20.0, CBAR_TOP - 4.6, CBAR_W + 40.0, 4.0,
          size=FS_SMALL, bold=True, backing=False, align=Qt.AlignHCenter)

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
    print(f"  {PAGE_W:.0f} x {PAGE_H:.0f} mm @ {DPI} dpi  ({kb:.0f} KB)")
    print(f"  panels {PANEL_W:.1f} x {PANEL_H:.1f} mm, "
          f"{PANEL_GAP:.0f} mm gap for y tick labels")
    print("  north arrow per panel | degree graticule | colour bar at bottom")
else:
    print(f"\nEXPORT FAILED (code {res}) -> {OUT_PNG}")
