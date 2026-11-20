# ==========================================================================
# fig6_ndvi_ndbi_change.py
# Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
# --------------------------------------------------------------------------
# Purpose : Figure 6: NDVI change (upper row) and NDBI change (lower row),
#           2013-2016 baseline to 2024.
# Input   : NDVI_Change_<City>_T6BASIS.tif and NDBI_Change_<City>_T6BASIS.tif
#           (from scripts/gee/05_change_analysis/05b)
# Output  : Fig6_NDVI_NDBI_Change.png (190 mm wide, 600 dpi)
# Check   : Console compares the raster statistics with Table 6.
# Used in : Figure 6
# Run     : QGIS 3.40 Python console (Plugins > Python Console > Show Editor >
#           open this file > Run). Set the data folder in the CONFIG block.
# ==========================================================================

import os
import glob
import math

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
OUT_PNG = os.path.join(BASE, "Fig6_NDVI_NDBI_Change.png")

CITIES = ["Tirupati", "Chittoor", "Puttur"]
VARS   = ["NDVI", "NDBI"]                 # row order

# Pin exact filenames here ONLY if the auto-match finds more than one, e.g.
#   FILE_OVERRIDE = {("NDVI", "Tirupati"): "NDVI_Change_Tirupati_SCALED.tif"}
FILE_OVERRIDE = {}

# NDVI colours: "red_green" matches the current caption wording.
# "magenta_green" is colour-blind safe (validated: deutan dE 11.9 vs 2.5 for
# red/green). If you switch, change the caption to "magenta = decrease".
NDVI_PALETTE = "red_green"

# Colour-scale limit per variable (symmetric about zero). None = automatic:
# the 98th percentile of |change| pooled over the three cities, rounded up to
# a clean value, so a few extreme pixels cannot wash out the map.
LIMIT_OVERRIDE = {"NDVI": None, "NDBI": None}
NICE_LIMITS = [0.02, 0.03, 0.04, 0.05, 0.06, 0.08, 0.10, 0.12, 0.15,
               0.20, 0.25, 0.30, 0.40, 0.50]

# ---- page / panel geometry (mm) — identical to Fig. 4/5 -------------------
PAGE_W      = 190.0
MARGIN_L    = 13.0
PANEL_GAP   = 13.0
MARGIN_T    = 5.0
TITLE_BAND  = 5.5
PANEL_W     = (PAGE_W - 2 * MARGIN_L - 2 * PANEL_GAP) / 3.0      # ~46 mm
XLAB_BAND   = 6.0
ROW_GAP     = 3.0
CBAR_H      = 3.4
CBAR_W      = 52.0

PAD_FRACTION = 0.03
TARGET_TICKS = 4
NICE_STEPS   = [0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0]

FONT_FAMILY = "Arial"
FS_TITLE    = 8.0
FS_SMALL    = 6.5
FS_TINY     = 5.5
DPI         = 600

GRID_INTERVAL  = 0.10      # placeholder — AUTO-SET from measured extent
GRID_PRECISION = 1         # placeholder — AUTO-SET with the interval
CRS4326 = QgsCoordinateReferenceSystem("EPSG:4326")

# Table 6 — for the console check
TABLE6 = {
    "NDVI": {"mean": {"Tirupati": -0.019, "Chittoor": +0.024, "Puttur": -0.013},
             "pct":  {"Tirupati": 59.0,   "Chittoor": 35.2,   "Puttur": 55.5},
             "pct_label": "% pixels with NDVI decline (<0)"},
    "NDBI": {"mean": {"Tirupati": +0.005, "Chittoor": +0.017, "Puttur": +0.017},
             "pct":  {"Tirupati": 53.9,   "Chittoor": 69.1,   "Puttur": 62.7},
             "pct_label": "% pixels with NDBI increase (>0)"},
}

# ============================================================
# 0. Pre-flight — find the input files
# ============================================================
print("=" * 64)
print("Figure 6 — NDVI / NDBI change maps")
print("=" * 64)

if not os.path.isdir(TIF_DIR):
    raise StopScript(f"GeoTiffs folder not found: {TIF_DIR}")


def _list_tifs():
    return sorted(f for f in os.listdir(TIF_DIR)
                  if f.lower().endswith((".tif", ".tiff")))


TIF, problems = {}, []
for var in VARS:
    for city in CITIES:
        if (var, city) in FILE_OVERRIDE:
            p = os.path.join(TIF_DIR, FILE_OVERRIDE[(var, city)])
            if os.path.exists(p):
                TIF[(var, city)] = p
            else:
                problems.append(f"override not found: {p}")
            continue
        hits = sorted(glob.glob(os.path.join(TIF_DIR, f"{var}_Change_{city}*.tif")))
        if len(hits) == 1:
            TIF[(var, city)] = hits[0]
        elif not hits:
            problems.append(f"no file matching {var}_Change_{city}*.tif")
        else:
            problems.append(f"{len(hits)} files match {var}_Change_{city}*.tif: "
                            + ", ".join(os.path.basename(h) for h in hits)
                            + "  -> pin one in FILE_OVERRIDE")

if problems:
    print("\nERROR — input file problems:")
    for p in problems:
        print("   " + p)
    print("\nFiles present in " + TIF_DIR + ":")
    for f in _list_tifs():
        print("   " + f)
    raise StopScript("Input files not resolved — nothing was rendered.")

print("\nInput files:")
for k in sorted(TIF):
    print(f"   {k[0]} {k[1]:9s} <- {os.path.basename(TIF[k])}")

project = QgsProject.instance()

# ============================================================
# 1. Colour ramps
# ============================================================
RAMPS = {
    # NDVI: decrease -> neutral -> increase
    "red_green":     ["#B2182B", "#F4A582", "#F7F7F7", "#A6DBA0", "#1B7837"],
    "magenta_green": ["#C51B7D", "#F1B6DA", "#F7F7F7", "#B8E186", "#4D9221"],
    # NDBI: decrease (blue) -> neutral -> increase (red)
    "blue_red":      ["#2166AC", "#92C5DE", "#F7F7F7", "#F4A582", "#B2182B"],
}
STOPS = {
    "NDVI": [(t, QColor(c)) for t, c in zip((0, .25, .5, .75, 1),
                                           RAMPS[NDVI_PALETTE])],
    "NDBI": [(t, QColor(c)) for t, c in zip((0, .25, .5, .75, 1),
                                           RAMPS["blue_red"])],
}


def lerp_color(stops, t):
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


def make_renderer(layer, stops, lim):
    items = []
    for t, col in stops:
        val = -lim + t * 2 * lim
        items.append(QgsColorRampShader.ColorRampItem(val, col, f"{val:+.3f}"))
    fn = QgsColorRampShader()
    fn.setColorRampType(QgsColorRampShader.Interpolated)
    fn.setColorRampItemList(items)
    try:
        fn.setClip(False)            # clip(True) renders out-of-range transparent
    except AttributeError:
        pass
    shader = QgsRasterShader()
    shader.setRasterShaderFunction(fn)
    r = QgsSingleBandPseudoColorRenderer(layer.dataProvider(), 1, shader)
    r.setClassificationMin(-lim)
    r.setClassificationMax(lim)
    return r


# ============================================================
# 2. Load rasters, measure them, check against Table 6
# ============================================================
def hist_summary(layer, bins=4000):
    """From the band histogram: |change| 98th percentile and the % of pixels
    below / above zero (bin straddling zero is split proportionally)."""
    dp = layer.dataProvider()
    st = dp.bandStatistics(1)
    lo, hi = st.minimumValue, st.maximumValue
    h = dp.histogram(1, bins, lo, hi)
    vec = list(h.histogramVector)
    total = float(sum(vec))
    if total <= 0 or hi <= lo:
        return st, None, None, None
    w = (hi - lo) / bins

    def pct_value(q):
        target, cum = q * total, 0.0
        for i, n in enumerate(vec):
            if cum + n >= target:
                frac = (target - cum) / n if n else 0.0
                return lo + (i + frac) * w
            cum += n
        return hi

    p02, p98 = pct_value(0.02), pct_value(0.98)
    neg = 0.0
    for i, n in enumerate(vec):
        b0, b1 = lo + i * w, lo + (i + 1) * w
        if b1 <= 0:
            neg += n
        elif b0 < 0 < b1:
            neg += n * (-b0) / w
    pct_neg = 100.0 * neg / total
    return st, max(abs(p02), abs(p98)), pct_neg, 100.0 - pct_neg


layers, ext_city, abs98 = {}, {}, {v: 0.0 for v in VARS}
print("\n--- raster diagnostics vs Table 6 (rescaled) ----------------------")
for var in VARS:
    t6 = TABLE6[var]
    print(f"\n  {var} change   [{t6['pct_label']}]")
    for city in CITIES:
        lyr = QgsRasterLayer(TIF[(var, city)], f"{var}_change_{city}")
        if not lyr.isValid():
            raise StopScript(f"Raster failed to load: {TIF[(var, city)]}")
        project.addMapLayer(lyr, False)
        layers[(var, city)] = lyr

        st, a98, pneg, ppos = hist_summary(lyr)
        if a98 is not None:
            abs98[var] = max(abs98[var], a98)
        pct = pneg if var == "NDVI" else ppos
        pct_txt = f"{pct:5.1f}%" if pct is not None else "  n/a"
        print(f"    {city:9s} CRS={lyr.crs().authid():10s} "
              f"min={st.minimumValue:+.3f} max={st.maximumValue:+.3f} "
              f"mean={st.mean:+.4f} (T6 {t6['mean'][city]:+.3f}) | "
              f"{pct_txt} (T6 {t6['pct'][city]:.1f}%)")

        e = lyr.extent()
        if lyr.crs().isValid() and lyr.crs() != CRS4326:
            e = QgsCoordinateTransform(lyr.crs(), CRS4326,
                                       project).transformBoundingBox(e)
        if city in ext_city:
            ext_city[city].combineExtentWith(e)     # NDVI + NDBI footprint
        else:
            ext_city[city] = QgsRectangle(e)

print("\n  -> If a mean or % is far from Table 6, check that the input is the")
print("     T6BASIS export of 05b (Chittoor NDVI decline should be about 35 %).")

# colour limits
LIM = {}
for var in VARS:
    if LIMIT_OVERRIDE.get(var):
        LIM[var] = float(LIMIT_OVERRIDE[var])
        how = "override"
    else:
        a = abs98[var] if abs98[var] > 0 else 0.10
        LIM[var] = next((n for n in NICE_LIMITS if n >= a - 1e-9), NICE_LIMITS[-1])
        how = f"auto (98th pct |change| = {abs98[var]:.3f})"
    print(f"  {var} colour range: +/-{LIM[var]:.2f}  [{how}]")

for (var, city), lyr in layers.items():
    lyr.setRenderer(make_renderer(lyr, STOPS[var], LIM[var]))
    lyr.triggerRepaint()

# ============================================================
# 3. Uniform extent + auto graticule (same logic as Fig. 4/5)
# ============================================================
def _nice_interval(span, target=TARGET_TICKS):
    want = span / float(target + 1)
    return min(NICE_STEPS, key=lambda s: abs(s - want))


def _decimals_for(interval):
    for d in (1, 2, 3, 4):
        if round(interval, d) == round(interval, 6) and interval >= 10 ** (-d):
            return d
    return 4


def _ticks(center, size, interval):
    eps = 1e-9
    b0 = center - size / 2.0
    k0 = math.ceil(b0 / interval + eps)
    k1 = math.floor((b0 + size) / interval - eps)
    return max(0, k1 - k0 + 1)


raw_w = max(e.width() for e in ext_city.values())
raw_h = max(e.height() for e in ext_city.values())
BOX_W = raw_w * (1 + 2 * PAD_FRACTION)
BOX_H = raw_h * (1 + 2 * PAD_FRACTION)
GRID_INTERVAL = _nice_interval(min(BOX_W, BOX_H))
GRID_PRECISION = _decimals_for(GRID_INTERVAL)
print(f"\n  Measured span {raw_w:.4f} x {raw_h:.4f} deg -> grid "
      f"{GRID_INTERVAL} deg [auto]")

extents = {}
for city, e in ext_city.items():
    cx, cy = e.center().x(), e.center().y()           # centred, no shift
    extents[city] = QgsRectangle(cx - BOX_W / 2, cy - BOX_H / 2,
                                 cx + BOX_W / 2, cy + BOX_H / 2)
    print(f"  {city:9s} {_ticks(cx, BOX_W, GRID_INTERVAL)} lon, "
          f"{_ticks(cy, BOX_H, GRID_INTERVAL)} lat ticks")

PANEL_H = PANEL_W * BOX_H / BOX_W
ROW_H   = TITLE_BAND + PANEL_H + XLAB_BAND + 2.5 + CBAR_H + 4.0 + ROW_GAP
PAGE_H  = MARGIN_T + 2 * ROW_H
print(f"  Panels {PANEL_W:.1f} x {PANEL_H:.1f} mm | page {PAGE_W:.0f} x "
      f"{PAGE_H:.1f} mm")

# ============================================================
# 4. Layout
# ============================================================
LAYOUT_NAME = "Figure6_NDVI_NDBI_Change"
mgr = project.layoutManager()
for old in mgr.layouts():
    if old.name() == LAYOUT_NAME:
        mgr.removeLayout(old)

layout = QgsPrintLayout(project)
layout.initializeDefaults()
layout.setName(LAYOUT_NAME)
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


def add_map(layer, extent, x, y):
    m = QgsLayoutItemMap(layout)
    m.attemptMove(P(x, y))
    m.attemptResize(S(PANEL_W, PANEL_H))
    m.setCrs(CRS4326)
    m.setLayers([layer])
    m.setExtent(extent)
    m.setBackgroundColor(QColor(255, 255, 255))
    m.setFrameEnabled(True)
    m.setFrameStrokeWidth(
        QgsLayoutMeasurement(0.2, QgsUnitTypes.LayoutMillimeters))
    layout.addLayoutItem(m)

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

    na = add_label("N\n\u25b2", x + PANEL_W - 6.0, y + 0.6, 5.2, 7.0,
                   size=FS_SMALL, bold=True, align=Qt.AlignHCenter)
    try:
        na.setVAlign(Qt.AlignTop)
    except Exception:
        pass
    return m


def add_colorbar(stops, lim, top, title):
    cbar_x = (PAGE_W - CBAR_W) / 2.0
    n_seg = 72
    seg_w = CBAR_W / n_seg
    for k in range(n_seg):
        rect = QgsLayoutItemShape(layout)
        rect.setShapeType(QgsLayoutItemShape.Rectangle)
        rect.setSymbol(QgsFillSymbol.createSimple({
            'color': lerp_color(stops, (k + 0.5) / n_seg).name(),
            'outline_style': 'no',
        }))
        rect.attemptMove(P(cbar_x + k * seg_w, top))
        rect.attemptResize(S(seg_w + 0.06, CBAR_H))
        layout.addLayoutItem(rect)

    frame = QgsLayoutItemShape(layout)
    frame.setShapeType(QgsLayoutItemShape.Rectangle)
    frame.setSymbol(QgsFillSymbol.createSimple({
        'color': '0,0,0,0', 'outline_color': '#333333', 'outline_width': '0.15'}))
    frame.attemptMove(P(cbar_x, top))
    frame.attemptResize(S(CBAR_W, CBAR_H))
    layout.addLayoutItem(frame)

    for v in (-lim, -lim / 2, 0.0, lim / 2, lim):
        t = (v + lim) / (2 * lim)
        if abs(v + lim) < 1e-9:
            txt = f"\u2264 {v:+.2f}"
        elif abs(v - lim) < 1e-9:
            txt = f"\u2265 {v:+.2f}"
        elif abs(v) < 1e-9:
            txt = "0"
        else:
            txt = f"{v:+.3f}".rstrip("0").rstrip(".")
        add_label(txt, cbar_x + t * CBAR_W - 6.0, top + CBAR_H + 0.4, 12.0, 3.4,
                  size=FS_TINY, backing=False, align=Qt.AlignHCenter)

    add_label(title, cbar_x - 25.0, top - 4.6, CBAR_W + 50.0, 4.0,
              size=FS_SMALL, bold=True, backing=False, align=Qt.AlignHCenter)


TAGS = {"NDVI": "abc", "NDBI": "def"}
TITLES = {"NDVI": "NDVI change (2024 \u2212 2013\u20132016 baseline)",
          "NDBI": "NDBI change (2024 \u2212 2013\u20132016 baseline)"}

for r, var in enumerate(VARS):
    row_top = MARGIN_T + r * ROW_H
    panel_y = row_top + TITLE_BAND
    for i, city in enumerate(CITIES):
        x = MARGIN_L + i * (PANEL_W + PANEL_GAP)
        add_label(f"({TAGS[var][i]}) {city}", x, row_top, PANEL_W,
                  TITLE_BAND - 0.8, size=FS_TITLE, bold=True, backing=False,
                  align=Qt.AlignHCenter)
        add_map(layers[(var, city)], extents[city], x, panel_y)
    add_colorbar(STOPS[var], LIM[var],
                 panel_y + PANEL_H + XLAB_BAND + 2.5, TITLES[var])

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
    print(f"\nSUCCESS -> {OUT_PNG}")
    print(f"  {PAGE_W:.0f} x {PAGE_H:.0f} mm @ {DPI} dpi "
          f"({os.path.getsize(OUT_PNG) / 1024:.0f} KB)")
else:
    print(f"\nEXPORT FAILED (code {res}) -> {OUT_PNG}")
