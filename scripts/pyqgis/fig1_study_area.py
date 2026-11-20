# ==========================================================================
# fig1_study_area.py
# Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
# --------------------------------------------------------------------------
# Purpose : Figure 1: (a) location of the corridor in Andhra Pradesh and
#           India; (b-d) ESA WorldCover v200 land cover in each region, at
#           one common map scale.
# Input   : Fig1_LULC_<City>.tif and Fig1_ROI_Boundaries.shp (from
#           scripts/gee/07_figure_exports/07a); national and state
#           boundary shapefiles (not included; see README).
# Output  : Fig1_LULC_Composite.png (300 dpi) and .pdf
# Used in : Figure 1
# Run     : QGIS 3.40 Python console (Plugins > Python Console > Show Editor >
#           open this file > Run). Set the data folder in the CONFIG block.
# ==========================================================================

import os
from pathlib import Path

from qgis.core import (
    QgsProject,
    QgsLayout,
    QgsPrintLayout,
    QgsLayoutSize,
    QgsLayoutPoint,
    QgsLayoutItemMap,
    QgsLayoutItemMapGrid,
    QgsLayoutItemLabel,
    QgsLayoutItemLegend,
    QgsLegendStyle,
    QgsLayoutItemScaleBar,
    QgsLayoutItemShape,
    QgsLayoutItemPolyline,
    QgsLineSymbol,
    QgsLayoutExporter,
    QgsLayoutMeasurement,
    QgsRasterLayer,
    QgsVectorLayer,
    QgsPalettedRasterRenderer,
    QgsRectangle,
    QgsCoordinateReferenceSystem,
    QgsFillSymbol,
    QgsTextFormat,
    QgsUnitTypes,
    QgsCategorizedSymbolRenderer,
    QgsRendererCategory,
    QgsLayerTreeLayer,
    QgsLegendRenderer,
    QgsMapLayerLegendUtils,
)
from qgis.PyQt.QtCore import Qt, QRectF, QSizeF, QPointF
from qgis.PyQt.QtGui import QColor, QFont, QPolygonF

# ═══════════════════════════════════════════════════════════════════
# USER CONFIGURATION — UPDATE THESE THREE PATHS
# ═══════════════════════════════════════════════════════════════════

# Folder where GEE exports are stored (Fig1_LULC_*.tif etc.)
BASE_DIR = os.path.join(os.path.expanduser("~"), "SUHI_outputs")

# Official-boundary shapefiles (Survey-of-India-compliant, e.g. DataMeet)
COUNTRIES_SHP = os.path.join(BASE_DIR, "IndiaBoundary.shp")
STATES_SHP    = os.path.join(BASE_DIR, "StateBoundary.shp")

# ═══════════════════════════════════════════════════════════════════
# END USER CONFIGURATION
# ═══════════════════════════════════════════════════════════════════

# Derived paths
LULC_PATHS = {
    "Tirupati": os.path.join(BASE_DIR, "Fig1_LULC_Tirupati.tif"),
    "Chittoor": os.path.join(BASE_DIR, "Fig1_LULC_Chittoor.tif"),
    "Puttur":   os.path.join(BASE_DIR, "Fig1_LULC_Puttur.tif"),
}
ROI_SHP = os.path.join(BASE_DIR, "Fig1_ROI_Boundaries.shp")
OUTPUT_PNG = os.path.join(BASE_DIR, "Fig1_LULC_Composite.png")
OUTPUT_PDF = os.path.join(BASE_DIR, "Fig1_LULC_Composite.pdf")

DPI = 300

# ESA WorldCover v200 class table
# (code, label, hex colour)
WC_CLASSES = [
    (10,  "Tree cover",          "#006400"),
    (20,  "Shrubland",           "#ffbb22"),
    (30,  "Grassland",           "#ffff4c"),
    (40,  "Cropland",            "#f096ff"),
    (50,  "Built-up",            "#fa0000"),
    (60,  "Bare / sparse veg.",  "#b4b4b4"),
    (80,  "Permanent water",     "#0064c8"),
]
# Classes 70 (Snow/ice), 90 (Wetland), 95 (Mangroves), 100 (Moss/lichen)
# are absent or negligible in the study area — kept out of legend for clarity.
# Add them back here if any pixels show up.

# ROI extents (WGS84, matching GEE script)
EXTENTS = {
    "Tirupati": QgsRectangle(79.37, 13.58, 79.47, 13.67),
    "Chittoor": QgsRectangle(79.05, 13.17, 79.15, 13.26),
    "Puttur":   QgsRectangle(79.50, 13.40, 79.59, 13.49),
}

# Locator extents
AP_EXTENT    = QgsRectangle(76.5, 12.5, 84.8, 19.5)
INDIA_EXTENT = QgsRectangle(67.0, 6.0, 98.0, 37.5)

def build_uniform_extent(extents_dict, aspect_wh, pad_fraction=0.08):
    """Return {city: QgsRectangle} where every rectangle has IDENTICAL
    width and height (so every panel renders at the same map scale),
    centered on each city's original ROI centroid.

    Uses the largest span needed across all cities (plus a small pad)
    so no ROI boundary gets clipped, and applies aspect_wh (width/height
    ratio of the panel frame) so the extent fills the frame without
    QGIS silently re-expanding it asymmetrically per-panel — which is
    what caused Puttur to render at a different effective scale than
    Tirupati/Chittoor.
    """
    # Find the largest width/height actually needed among the ROIs
    max_w = max(r.width() for r in extents_dict.values())
    max_h = max(r.height() for r in extents_dict.values())

    # Fit to panel aspect ratio: whichever dimension is the limiting
    # factor gets padded up so width/height == aspect_wh
    if (max_w / max_h) < aspect_wh:
        max_w = max_h * aspect_wh
    else:
        max_h = max_w / aspect_wh

    # Uniform padding so ROI boundary box isn't flush with panel edge
    half_w = (max_w * (1 + pad_fraction)) / 2.0
    half_h = (max_h * (1 + pad_fraction)) / 2.0

    uniform = {}
    for city, rect in extents_dict.items():
        cx = (rect.xMinimum() + rect.xMaximum()) / 2.0
        cy = (rect.yMinimum() + rect.yMaximum()) / 2.0
        uniform[city] = QgsRectangle(
            cx - half_w, cy - half_h, cx + half_w, cy + half_h
        )
    return uniform

# Page layout (mm) — single-column journal figure ~190 mm wide
PAGE_W = 190
PAGE_H = 250

CRS_WGS84 = QgsCoordinateReferenceSystem("EPSG:4326")


# ── Helper functions ───────────────────────────────────────────────

def load_raster(path, name):
    """Load a raster layer, add to project, return it or None."""
    if not os.path.isfile(path):
        print(f"  WARNING: File not found — {path}")
        return None
    lyr = QgsRasterLayer(path, name)
    if not lyr.isValid():
        print(f"  ERROR: Invalid layer — {path}")
        return None
    QgsProject.instance().addMapLayer(lyr, False)
    return lyr


def load_vector(path, name):
    """Load a vector layer, add to project, return it or None."""
    if not os.path.isfile(path):
        print(f"  WARNING: File not found — {path}")
        return None
    lyr = QgsVectorLayer(path, name, "ogr")
    if not lyr.isValid():
        print(f"  ERROR: Invalid layer — {path}")
        return None
    QgsProject.instance().addMapLayer(lyr, False)
    return lyr


def apply_wc_palette(layer):
    """Apply ESA WorldCover standard colour palette."""
    classes = []
    for code, label, hexcol in WC_CLASSES:
        classes.append(
            QgsPalettedRasterRenderer.Class(code, QColor(hexcol), label)
        )
    renderer = QgsPalettedRasterRenderer(layer.dataProvider(), 1, classes)
    layer.setRenderer(renderer)
    layer.triggerRepaint()


def style_roi(layer):
    """ROI boundary: transparent fill, black outline 0.4 mm."""
    sym = QgsFillSymbol.createSimple({
        "color": "0,0,0,0",
        "outline_color": "0,0,0,255",
        "outline_width": "0.4",
        "outline_style": "solid",
    })
    layer.renderer().setSymbol(sym)
    layer.triggerRepaint()


def make_states_layer(path):
    """Load states, restrict to India only (skipped automatically if
    the source — e.g. a DataMeet/Survey-of-India file — is already
    India-only), style: light fill, Andhra Pradesh highlighted green,
    all other Indian states grey."""
    lyr = load_vector(path, "States")
    if lyr is None:
        return None

    field_names = [f.name() for f in lyr.fields()]
    raw_count = lyr.featureCount()

    # Restrict to India only — only relevant for a WORLD states/provinces
    # source (e.g. Natural Earth). A national-boundary-specific source
    # (e.g. DataMeet's India states file) is already India-only and a
    # low feature count (India has 28 states + 8 UTs = ~36) is a good
    # signal of that, so skip filtering rather than warn unnecessarily.
    country_field = None
    for candidate in ["admin", "ADMIN", "admin0name", "iso_a2",
                       "sov_a3", "adm0_a3", "COUNTRY", "country"]:
        if candidate in field_names:
            country_field = candidate
            break

    if country_field:
        if country_field == "iso_a2":
            subset = f'"{country_field}" = \'IN\''
        elif country_field in ("sov_a3", "adm0_a3"):
            subset = f'"{country_field}" = \'IND\''
        else:
            subset = f'"{country_field}" = \'India\''
        lyr.setSubsetString(subset)
        if lyr.featureCount() == 0:
            print(f"  WARNING: India filter on states ('{subset}') "
                  f"matched 0 features — check field values; "
                  f"falling back to unfiltered layer")
            lyr.setSubsetString("")
        else:
            print(f"  (states filtered to India: {lyr.featureCount()} features)")
    elif raw_count <= 60:
        print(f"  (no country field found, but only {raw_count} "
              f"features present — assuming this is already an "
              f"India-only source, e.g. DataMeet; no filter applied)")
    else:
        print(f"  WARNING: No country field found and {raw_count} "
              f"features present — this may be a world dataset that "
              f"needs filtering to India; check field names manually")

    # Field name for state name. Covers Natural Earth ('name', 'admin')
    # and DataMeet / common Indian GIS sources ('ST_NM', 'NAME_1',
    # 'st_nm', 'STATE', 'statename').
    field = None
    for candidate in ["name", "NAME", "admin", "name_en",
                       "ST_NM", "st_nm", "NAME_1", "name_1",
                       "STATE", "state", "statename", "STATENAME"]:
        if candidate in field_names:
            field = candidate
            break
    if field is None:
        print(f"  WARNING: Cannot find a state-name field in states "
              f"shapefile. Available fields: {field_names}")
        return lyr

    # Build categories
    default_sym = QgsFillSymbol.createSimple({
        "color": "230,230,230,255",
        "outline_color": "180,180,180,255",
        "outline_width": "0.15",
    })
    ap_sym = QgsFillSymbol.createSimple({
        "color": "200,220,200,255",
        "outline_color": "100,100,100,255",
        "outline_width": "0.3",
    })

    cats = [
        QgsRendererCategory("Andhra Pradesh", ap_sym, "Andhra Pradesh"),
    ]
    renderer = QgsCategorizedSymbolRenderer(field, cats)
    renderer.addCategory(QgsRendererCategory("", default_sym, "Other"))
    lyr.setRenderer(renderer)
    lyr.triggerRepaint()
    return lyr


def make_countries_layer(path):
    """Load the national boundary layer, restrict to India only if it's
    a world dataset (outline reference — the states layer is drawn on
    top). A dedicated India-boundary source (e.g. DataMeet's Country/
    file, typically 1 feature) is used as-is."""
    lyr = load_vector(path, "Countries")
    if lyr is None:
        return None

    field_names = [f.name() for f in lyr.fields()]
    raw_count = lyr.featureCount()

    country_field = None
    for candidate in ["ADMIN", "admin", "NAME", "name", "SOVEREIGNT",
                       "sovereignt", "COUNTRY", "country", "Country"]:
        if candidate in field_names:
            country_field = candidate
            break

    if country_field:
        subset = f'"{country_field}" = \'India\''
        lyr.setSubsetString(subset)
        if lyr.featureCount() == 0:
            print(f"  WARNING: India filter on countries ('{subset}') "
                  f"matched 0 features — check field values; "
                  f"falling back to unfiltered layer")
            lyr.setSubsetString("")
        else:
            print(f"  (countries filtered to India: {lyr.featureCount()} feature(s))")
    elif raw_count <= 5:
        print(f"  ({raw_count} feature(s), no name field — assuming "
              f"this is already an India-only boundary source, e.g. "
              f"DataMeet; using as-is)")
    else:
        print(f"  WARNING: No name field found and {raw_count} "
              f"features present — this may be a world dataset that "
              f"needs filtering to India; check field names manually")

    sym = QgsFillSymbol.createSimple({
        "color": "0,0,0,0",
        "outline_color": "80,80,80,255",
        "outline_width": "0.3",
    })
    lyr.renderer().setSymbol(sym)
    lyr.triggerRepaint()
    return lyr


def make_text_format(family="Arial", size=7, bold=False):
    """Create a QgsTextFormat."""
    fmt = QgsTextFormat()
    font = QFont(family, size)
    if bold:
        font.setBold(True)
    fmt.setFont(font)
    fmt.setSize(size)
    fmt.setSizeUnit(QgsUnitTypes.RenderPoints)
    return fmt


def add_grid(map_item, interval_x, interval_y, precision, font_size=5):
    """Add a coordinate grid (graticule) to a map item."""
    grid = QgsLayoutItemMapGrid("grid", map_item)
    grid.setEnabled(True)
    grid.setCrs(CRS_WGS84)
    grid.setIntervalX(interval_x)
    grid.setIntervalY(interval_y)
    grid.setAnnotationEnabled(True)
    grid.setAnnotationPrecision(precision)
    grid.setAnnotationDisplay(
        QgsLayoutItemMapGrid.ShowAll,
        QgsLayoutItemMapGrid.Left
    )
    grid.setAnnotationDisplay(
        QgsLayoutItemMapGrid.ShowAll,
        QgsLayoutItemMapGrid.Bottom
    )
    grid.setAnnotationDisplay(
        QgsLayoutItemMapGrid.HideAll,
        QgsLayoutItemMapGrid.Right
    )
    grid.setAnnotationDisplay(
        QgsLayoutItemMapGrid.HideAll,
        QgsLayoutItemMapGrid.Top
    )
    grid.setAnnotationTextFormat(make_text_format(size=font_size))
    # Thin grey grid lines
    grid.setStyle(QgsLayoutItemMapGrid.FrameAnnotationsOnly)
    map_item.grids().addGrid(grid)


def add_scalebar(layout, linked_map, x, y, units_per_seg=1, n_seg=2,
                 height=1.5, font_size=5):
    """Add a scale bar with a semi-opaque white backing box so it
    stays legible over busy raster content underneath."""
    sb = QgsLayoutItemScaleBar(layout)
    sb.setLinkedMap(linked_map)
    sb.setStyle("Single Box")
    sb.setUnits(QgsUnitTypes.DistanceKilometers)
    sb.setNumberOfSegments(n_seg)
    sb.setUnitsPerSegment(units_per_seg)
    sb.setHeight(height)
    sb.setTextFormat(make_text_format(size=font_size))
    sb.setBackgroundEnabled(True)
    sb.setBackgroundColor(QColor(255, 255, 255, 210))
    sb.attemptMove(QgsLayoutPoint(x, y, QgsUnitTypes.LayoutMillimeters))
    layout.addLayoutItem(sb)
    return sb


def add_label(layout, text, x, y, w, h, fmt=None, on_map=False):
    """Add a text label. If on_map=True, add a semi-opaque white
    backing box so the label doesn't visually blend into map content
    underneath (panel letters, titles, north arrow)."""
    lbl = QgsLayoutItemLabel(layout)
    lbl.setText(text)
    if fmt:
        lbl.setTextFormat(fmt)
    if on_map:
        lbl.setBackgroundEnabled(True)
        lbl.setBackgroundColor(QColor(255, 255, 255, 210))
    lbl.attemptMove(QgsLayoutPoint(x, y, QgsUnitTypes.LayoutMillimeters))
    lbl.attemptResize(QgsLayoutSize(w, h, QgsUnitTypes.LayoutMillimeters))
    layout.addLayoutItem(lbl)
    return lbl


def add_north_arrow(layout, x, y):
    """Simple north-arrow label (N + arrow) with a white backing box."""
    lbl = add_label(
        layout, "N\n↑", x, y, 7, 9,
        fmt=make_text_format(size=7, bold=True),
        on_map=True
    )
    lbl.setHAlign(Qt.AlignHCenter)
    return lbl


# ── Main layout builder ───────────────────────────────────────────

def build_figure_1():
    project = QgsProject.instance()

    print("Loading layers...")

    # LULC rasters
    lulc = {}
    for city, fpath in LULC_PATHS.items():
        lyr = load_raster(fpath, f"LULC_{city}")
        if lyr:
            apply_wc_palette(lyr)
            lulc[city] = lyr
            print(f"  OK {city} LULC loaded")

    # ROI boundaries
    roi = load_vector(ROI_SHP, "ROI_Boundaries")
    if roi:
        style_roi(roi)
        print("  OK ROI boundaries loaded")

    # Admin layers
    countries = make_countries_layer(COUNTRIES_SHP)
    if countries:
        print("  OK Countries loaded")
    states = make_states_layer(STATES_SHP)
    if states:
        print("  OK States loaded")

    # ── Create print layout ────────────────────────────────────────
    manager = project.layoutManager()

    # Remove previous layout with same name if it exists
    existing = manager.layoutByName("Figure_1_LULC")
    if existing:
        manager.removeLayout(existing)

    layout = QgsPrintLayout(project)
    layout.initializeDefaults()
    layout.setName("Figure_1_LULC")

    page = layout.pageCollection().page(0)
    page.setPageSize(QgsLayoutSize(PAGE_W, PAGE_H, QgsUnitTypes.LayoutMillimeters))

    # ── Geometry (mm) ──────────────────────────────────────────────
    mx = 5        # horizontal margin
    mt = 8        # top margin
    gap = 4       # gap between LULC panels

    # Row 1: Locator (a)
    loc_w = PAGE_W - 2 * mx
    loc_h = 80

    # Row 2: LULC panels (b, c, d)
    panels_y = mt + loc_h + 12
    pw = (PAGE_W - 2 * mx - 2 * gap) / 3.0
    ph = 70

    # Row 3: Shared legend
    legend_y = panels_y + ph + 8

    # ── (a) Locator: India (left) → leader lines → AP + corridor (right) ──
    # Matches the standard "zoom-in" cartographic locator style: a small
    # India overview with the state of interest marked, connected by two
    # diagonal leader lines to a zoomed panel showing the state boundary,
    # the study corridor, and corner lat/long coordinates.
    print("Building locator panel (a)...")

    india_w = 55
    leader_gap = 12
    zoom_x = mx + india_w + leader_gap
    zoom_w = loc_w - india_w - leader_gap

    # ── India overview map (left) ──────────────────────────────────
    map_india = QgsLayoutItemMap(layout)
    map_india.attemptMove(QgsLayoutPoint(mx, mt, QgsUnitTypes.LayoutMillimeters))
    map_india.attemptResize(QgsLayoutSize(india_w, loc_h, QgsUnitTypes.LayoutMillimeters))
    map_india.setCrs(CRS_WGS84)
    map_india.setExtent(INDIA_EXTENT)
    map_india.setBackgroundColor(QColor(255, 255, 255, 255))
    map_india.setFrameEnabled(True)

    india_layers = []
    if states:
        india_layers.append(states)
    if countries:
        india_layers.append(countries)
    map_india.setLayers(india_layers)
    layout.addLayoutItem(map_india)

    add_label(layout, "India", mx + 2, mt + 2, 20, 5,
              fmt=make_text_format(size=7, bold=True), on_map=True)

    # ── Zoomed AP + corridor map (right) ───────────────────────────
    map_zoom = QgsLayoutItemMap(layout)
    map_zoom.attemptMove(QgsLayoutPoint(zoom_x, mt, QgsUnitTypes.LayoutMillimeters))
    map_zoom.attemptResize(QgsLayoutSize(zoom_w, loc_h, QgsUnitTypes.LayoutMillimeters))
    map_zoom.setCrs(CRS_WGS84)
    map_zoom.setExtent(AP_EXTENT)
    map_zoom.setBackgroundColor(QColor(255, 255, 255, 255))
    map_zoom.setFrameEnabled(True)

    zoom_layers = []
    if roi:
        zoom_layers.append(roi)
    if states:
        zoom_layers.append(states)
    if countries:
        zoom_layers.append(countries)
    map_zoom.setLayers(zoom_layers)
    layout.addLayoutItem(map_zoom)

    # Corner coordinate labels (DMS), matching the reference figure style
    ap_rect = AP_EXTENT

    def to_dms(decimal_deg):
        deg = int(abs(decimal_deg))
        minutes_full = (abs(decimal_deg) - deg) * 60
        minutes = int(minutes_full)
        seconds = (minutes_full - minutes) * 60
        return f"{deg}°{minutes}'{seconds:.3f}\""

    top_lat_dms = to_dms(ap_rect.yMaximum())
    bottom_lat_dms = to_dms(ap_rect.yMinimum())
    left_lon_dms = to_dms(ap_rect.xMinimum())
    right_lon_dms = to_dms(ap_rect.xMaximum())

    # Top-right corner: latitude label (above) + longitude label (right side, rotated feel via two lines)
    add_label(layout, f"{top_lat_dms} N",
              zoom_x + zoom_w - 38, mt - 4, 40, 4,
              fmt=make_text_format(size=6, bold=False))
    add_label(layout, f"{right_lon_dms} E",
              zoom_x + zoom_w + 1, mt + loc_h / 2 - 10, 5, 20,
              fmt=make_text_format(size=6, bold=False))

    # Bottom-left corner coordinates
    add_label(layout, f"{bottom_lat_dms} N",
              zoom_x - 2, mt + loc_h + 1, 40, 4,
              fmt=make_text_format(size=6, bold=False))
    add_label(layout, f"{left_lon_dms} E",
              zoom_x - 2, mt + loc_h / 2 - 10, 5, 20,
              fmt=make_text_format(size=6, bold=False))

    # North arrow (top-right of zoomed panel)
    add_north_arrow(layout, zoom_x + zoom_w - 10, mt + 2)

    # Scale bar (bottom of zoomed panel)
    add_scalebar(layout, map_zoom,
                 x=zoom_x + zoom_w - 45, y=mt + loc_h - 9,
                 units_per_seg=25, n_seg=2, height=1.8, font_size=6)

    # "Andhra Pradesh" + "Study Corridor" labels inside zoomed panel
    add_label(layout, "Andhra Pradesh",
              zoom_x + 3, mt + 3, 40, 5,
              fmt=make_text_format(size=7, bold=True), on_map=True)
    corridor_cx = (EXTENTS["Tirupati"].xMinimum() + EXTENTS["Puttur"].xMaximum()) / 2
    add_label(layout, "Study\nCorridor",
              zoom_x + zoom_w * 0.42, mt + loc_h * 0.55, 22, 10,
              fmt=make_text_format(size=6, bold=False), on_map=True)

    # ── Leader lines: India overview → zoomed panel ────────────────
    # Two diagonal lines from the AP location inside the India map to
    # the top-left and bottom-left corners of the zoomed panel, in the
    # style of the reference figure.
    # Marker point on India map = AP centroid, projected to layout mm
    # using the India map's extent/size (linear approx is adequate for
    # a small-scale overview locator).
    def geo_to_layout_xy(lon, lat, geo_extent, item_x, item_y, item_w, item_h):
        fx = (lon - geo_extent.xMinimum()) / geo_extent.width()
        fy = 1 - (lat - geo_extent.yMinimum()) / geo_extent.height()
        return item_x + fx * item_w, item_y + fy * item_h

    ap_cx = (ap_rect.xMinimum() + ap_rect.xMaximum()) / 2
    ap_cy = (ap_rect.yMinimum() + ap_rect.yMaximum()) / 2
    marker_x, marker_y = geo_to_layout_xy(
        ap_cx, ap_cy, INDIA_EXTENT, mx, mt, india_w, loc_h
    )

    leader1 = QgsLayoutItemPolyline(
        QPolygonF([
            QPointF(marker_x, marker_y),
            QPointF(zoom_x, mt),
        ]),
        layout
    )
    leader2 = QgsLayoutItemPolyline(
        QPolygonF([
            QPointF(marker_x, marker_y),
            QPointF(zoom_x, mt + loc_h),
        ]),
        layout
    )
    leader_sym = QgsLineSymbol.createSimple({
        "line_color": "80,80,80,255",
        "line_width": "0.2",
        "line_style": "solid",
    })
    leader1.setSymbol(leader_sym)
    leader2.setSymbol(leader_sym)
    layout.addLayoutItem(leader1)
    layout.addLayoutItem(leader2)

    # Small marker dot on the India map at the AP location
    marker = QgsLayoutItemShape(layout)
    marker.setShapeType(QgsLayoutItemShape.Ellipse)
    msize = 2.2
    marker.attemptMove(QgsLayoutPoint(marker_x - msize / 2, marker_y - msize / 2,
                                       QgsUnitTypes.LayoutMillimeters))
    marker.attemptResize(QgsLayoutSize(msize, msize, QgsUnitTypes.LayoutMillimeters))
    marker_sym = QgsFillSymbol.createSimple({
        "color": "230,80,20,255",
        "outline_color": "0,0,0,255",
        "outline_width": "0.2",
    })
    marker.setSymbol(marker_sym)
    layout.addLayoutItem(marker)

    # Label "(a)"
    add_label(layout, "(a)", mx + 2, mt + loc_h - 6, 12, 5,
              fmt=make_text_format(size=9, bold=True), on_map=True)

    # ── (b–d) LULC panels ─────────────────────────────────────────
    city_order = ["Tirupati", "Chittoor", "Puttur"]
    panel_labels = ["(b)", "(c)", "(d)"]

    # Build identical-scale extents for all three panels so ROI size
    # on the page reflects the actual ROI size, not an artifact of
    # QGIS re-expanding each extent differently to fit the frame
    # aspect ratio (this was why Puttur rendered smaller than the
    # other two — its bbox has a slightly different w:h ratio).
    panel_extents = build_uniform_extent(EXTENTS, aspect_wh=pw / ph)
    for city, rect in panel_extents.items():
        print(f"  {city} display extent: {rect.width():.4f}° x "
              f"{rect.height():.4f}° (uniform across all 3 panels)")

    for i, city in enumerate(city_order):
        print(f"Building panel {panel_labels[i]} — {city}...")
        px = mx + i * (pw + gap)

        map_item = QgsLayoutItemMap(layout)
        map_item.attemptMove(QgsLayoutPoint(px, panels_y, QgsUnitTypes.LayoutMillimeters))
        map_item.attemptResize(QgsLayoutSize(pw, ph, QgsUnitTypes.LayoutMillimeters))
        map_item.setCrs(CRS_WGS84)
        map_item.setExtent(panel_extents[city])
        map_item.setFrameEnabled(True)

        p_layers = []
        if roi:
            p_layers.append(roi)
        if city in lulc:
            p_layers.append(lulc[city])
        map_item.setLayers(p_layers)
        layout.addLayoutItem(map_item)

        # Panel graticule
        add_grid(map_item, 0.03, 0.03, 2, font_size=5)

        # Panel scale bar (bottom-right)
        add_scalebar(layout, map_item,
                     x=px + pw - 22, y=panels_y + ph - 7,
                     units_per_seg=1, n_seg=2, height=1.5, font_size=5)

        # North arrow (top-right)
        add_north_arrow(layout, px + pw - 7, panels_y + 1)

        # Panel label: "(b) Tirupati" etc.
        add_label(layout, f"{panel_labels[i]} {city}",
                  px + 1, panels_y + 1, pw - 8, 5,
                  fmt=make_text_format(size=7, bold=True), on_map=True)

    # ── Shared legend ──────────────────────────────────────────────
    print("Building shared legend...")
    # Pick any loaded LULC layer as legend source
    ref_city = next((c for c in city_order if c in lulc), None)
    if ref_city:
        legend = QgsLayoutItemLegend(layout)
        legend.setAutoUpdateModel(False)

        # Clear default entries, add only the LULC layer
        model = legend.model()
        root = model.rootGroup()
        root.clear()
        tree_layer = root.addLayer(lulc[ref_city])

        legend.setTitle("")
        legend.setSymbolHeight(3.0)
        legend.setSymbolWidth(5.0)
        legend.setColumnCount(4)

        legend_fmt = make_text_format(size=6)
        try:
            # QGIS >= 3.16: per-component text format
            legend.rstyle(QgsLegendStyle.SymbolLabel).setTextFormat(legend_fmt)
            legend.rstyle(QgsLegendStyle.Subgroup).setTextFormat(legend_fmt)
            legend.rstyle(QgsLegendStyle.Group).setTextFormat(legend_fmt)
        except Exception as e:
            print(f"  (legend font styling skipped: {e})")

        legend.setFrameEnabled(False)
        legend.attemptMove(QgsLayoutPoint(mx, legend_y, QgsUnitTypes.LayoutMillimeters))
        legend.attemptResize(QgsLayoutSize(PAGE_W - 2 * mx, 18, QgsUnitTypes.LayoutMillimeters))
        layout.addLayoutItem(legend)

    # ── Add to layout manager ──────────────────────────────────────
    manager.addLayout(layout)
    print("Layout 'Figure_1_LULC' added to Layout Manager.")

    # ── Export ─────────────────────────────────────────────────────
    print(f"Exporting PNG at {DPI} DPI...")
    exporter = QgsLayoutExporter(layout)

    img_settings = QgsLayoutExporter.ImageExportSettings()
    img_settings.dpi = DPI
    img_settings.cropToContents = False
    res = exporter.exportToImage(OUTPUT_PNG, img_settings)
    if res == QgsLayoutExporter.Success:
        print(f"  OK PNG: {OUTPUT_PNG}")
    else:
        print(f"  X PNG export failed (code {res})")

    print("Exporting PDF...")
    pdf_settings = QgsLayoutExporter.PdfExportSettings()
    pdf_settings.dpi = DPI
    res2 = exporter.exportToPdf(OUTPUT_PDF, pdf_settings)
    if res2 == QgsLayoutExporter.Success:
        print(f"  OK PDF: {OUTPUT_PDF}")
    else:
        print(f"  X PDF export failed (code {res2})")

    print("\n══════════════════════════════════════════════════")
    print("Done. Open Layout Manager → 'Figure_1_LULC' to")
    print("fine-tune positions before final export.")
    print("══════════════════════════════════════════════════")
    return layout


# ── Run ────────────────────────────────────────────────────────────
build_figure_1()
