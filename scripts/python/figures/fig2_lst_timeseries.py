# ==========================================================================
# fig2_lst_timeseries.py
# Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
# --------------------------------------------------------------------------
# Purpose : Figure 2: annual mean LST 2000-2024 per region with the
#           sensor-era boundary, and the Landsat 7/8 overlap pairs.
# Input   : SUHI_Master_24yr_2000_2024_MNDWI_SCALED.csv (209,771 rows)
# Output  : Fig2_LST_TimeSeries.png
# Used in : Figure 2
# Run     : Google Colab; reads and writes Google Drive MyDrive/SUHI_outputs.
# ==========================================================================

from google.colab import drive
drive.mount('/content/drive', force_remount=True)

# ── install Arial-compatible font (Liberation Sans, metric-identical to Arial) ─
import subprocess, matplotlib.font_manager as fm
subprocess.run(['apt-get', 'install', '-y', 'fonts-liberation'],
               capture_output=True)
for fp in fm.findSystemFonts():
    if 'LiberationSans' in fp:
        fm.fontManager.addfont(fp)


import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator
import os
import sys
import glob

# ── I/O paths ────────────────────────────────────────────────────────────────
FOLDER  = '/content/drive/MyDrive/SUHI_outputs'
PNG_OUT = os.path.join(FOLDER, 'Fig2_LST_TimeSeries.png')

# ── design constants (Wong palette — CVD-safe, Elsevier-compatible) ──────────
COLORS = {
    'Tirupati': '#D55E00',   # vermillion
    'Chittoor': '#009E73',   # bluish-green
    'Puttur':   '#0072B2',   # blue
}
CITIES      = ['Tirupati', 'Chittoor', 'Puttur']
ERA1_END    = 2012   # last L5/L7 year
ERA2_START  = 2013   # first L8/L9 year
SENSOR_X    = 2012.5 # boundary midpoint for vline

FONT        = 'Liberation Sans'   # Arial-metric font (installed above)
FS          = 7.5    # base font size (≥7 pt, Elsevier minimum)
FS_ANNOT    = 6.5    # annotations / inset labels
LW_LINE     = 1.0    # city line width
LW_AXIS     = 0.6
MS          = 18     # marker size (scatter s=)


# ══ Master-table loader and Table 3 check ══
# Uses the integer 'year' column; system:index holds GEE feature IDs, not dates.
# The master table (209,771 rows) is averaged to 74 annual means
# (Chittoor 25, Puttur 25, Tirupati 24). Kendall tau and Sen's slope are
# recomputed and the script stops unless they match Table 3.

MASTER_CSV    = None
EXPECTED_ROWS = 209771      # scaled master (the raw-DN one has 209,807)
EXPECTED_N    = {'Chittoor': 25, 'Puttur': 25, 'Tirupati': 24}
REQ_COLS      = {'city', 'year', 'sensorGen', 'LST', 'NDVI', 'NDBI'}

# Table 3 values for the check
TABLE3_REF = {
    ('LST',  'Tirupati'): (-0.225, -0.141757),
    ('LST',  'Chittoor'): (-0.333, -0.228254),
    ('LST',  'Puttur'):   (-0.367, -0.261589),
    ('NDVI', 'Tirupati'): (+0.319, +0.004500),
    ('NDVI', 'Chittoor'): (+0.387, +0.005885),
    ('NDVI', 'Puttur'):   (+0.540, +0.005876),
    ('NDBI', 'Tirupati'): (-0.384, -0.003280),
    ('NDBI', 'Chittoor'): (-0.280, -0.002604),
    ('NDBI', 'Puttur'):   (-0.540, -0.004082),
}


class GateFailed(Exception):
    pass


def find_master_csv():
    if MASTER_CSV:
        return MASTER_CSV
    patterns = [os.path.join(FOLDER, '**', '*.csv'),
                '/content/drive/MyDrive/*.csv']
    seen, cands = set(), []
    for pat in patterns:
        for p in glob.glob(pat, recursive=True):
            if p in seen:
                continue
            seen.add(p)
            try:
                cols = set(pd.read_csv(p, nrows=0).columns)
            except Exception:
                continue
            if REQ_COLS.issubset(cols):
                cands.append((p, len(pd.read_csv(p, usecols=['city']))))
    print('Master-dataset candidates (data rows, path):')
    for p, n in cands:
        tag = '  <- scaled master' if n == EXPECTED_ROWS else ''
        print(f'   {n:>9,}  {p}{tag}')
    good = [p for p, n in cands if n == EXPECTED_ROWS]
    if len(good) == 1:
        return good[0]
    raise GateFailed(
        f'Expected exactly one CSV with {EXPECTED_ROWS:,} rows and columns '
        f'{sorted(REQ_COLS)}; found {len(good)}. Set MASTER_CSV to the '
        f'scaled master file used by 06_mann_kendall.')


def load_annual_means():
    """Load master CSV and compute annual city-means using existing 'year' column.

    Uses df['year'] directly (integer column 2000–2024).
    Does NOT parse system:index — that column contains GEE feature IDs,
    not Landsat scene dates.
    """
    path = find_master_csv()
    raw = pd.read_csv(path)
    print(f'\nUsing: {path}\n  rows = {len(raw):,} (expected {EXPECTED_ROWS:,})')

    # Verify year column is valid
    assert 'year' in raw.columns, "Missing 'year' column in master CSV"
    raw['year'] = raw['year'].astype(int)
    print(f'  year range: {raw["year"].min()}–{raw["year"].max()}')

    ann = (raw.groupby(['city', 'year'], as_index=False)
              [['LST', 'NDVI', 'NDBI']].mean()
              .sort_values(['city', 'year']).reset_index(drop=True))
    counts = ann.groupby('city').size().to_dict()
    print(f'  annual city-means per city: {counts} (expected {EXPECTED_N})')
    if counts != EXPECTED_N:
        raise GateFailed('Annual-mean counts differ from 06_mann_kendall (25/25/24).')
    if ((ann['city'] == 'Tirupati') & (ann['year'] == 2013)).any():
        raise GateFailed('Tirupati 2013 is present; 06_mann_kendall excludes it.')
    return ann


def table3_gate(ann, variables):
    """Recompute Mann-Kendall using pymannkendall (rank-based Sen slope).

    IMPORTANT: Must use pymannkendall.original_test(), NOT scipy.stats.kendalltau
    with calendar-year Sen slope — those give different slopes for Tirupati
    because of the 2013 gap (rank-based: -0.141757, calendar-year: -0.133259).
    Table 3 uses pymannkendall values.
    """
    try:
        import pymannkendall as mk
    except ImportError:
        subprocess.run([sys.executable, '-m', 'pip', 'install', '-q',
                        'pymannkendall'], check=True)
        import pymannkendall as mk
    print('\nTable 3 gate (tau and Sen slope recomputed from the master data):')
    print(f'   {"var":5s} {"city":9s} {"tau":>8s} {"T3 tau":>8s} '
          f'{"slope":>11s} {"T3 slope":>11s}  ok')
    bad = 0
    for var in variables:
        for city in ['Tirupati', 'Chittoor', 'Puttur']:
            s = ann[ann['city'] == city].sort_values('year')[var].values
            r = mk.original_test(s)
            t_ref, s_ref = TABLE3_REF[(var, city)]
            ok = (abs(r.Tau - t_ref) <= 0.0015 and
                  abs(r.slope - s_ref) <= max(1e-6, 0.005 * abs(s_ref)))
            bad += (not ok)
            print(f'   {var:5s} {city:9s} {r.Tau:+8.4f} {t_ref:+8.3f} '
                  f'{r.slope:+11.6f} {s_ref:+11.6f}  {"yes" if ok else "NO"}')
    if bad:
        raise GateFailed(f'{bad} series do not match Table 3 — figure NOT drawn.')
    print('   -> all series match Table 3. Plotting.\n')


# ── Load data and verify against Table 3 ──────────────────────────────────────
df = load_annual_means()
table3_gate(df, ['LST'])

# year-2000 check (manuscript §4.1: Tirupati 2000 ~11 °C above the corridor mean)
corridor_mean = df[df['year'] != 2000]['LST'].mean()
print('Year-2000 LST vs corridor mean of all other years '
      f'({corridor_mean:.2f} °C):')
for c in CITIES:
    v = df[(df['city'] == c) & (df['year'] == 2000)]['LST']
    if len(v):
        print(f'   {c:9s} {v.iloc[0]:6.2f} °C  ({v.iloc[0] - corridor_mean:+.2f})')


# ── global rcParams ───────────────────────────────────────────────────────────
plt.rcParams.update({
    'font.family':      FONT,
    'font.size':        FS,
    'axes.labelsize':   FS,
    'xtick.labelsize':  FS,
    'ytick.labelsize':  FS,
    'legend.fontsize':  FS,
    'axes.linewidth':   LW_AXIS,
    'xtick.major.width': LW_AXIS,
    'ytick.major.width': LW_AXIS,
    'xtick.minor.width': LW_AXIS * 0.7,
    'ytick.minor.width': LW_AXIS * 0.7,
    'xtick.direction':  'in',
    'ytick.direction':  'in',
    'xtick.top':        True,
    'ytick.right':      True,
    'pdf.fonttype':     42,   # editable text in PDF/Illustrator
    'ps.fonttype':      42,
})

# ── figure & axes ─────────────────────────────────────────────────────────────
# Two side-by-side panels: (a) main time series [wide], (b) L7/L8 overlap panel
mm = 1 / 25.4
fig, (ax, ax_ov) = plt.subplots(
    1, 2, figsize=(220 * mm, 120 * mm),
    gridspec_kw={'width_ratios': [3.4, 1], 'wspace': 0.32})
fig.subplots_adjust(left=0.075, right=0.97, top=0.93, bottom=0.15)

# ── era background shading ────────────────────────────────────────────────────
ax.axvspan(1999, SENSOR_X, color='#F0F0F0', zorder=0, label='_nolegend_')
ax.axvspan(SENSOR_X, 2025, color='#E8EEF4', zorder=0, label='_nolegend_')

# ── plot each city ────────────────────────────────────────────────────────────
for city in CITIES:
    c    = COLORS[city]
    cdf  = df[df['city'] == city].sort_values('year')
    era1 = cdf[cdf['year'] <= ERA1_END]
    era2 = cdf[cdf['year'] >= ERA2_START]

    # Connecting line (full series)
    ax.plot(cdf['year'], cdf['LST'],
            color=c, linewidth=LW_LINE, alpha=0.75, zorder=2)

    # L5/L7 markers — circles
    ax.scatter(era1['year'], era1['LST'],
               color=c, marker='o', s=MS, zorder=4,
               edgecolors='white', linewidths=0.4)

    # L8/L9 markers — squares
    ax.scatter(era2['year'], era2['LST'],
               color=c, marker='s', s=MS, zorder=4,
               edgecolors='white', linewidths=0.4)

# ── sensor boundary line ──────────────────────────────────────────────────────
ax.axvline(SENSOR_X, color='#333333', linewidth=0.8, linestyle='--', zorder=5)
ax.text(SENSOR_X + 0.2, 1.01,
        'L5/L7 → L8/L9 (2012–2013)',
        fontsize=FS_ANNOT, color='#333333', va='bottom', ha='left',
        style='italic', transform=ax.get_xaxis_transform())

# ── year-2000/2005 outlier annotations (manuscript §4.1) ─────────────────────
_c2000 = df[(df['city'] == 'Chittoor') & (df['year'] == 2000)]['LST'].iloc[0]
ax.annotate(
    '2000 (all three cities):\nanomalously hot composite;\ncloud/seasonal bias ruled out',
    xy=(2000, _c2000), xytext=(2000.6, _c2000 + 2.2),
    fontsize=FS_ANNOT, color='#555555', va='bottom', ha='left',
    arrowprops=dict(arrowstyle='->', color='#555555',
                    lw=0.7, connectionstyle='arc3,rad=0.15'),
    bbox=dict(boxstyle='round,pad=0.15', fc='white', ec='none', alpha=0.8),
)

_p2005 = df[(df['city'] == 'Puttur') & (df['year'] == 2005)]['LST'].iloc[0]
ax.annotate(
    '2005 (Puttur):\nanomalously hot composite;\ncause open (§4.1, Table S1)',
    xy=(2005, _p2005), xytext=(2005.8, _p2005 - 3.2),
    fontsize=FS_ANNOT, color='#555555', va='top', ha='left',
    arrowprops=dict(arrowstyle='->', color='#555555',
                    lw=0.7, connectionstyle='arc3,rad=-0.15'),
    bbox=dict(boxstyle='round,pad=0.15', fc='white', ec='none', alpha=0.8),
)

# ── axes limits & ticks ───────────────────────────────────────────────────────
ax.set_xlim(1999, 2025)
_lo, _hi = df['LST'].min(), df['LST'].max()
ax.set_ylim(np.floor((_lo - 1.5) / 5) * 5, np.ceil((_hi + 1.5) / 5) * 5)
ax.xaxis.set_major_locator(MultipleLocator(2))
ax.xaxis.set_minor_locator(MultipleLocator(1))
ax.yaxis.set_major_locator(MultipleLocator(5))
ax.yaxis.set_minor_locator(MultipleLocator(1))
ax.set_xlabel('Year', labelpad=3)
ax.set_ylabel('Annual mean LST (°C)', labelpad=3)
ax.tick_params(which='major', length=3.5)
ax.tick_params(which='minor', length=2.0)

for lbl in ax.get_xticklabels():
    lbl.set_rotation(45)
    lbl.set_ha('right')

# ── legend ─────────────────────────────────────────────────────────────────────
city_handles = [
    Line2D([0], [0], color=COLORS[c], linewidth=1.8, label=c)
    for c in CITIES
]
era_handles = [
    Line2D([0], [0], color='none', marker='o', markersize=5.5,
           markerfacecolor='#4D4D4D', markeredgecolor='white',
           markeredgewidth=0.4, linewidth=0, label='L5/L7 (2000–2012)'),
    Line2D([0], [0], color='none', marker='s', markersize=5.5,
           markerfacecolor='#4D4D4D', markeredgecolor='white',
           markeredgewidth=0.4, linewidth=0, label='L8/L9 (2013–2024)'),
]
leg = ax.legend(
    handles=city_handles + era_handles,
    loc='upper right', frameon=True, framealpha=0.92,
    edgecolor='#cccccc', fontsize=FS_ANNOT,
    ncol=1, handlelength=1.8, handletextpad=0.5,
    borderpad=0.5, labelspacing=0.45,
)
leg.get_frame().set_linewidth(0.4)

# ── light grid ────────────────────────────────────────────────────────────────
ax.grid(axis='y', which='major', linewidth=0.3, color='#cccccc',
        alpha=0.6, zorder=1)


# ── panel (b): Landsat 7/8 overlap pairs (Section 4.1; console output of
#    scripts/gee/03_sensor_overlap/03b). 10 region-pair observations from 6
#    date pairs with >= 70 % valid pixels in both scenes:
#    Tirupati n=4 mean=+0.8952, Chittoor n=6 mean=-3.0207, all n=10 mean=-1.4543
L7L8_PAIRS = [
    ('Tirupati', '2014-04-17', '2014-04-25', 0.4730),
    ('Tirupati', '2014-05-03', '2014-04-25', -0.5311),
    ('Tirupati', '2017-04-09', '2017-04-01', -2.2136),
    ('Tirupati', '2017-04-09', '2017-04-17', 5.8527),
    ('Chittoor', '2014-04-17', '2014-04-25', -5.1815),
    ('Chittoor', '2014-05-03', '2014-04-25', -5.4515),
    ('Chittoor', '2015-06-07', '2015-05-30', -13.7323),
    ('Chittoor', '2016-05-24', '2016-06-01', 0.1815),
    ('Chittoor', '2017-04-09', '2017-04-01', -1.7896),
    ('Chittoor', '2017-04-09', '2017-04-17', 7.8489),
]
_t_vals = [p[3] for p in L7L8_PAIRS if p[0] == 'Tirupati']
_c_vals = [p[3] for p in L7L8_PAIRS if p[0] == 'Chittoor']
_all_vals = _t_vals + _c_vals
_combined_mean = sum(_all_vals) / len(_all_vals)
assert abs(sum(_t_vals) / 4 - 0.8952) < 0.001, 'Tirupati overlap mean mismatch'
assert abs(sum(_c_vals) / 6 - (-3.0207)) < 0.001, 'Chittoor overlap mean mismatch'
assert abs(_combined_mean - (-1.4543)) < 0.001, 'Combined overlap mean mismatch'
print(f'L7/L8 overlap means verified:')
print(f'  Tirupati n=4 mean={sum(_t_vals)/4:+.4f} °C')
print(f'  Chittoor n=6 mean={sum(_c_vals)/6:+.4f} °C')
print(f'  Combined n=10 mean={_combined_mean:+.4f} °C')

_rng = np.random.default_rng(42)
_city_x = {'Tirupati': 1, 'Chittoor': 2}
for city in ['Tirupati', 'Chittoor']:
    vals = [p[3] for p in L7L8_PAIRS if p[0] == city]
    x = _city_x[city]
    jitter = _rng.uniform(-0.14, 0.14, size=len(vals))
    ax_ov.scatter(np.full(len(vals), x) + jitter, vals, color=COLORS[city],
                  s=16, edgecolors='white', linewidths=0.4, zorder=3)
    mean_v = sum(vals) / len(vals)
    ax_ov.hlines(mean_v, x - 0.28, x + 0.28, color=COLORS[city],
                 linewidth=1.4, zorder=4)
ax_ov.axhline(0, color='#999999', linewidth=0.5, zorder=1)
ax_ov.set_xlim(0.5, 2.5)
ax_ov.set_xticks([1, 2])
ax_ov.set_xticklabels(['Tirupati', 'Chittoor'], fontsize=FS_ANNOT, rotation=20, ha='right')
ax_ov.tick_params(axis='y', labelsize=FS_ANNOT, length=2.5)
ax_ov.set_ylabel('L8 − L7 LST (°C)', fontsize=FS_ANNOT, labelpad=2)
ax_ov.set_title(f'L7/L8 overlap test\n(n = 10, mean = {_combined_mean:.2f} °C)',
                fontsize=FS_ANNOT, pad=5, linespacing=1.4)
for spine in ['top', 'right']:
    ax_ov.spines[spine].set_visible(False)
ax_ov.spines['left'].set_linewidth(LW_AXIS)
ax_ov.spines['bottom'].set_linewidth(LW_AXIS)
ax_ov.grid(axis='y', which='major', linewidth=0.3, color='#cccccc', alpha=0.5, zorder=0)

# panel labels
ax.text(-0.09, 1.045, '(a)', transform=ax.transAxes, fontsize=FS + 1,
        fontweight='bold', va='bottom', ha='left')
ax_ov.text(-0.22, 1.045, '(b)', transform=ax_ov.transAxes, fontsize=FS + 1,
           fontweight='bold', va='bottom', ha='left')


# ── export ────────────────────────────────────────────────────────────────────
fig.savefig(PNG_OUT, dpi=600, bbox_inches='tight',
            facecolor='white', edgecolor='none')
print(f"Saved → {PNG_OUT}")
print(f"Size check: {os.path.getsize(PNG_OUT)/1024:.0f} KB")
plt.show()
