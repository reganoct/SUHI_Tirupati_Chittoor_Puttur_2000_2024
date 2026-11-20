# ==========================================================================
# fig3_ndvi_ndbi_panels.py
# Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
# --------------------------------------------------------------------------
# Purpose : Figure 3: annual NDVI and NDBI 2000-2024 per region, coloured
#           by sensor era.
# Input   : SUHI_Master_24yr_2000_2024_MNDWI_SCALED.csv (209,771 rows)
# Output  : Fig3_NDVI_NDBI_Panels.png
# Used in : Figure 3
# Run     : Google Colab; reads and writes Google Drive MyDrive/SUHI_outputs.
# ==========================================================================

# Mount Drive and install the font
from google.colab import drive
drive.mount('/content/drive', force_remount=True)

import subprocess, matplotlib.font_manager as fm
subprocess.run(['apt-get', 'install', '-y', 'fonts-liberation'],
               capture_output=True)
for fp in fm.findSystemFonts():
    if 'LiberationSans' in fp:
        fm.fontManager.addfont(fp)
print('Liberation Sans installed.')


# Imports and constants
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator
from scipy.stats import theilslopes
import os, sys, glob

# ── I/O paths ──
FOLDER  = '/content/drive/MyDrive/SUHI_outputs'
PNG_OUT = os.path.join(FOLDER, 'Fig3_NDVI_NDBI_Panels.png')

# ── Design constants ──
CITIES   = ['Tirupati', 'Chittoor', 'Puttur']
C_ERA1   = '#D55E00'   # L5/L7 era — vermillion  (Wong CVD-safe)
C_ERA2   = '#0072B2'   # L8/L9 era — blue        (Wong CVD-safe)
C_TREND  = '#222222'   # Theil–Sen line
ERA1_END, ERA2_START, SENSOR_X = 2012, 2013, 2012.5

FONT      = 'Liberation Sans'
FS        = 8
FS_ANNOT  = 6.8
LW_TREND  = 1.1
LW_AXIS   = 0.6
MS        = 20

# ── Table 3 reference values (for gate AND annotations) ──
# Source: Mann_Kendall_Results_AllCities_MNDWI_SCALED.csv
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

# Table 3 annotation: tau, displayed p-value text, significant?
TABLE3_ANNOT = {
    'NDVI': {
        'Tirupati': (0.319, '0.031',   True),
        'Chittoor': (0.387, '0.007',   True),
        'Puttur':   (0.540, '<0.0001', True),
    },
    'NDBI': {
        'Tirupati': (-0.384, '0.009',  True),
        'Chittoor': (-0.280, '0.053',  False),
        'Puttur':   (-0.540, '0.0002', True),
    },
}

EXPECTED_ROWS = 209771   # scaled master CSV
EXPECTED_N    = {'Chittoor': 25, 'Puttur': 25, 'Tirupati': 24}
REQ_COLS      = {'city', 'year', 'sensorGen', 'LST', 'NDVI', 'NDBI'}

print('Constants loaded.')


# Master-table loader and Table 3 check

class GateFailed(Exception):
    pass


def find_master_csv():
    """Locate the scaled master CSV (209,771 rows) on Drive."""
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
        f'{sorted(REQ_COLS)}; found {len(good)}. Set MASTER_CSV manually.')


def load_annual_means():
    """Load master CSV and compute annual city-means using existing 'year' column.

    Uses df['year'] directly (integer column 2000–2024).
    Does NOT parse system:index — that column contains GEE feature IDs,
    not Landsat scene dates.
    """
    path = find_master_csv()
    raw = pd.read_csv(path)
    raw['year'] = raw['year'].astype(int)   # USE EXISTING, never parse system:index
    print(f'\nUsing: {path}')
    print(f'  rows = {len(raw):,} (expected {EXPECTED_ROWS:,})')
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
    """Recompute Kendall tau + Sen slope and STOP unless they match Table 3.

    IMPORTANT: Must use pymannkendall.original_test(), NOT scipy.stats.kendalltau
    because of the 2013 gap (rank-based: -0.141757, calendar-year: -0.133259).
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
        for city in CITIES:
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


# ── Run ──
df = load_annual_means()
table3_gate(df, ['NDVI', 'NDBI'])


# Spot-check of annual means
print('Spot-check annual means:')
for city in CITIES:
    cdf = df[df['city'] == city].sort_values('year')
    row2000 = cdf[cdf['year'] == 2000].iloc[0]
    row2024 = cdf[cdf['year'] == 2024].iloc[0]
    print(f'  {city}: NDVI 2000={row2000["NDVI"]:.6f}, 2024={row2024["NDVI"]:.6f}; '
          f'NDBI 2000={row2000["NDBI"]:.6f}, 2024={row2024["NDBI"]:.6f}; '
          f'n={len(cdf)}')


# Figure 3: 2 rows (NDVI, NDBI) x 3 columns (regions)
plt.rcParams.update({
    'font.family': FONT, 'font.size': FS,
    'axes.labelsize': FS, 'xtick.labelsize': FS_ANNOT, 'ytick.labelsize': FS_ANNOT,
    'axes.linewidth': LW_AXIS,
    'xtick.major.width': LW_AXIS, 'ytick.major.width': LW_AXIS,
    'xtick.direction': 'in', 'ytick.direction': 'in',
    'pdf.fonttype': 42, 'ps.fonttype': 42,
})

mm = 1 / 25.4
fig, axes = plt.subplots(2, 3, figsize=(190 * mm, 130 * mm), sharex=True)
fig.subplots_adjust(left=0.075, right=0.985, top=0.93, bottom=0.14,
                    hspace=0.14, wspace=0.22)

VARS = ['NDVI', 'NDBI']
for r, var in enumerate(VARS):
    for c, city in enumerate(CITIES):
        ax  = axes[r, c]
        cdf = df[df['city'] == city].sort_values('year')
        x   = cdf['year'].values.astype(float)
        y   = cdf[var].values.astype(float)

        era1 = cdf['year'] <= ERA1_END
        era2 = cdf['year'] >= ERA2_START

        # Sensor-era background shading
        ax.axvspan(1999, SENSOR_X, color='#F4F4F4', zorder=0)
        ax.axvspan(SENSOR_X, 2025, color='#ECF2F7', zorder=0)

        # Data points by sensor era
        ax.scatter(x[era1.values], y[era1.values], color=C_ERA1, marker='o',
                   s=MS, zorder=4, edgecolors='white', linewidths=0.4)
        ax.scatter(x[era2.values], y[era2.values], color=C_ERA2, marker='s',
                   s=MS, zorder=4, edgecolors='white', linewidths=0.4)
        ax.plot(x, y, color='#999999', linewidth=0.6, alpha=0.5, zorder=2)
        ax.axvline(SENSOR_X, color='#555555', linewidth=0.7,
                   linestyle='--', zorder=3)

        # Theil–Sen line over the full series (slope verified by the gate)
        slope, intercept, lo, hi = theilslopes(y, x)
        ax.plot(x, intercept + slope * x, color=C_TREND,
                linewidth=LW_TREND, zorder=5)

        # Table 3 annotation
        tau, pstr, sig = TABLE3_ANNOT[var][city]
        ptxt = ('p ' + pstr) if pstr.startswith('<') else ('p = ' + pstr)
        sig_mark = '' if sig else ' (n.s.)'
        ax.text(0.04, 0.05, f"$\\tau$ = {tau:+.3f}\n{ptxt}{sig_mark}",
                transform=ax.transAxes, fontsize=FS_ANNOT,
                va='bottom', ha='left', linespacing=1.3,
                bbox=dict(boxstyle='round,pad=0.25', fc='white',
                          ec='#cccccc', lw=0.4, alpha=0.9))

        if r == 0:
            ax.set_title(city, fontsize=FS, pad=4, fontweight='bold')
        if c == 0:
            ax.set_ylabel(var, fontsize=FS, labelpad=3)

        ax.set_xlim(1999, 2025)
        ax.xaxis.set_major_locator(MultipleLocator(5))
        ax.xaxis.set_minor_locator(MultipleLocator(1))
        ax.tick_params(which='major', length=3)
        ax.tick_params(which='minor', length=1.8)
        ax.grid(axis='y', which='major', linewidth=0.3,
                color='#dddddd', alpha=0.7, zorder=1)

fig.text(0.53, 0.055, 'Year', ha='center', fontsize=FS)

handles = [
    Line2D([0], [0], color=C_ERA1, marker='o', markersize=5,
           markerfacecolor=C_ERA1, markeredgecolor='white',
           markeredgewidth=0.4, linewidth=0, label='L5/L7 (2000–2012)'),
    Line2D([0], [0], color=C_ERA2, marker='s', markersize=5,
           markerfacecolor=C_ERA2, markeredgecolor='white',
           markeredgewidth=0.4, linewidth=0, label='L8/L9 (2013–2024)'),
    Line2D([0], [0], color=C_TREND, linewidth=LW_TREND,
           label='Theil–Sen slope'),
]
fig.legend(handles=handles, loc='upper center', ncol=3,
           frameon=False, fontsize=FS_ANNOT, bbox_to_anchor=(0.53, 1.0),
           handlelength=1.8, handletextpad=0.5, columnspacing=1.8)

plt.show()
print('Figure 3 rendered. Review before saving.')


# Export at 600 dpi
fig.savefig(PNG_OUT, dpi=600, bbox_inches='tight',
            facecolor='white', edgecolor='none')
print(f'Saved -> {PNG_OUT}')
print(f'File size: {os.path.getsize(PNG_OUT):,} bytes')
