# ==========================================================================
# figS2_correlation_pca.py
# Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
# --------------------------------------------------------------------------
# Purpose : Supplementary Figure S2: correlation matrix of the four
#           variables and PC1 loadings (values from 03: Landsat 8/9 pooled
#           sample, 100,643 pixels, min-max normalised).
# Output  : FigS2_Correlation_PCA.png
# Used in : Supplementary Figure S2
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

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import os

# ── I/O paths ────────────────────────────────────────────────────────────────
FOLDER  = '/content/drive/MyDrive/SUHI_outputs'
PNG_OUT = os.path.join(FOLDER, 'FigS2_Correlation_PCA.png')

# ── design constants ─────────────────────────────────────────────────────────
FONT     = 'Liberation Sans'
FS       = 8         # base font size (≥7 pt)
FS_ANNOT = 7.5       # cell annotations
FS_TITLE = 8.5       # panel titles
LW_AXIS  = 0.6

# ── verified data ────
VARS = ['LST', 'NDVI', 'NDBI', 'MNDWI']

# Full symmetric correlation matrix
CORR = np.array([
    [ 1.000, -0.383, +0.467, -0.182],
    [-0.383,  1.000, -0.736, -0.396],
    [+0.467, -0.736,  1.000, -0.294],
    [-0.182, -0.396, -0.294,  1.000],
])

# PC1 loadings and derived weights
PC1_LOADINGS = np.array([+0.5998, -0.5808, +0.5503, -0.0114])
PC1_WEIGHTS  = np.array([0.344, 0.333, 0.316, 0.007])
PC1_VAR_EXPLAINED = 62.02   # %

# Bar colours — Wong palette consistent with Figs 2–3
# Positive loadings (LST, NDBI) = vermillion; negative (NDVI, MNDWI) = blue
BAR_COLORS = ['#D55E00', '#0072B2', '#D55E00', '#0072B2']

# ── global rcParams ──────────────────────────────────────────────────────────
plt.rcParams.update({
    'font.family':      FONT,
    'font.size':        FS,
    'axes.labelsize':   FS,
    'xtick.labelsize':  FS,
    'ytick.labelsize':  FS,
    'axes.linewidth':   LW_AXIS,
    'xtick.major.width': LW_AXIS,
    'ytick.major.width': LW_AXIS,
    'xtick.direction':  'out',
    'ytick.direction':  'out',
    'pdf.fonttype':     42,
    'ps.fonttype':      42,
})

# ── figure: two panels side by side ──────────────────────────────────────────
mm = 1 / 25.4
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(190 * mm, 85 * mm),
                                gridspec_kw={'width_ratios': [1.15, 1]})
fig.subplots_adjust(left=0.08, right=0.97, top=0.90, bottom=0.12,
                    wspace=0.40)

# ═══ Panel (a): Correlation matrix heatmap ═══════════════════════════════════
norm = TwoSlopeNorm(vmin=-1, vcenter=0, vmax=1)
im = ax1.imshow(CORR, cmap='RdBu_r', norm=norm, aspect='equal')

# Cell annotations
for i in range(4):
    for j in range(4):
        val = CORR[i, j]
        # Use white text on dark cells for readability
        text_color = 'white' if abs(val) > 0.55 else 'black'
        fmt = '1.000' if i == j else f'{val:+.3f}'
        ax1.text(j, i, fmt, ha='center', va='center',
                 fontsize=FS_ANNOT, color=text_color, fontweight='bold')

ax1.set_xticks(range(4))
ax1.set_yticks(range(4))
ax1.set_xticklabels(VARS, fontsize=FS)
ax1.set_yticklabels(VARS, fontsize=FS)
ax1.tick_params(length=0)   # no tick marks on heatmap

# Colorbar
cbar = fig.colorbar(im, ax=ax1, fraction=0.046, pad=0.06, shrink=0.85)
cbar.ax.tick_params(labelsize=FS - 0.5, width=LW_AXIS, length=2.5)
cbar.outline.set_linewidth(LW_AXIS)
cbar.set_label('Pearson r', fontsize=FS, labelpad=3)

# Panel label
ax1.set_title('(a) Correlation matrix', fontsize=FS_TITLE, pad=6,
              fontweight='bold', loc='left')

# Data source annotation
ax1.text(0.5, -0.15, 'Scaled L8/L9, n = 100,643 pixels',
         transform=ax1.transAxes, fontsize=FS - 1.5,
         ha='center', va='top', color='#666666', style='italic')

# ═══ Panel (b): PC1 loadings bar chart ═══════════════════════════════════════
x = np.arange(4)
bars = ax2.bar(x, PC1_LOADINGS, width=0.6, color=BAR_COLORS,
               edgecolor='white', linewidth=0.5, zorder=3)

# Zero line
ax2.axhline(0, color='#333333', linewidth=0.6, zorder=2)

# Value labels above/below each bar
for i, (bar, load, wt) in enumerate(zip(bars, PC1_LOADINGS, PC1_WEIGHTS)):
    y_offset = 0.03 if load >= 0 else -0.03
    va = 'bottom' if load >= 0 else 'top'
    ax2.text(bar.get_x() + bar.get_width() / 2, load + y_offset,
             f'{load:+.4f}\n(w = {wt:.3f})',
             ha='center', va=va, fontsize=FS_ANNOT - 0.5,
             linespacing=1.3, color='#333333')

ax2.set_xticks(x)
ax2.set_xticklabels(VARS, fontsize=FS)
ax2.set_ylabel('PC1 loading', fontsize=FS, labelpad=3)
ax2.set_ylim(-0.75, 0.80)
ax2.tick_params(which='major', length=3)

# Light grid
ax2.grid(axis='y', which='major', linewidth=0.3, color='#cccccc',
         alpha=0.6, zorder=1)
ax2.set_axisbelow(True)

# Panel label + variance annotation
ax2.set_title('(b) PC1 loadings', fontsize=FS_TITLE, pad=6,
              fontweight='bold', loc='left')
ax2.text(0.97, 0.97, f'PC1 = {PC1_VAR_EXPLAINED:.2f}% variance',
         transform=ax2.transAxes, fontsize=FS - 1,
         ha='right', va='top', color='#555555',
         bbox=dict(boxstyle='round,pad=0.25', fc='white',
                   ec='#cccccc', lw=0.4, alpha=0.9))

# ── export ───────────────────────────────────────────────────────────────────
fig.savefig(PNG_OUT, dpi=600, bbox_inches='tight',
            facecolor='white', edgecolor='none')
print(f"Saved → {PNG_OUT}")
print(f"Size check: {os.path.getsize(PNG_OUT)/1024:.0f} KB")

# ── verification printout ────────────────────────────────────────────────────
print('\n── Verification ──')
print(f'Correlation matrix (symmetric check): '
      f'max |C - C^T| = {np.max(np.abs(CORR - CORR.T)):.1e}')
print(f'PC1 weights sum: {PC1_WEIGHTS.sum():.3f} (expected 1.000)')
print(f'Loadings² sum:   {np.sum(PC1_LOADINGS**2):.4f} (unit vector check)')
print(f'Key pair — NDVI-NDBI r = {CORR[1,2]:.4f} '
      f'(manuscript: −0.7361, match: {abs(CORR[1,2] - (-0.7361)) < 0.001})')
print('Done.')
