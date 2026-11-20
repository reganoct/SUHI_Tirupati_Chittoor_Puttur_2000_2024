# ==========================================================================
# figS4_puttur_ring_zones.py
# Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
# --------------------------------------------------------------------------
# Purpose : Supplementary Figure S4: Puttur NDBI and NDVI change by
#           distance zone, without and with the water mask.
# Input   : Values printed by scripts/gee/05_change_analysis/05e
#           (6 decimal places; percentages to 2).
# Output  : Fig_S4_Puttur_SixZone.png and .tif
# Used in : Supplementary Figure S4
# Run     : Google Colab or any Python 3 with numpy and matplotlib.
# ==========================================================================

import os
import numpy as np

# Output folder: Drive. Falls back to the current folder outside Colab.
try:
    from google.colab import drive
    drive.mount('/content/drive')
    OUT_DIR = '/content/drive/MyDrive/SUHI_outputs'
except ImportError:
    OUT_DIR = '.'
os.makedirs(OUT_DIR, exist_ok=True)
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker

zones = ['0–1 km', '1–2 km', '2–3 km', '3–4 km', '4–5 km', 'Beyond 5 km\n(corners)']

# RUN A (all pixels)
A_dNDBI = np.array([0.021749, 0.015361, 0.002534, 0.010493, 0.012014, 0.021043])
A_dNDVI = np.array([-0.032487, -0.035905, -0.012948, -0.005860, -0.027814, -0.049779])
# RUN B0 (water masked, MNDWI > 0 in either period)
B_dNDBI = np.array([0.021755, 0.019681, 0.003141, 0.010864, 0.013585, 0.023736])
B_dNDVI = np.array([-0.032482, -0.027994, -0.010642, -0.004850, -0.016726, -0.029919])
B_pos   = np.array([67.07, 64.45, 54.79, 56.01, 58.76, 64.67])
B_whole_dNDBI, B_whole_dNDVI, B_whole_pos = 0.014352, -0.017531, 59.60

fig, ax1 = plt.subplots(figsize=(8, 4.5))
x = np.arange(len(zones)); w = 0.34

ax1.bar(x - w/2, B_dNDBI, w, color='#C44E52', edgecolor='#333', lw=0.5, zorder=3,
        label='ΔNDBI, water masked')
ax1.bar(x + w/2, B_dNDVI, w, color='#4C9A4C', edgecolor='#333', lw=0.5, zorder=3,
        label='ΔNDVI, water masked')
ax1.bar(x - w/2, A_dNDBI, w, fill=False, edgecolor='#C44E52', lw=1.0, ls='--', zorder=4,
        label='ΔNDBI, all pixels')
ax1.bar(x + w/2, A_dNDVI, w, fill=False, edgecolor='#2E6B2E', lw=1.0, ls='--', zorder=4,
        label='ΔNDVI, all pixels')
ax1.axhline(0, color='#555', lw=0.6, zorder=1)
ax1.axhline(B_whole_dNDBI, color='#C44E52', ls=':', lw=1.0, alpha=0.9, zorder=2,
            label=f'Whole-region ΔNDBI, water masked ({B_whole_dNDBI:+.4f})')
ax1.axhline(B_whole_dNDVI, color='#4C9A4C', ls=':', lw=1.0, alpha=0.9, zorder=2,
            label=f'Whole-region ΔNDVI, water masked ({B_whole_dNDVI:+.4f})')

ax2 = ax1.twinx()
ax2.plot(x, B_pos, 'ko-', ms=4.5, lw=1.1, zorder=5,
         label='Pixels with ΔNDBI > 0, water masked')
ax2.set_ylim(45, 75)
ax2.yaxis.set_major_formatter(mticker.FormatStrFormatter('%.0f%%'))
ax2.set_ylabel('Pixels with ΔNDBI > 0 (%)', fontsize=9)

ax1.set_xticks(x); ax1.set_xticklabels(zones, fontsize=8.5)
ax1.set_ylabel('Mean change, 2024 minus 2013–2016', fontsize=9)
ax1.set_xlabel('Distance from region centroid', fontsize=9)
ax1.set_ylim(-0.06, 0.035)
ax1.grid(axis='y', alpha=0.25, zorder=0)

h1, l1 = ax1.get_legend_handles_labels(); h2, l2 = ax2.get_legend_handles_labels()
ax1.legend(h1 + h2, l1 + l2, loc='lower left', fontsize=6.5, framealpha=0.92, ncol=2)
fig.tight_layout()
fig.savefig(os.path.join(OUT_DIR, 'Fig_S4_Puttur_SixZone.png'), dpi=300, bbox_inches='tight')
fig.savefig(os.path.join(OUT_DIR, 'Fig_S4_Puttur_SixZone.tif'), dpi=600, bbox_inches='tight', format='tiff',
            pil_kwargs={'compression': 'tiff_lzw'})
print('Saved to', OUT_DIR, ': Fig_S4_Puttur_SixZone.png / .tif')
