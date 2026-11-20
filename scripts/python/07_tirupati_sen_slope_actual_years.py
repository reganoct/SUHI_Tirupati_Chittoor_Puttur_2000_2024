# ==========================================================================
# 07_tirupati_sen_slope_actual_years.py
# Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
# --------------------------------------------------------------------------
# Purpose : Sen's slope for Tirupati against the actual acquisition years
#           (2013 missing) and against the series index, for LST, NDVI,
#           NDBI and MNDWI.
# Input   : SUHI_Master_24yr_2000_2024_MNDWI_SCALED.csv (209,771 rows)
# Output  : Console only.
# Used in : Table 3 (footnote on the Tirupati slope)
# Run     : Google Colab; reads and writes Google Drive MyDrive/SUHI_outputs.
# ==========================================================================

from google.colab import drive
drive.mount('/content/drive')
import pandas as pd, numpy as np
from scipy.stats import theilslopes
df = pd.read_csv('/content/drive/MyDrive/SUHI_outputs/SUHI_Master_24yr_2000_2024_MNDWI_SCALED.csv')
t = df[df['city'] == 'Tirupati']
ann = t.groupby('year')[['LST', 'NDVI', 'NDBI', 'NDWI']].mean().sort_index()   # NDWI column holds MNDWI
print('Tirupati years:', list(ann.index), ' n =', len(ann))
for v in ann.columns:
    idx = theilslopes(ann[v].values, np.arange(len(ann)))[0]
    yrs = theilslopes(ann[v].values, ann.index.values.astype(float))[0]
    print(f'{("MNDWI" if v=="NDWI" else v):6s} slope vs index {idx:+.6f}/step | vs actual years {yrs:+.6f}/yr')
