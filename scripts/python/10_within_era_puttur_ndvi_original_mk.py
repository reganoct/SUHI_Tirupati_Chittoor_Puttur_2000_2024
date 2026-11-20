# ==========================================================================
# 10_within_era_puttur_ndvi_original_mk.py
# Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
# --------------------------------------------------------------------------
# Purpose : Original Mann-Kendall result for Puttur NDVI in the Landsat 5/7
#           era, where the Hamed-Rao variance is negative and its p-value
#           is undefined.
# Input   : SUHI_Master_24yr_2000_2024_MNDWI_SCALED.csv (209,771 rows)
# Output  : Console only.
# Used in : Section 4.1 (within-era optical tests)
# Run     : Google Colab; reads and writes Google Drive MyDrive/SUHI_outputs.
# ==========================================================================

import sys, subprocess
subprocess.run([sys.executable, '-m', 'pip', 'install', '-q', 'pymannkendall'], check=False)
import numpy as np, pandas as pd, pymannkendall as mk
from google.colab import drive
drive.mount('/content/drive')
df = pd.read_csv('/content/drive/MyDrive/SUHI_outputs/SUHI_Master_24yr_2000_2024_MNDWI_SCALED.csv')
ann = df.groupby(['city', 'year'])[['NDVI']].mean().reset_index().sort_values(['city', 'year'])
x = ann[(ann.city == 'Puttur') & (ann.year <= 2012)]['NDVI'].values
print('Puttur NDVI annual means, 2000-2012, n =', len(x))
o = mk.original_test(x)
print('Original MK : tau=%.4f  p=%.4f  slope=%.6f' % (o.Tau, o.p, o.slope))
try:
    h = mk.hamed_rao_modification_test(x)
    print('Hamed-Rao   : tau=%.4f  p=%s' % (h.Tau, h.p))
except Exception as e:
    print('Hamed-Rao failed:', e)
