# ==========================================================================
# 05_pca_component_loadings.py
# Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
# --------------------------------------------------------------------------
# Purpose : Loadings of all four principal components of the same PCA as
#           03, to show where MNDWI loads.
# Input   : SUHI_Master_24yr_2000_2024_MNDWI_SCALED.csv (209,771 rows)
# Output  : Console only.
# Used in : Section 3.3 (MNDWI loading on PC3)
# Run     : Google Colab; reads and writes Google Drive MyDrive/SUHI_outputs.
# ==========================================================================

from google.colab import drive
drive.mount('/content/drive', force_remount=True)

import pandas as pd
import numpy as np
from sklearn.preprocessing import MinMaxScaler
from sklearn.decomposition import PCA
import os

FOLDER = '/content/drive/MyDrive/SUHI_outputs'

# ── Load SCALED master CSV ─────────────────────
master = pd.read_csv(os.path.join(FOLDER, 'SUHI_Master_24yr_2000_2024_MNDWI_SCALED.csv'))
l8l9 = master[master['sensorGen'] == 'L8_L9'].copy()

vars_pca = ['LST', 'NDVI', 'NDBI', 'NDWI']
# The master-table column 'NDWI' holds MNDWI (Xu, 2006); LAB is a display label.
LAB = {'NDWI': 'MNDWI'}
data = l8l9[vars_pca].dropna()
print(f'Valid rows for PCA: {len(data):,}')

scaler = MinMaxScaler()
data_norm = scaler.fit_transform(data)

# ── Same PCA fit as 03_pca_weights ──
pca = PCA(n_components=4)
pca.fit(data_norm)

# ── THE ADDITION: print loadings for ALL FOUR components, not just PC1 ──
print('\n=== FULL LOADINGS MATRIX (all variables x all 4 components) ===')
print('Rows = variables, Columns = principal components')
loadings_matrix = pd.DataFrame(
    pca.components_.T,
    index=vars_pca,
    columns=[f'PC{i+1}' for i in range(4)]
)
print(loadings_matrix.rename(index=LAB).round(4))

print('\n=== VARIANCE EXPLAINED, FOR REFERENCE ===')
for i, ev in enumerate(pca.explained_variance_ratio_):
    print(f'  PC{i+1}: {ev*100:.2f}%')

# ── Interpretation aid — NOT a conclusion, just a structured summary ────
print('\n=== MNDWI LOADING ACROSS ALL COMPONENTS ===')
ndwi_loadings = loadings_matrix.loc['NDWI']
for pc, val in ndwi_loadings.items():
    variance_pct = pca.explained_variance_ratio_[int(pc[2:]) - 1] * 100
    print(f'  {pc} (explains {variance_pct:.2f}% of total variance): MNDWI loading = {val:+.4f}')

print('\nHow to read this:')
print('- If MNDWI has a LARGE loading on PC2 or PC3 (which still explain')
print('  meaningful variance), MNDWI IS capturing independent information —')
print('  just not on the specific axis (PC1) that the UTSI formula uses.')
print('- If MNDWI loading stays near-zero across ALL FOUR components,')
print('  that would suggest MNDWI carries little structured variance at all')
print('  in this pooled sample — a different and more serious finding.')
print('- This script does not decide which case applies. Read the actual')
print('  numbers above before drawing either conclusion.')
