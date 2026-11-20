# ==========================================================================
# 03_pca_weights.py
# Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
# --------------------------------------------------------------------------
# Purpose : PCA of the pooled, min-max normalised Landsat 8/9 sample
#           (2013-2024, all three regions) and the resulting UTSI weights;
#           also the NDVI-NDBI correlation and the weights obtained before
#           the reflectance scaling correction, for comparison.
# Input   : SUHI_Master_24yr_2000_2024_MNDWI_SCALED.csv (209,771 rows)
# Output  : UTSI_PCA_Weights_MNDWI_SCALED.csv
# Used in : Section 3.3 (weights 0.344 / 0.316 / 0.333 / 0.007, PC1 62.02 %,
#           r = -0.7361)
# Note    : The column named NDWI in the master table holds MNDWI (Xu, 2006).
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

# ── Load SCALED master CSV ──────────
master = pd.read_csv(os.path.join(FOLDER, 'SUHI_Master_24yr_2000_2024_MNDWI_SCALED.csv'))
print(f'Master CSV (SCALED) loaded: {len(master):,} rows')
print(f'Before the scaling correction the table had 209,807 rows; expected here: 209,771')
print(f'(-36: the Puttur sample-count difference, Section 3.5)')

# ── Filter to L8/L9 era only ──────────────────────
l8l9 = master[master['sensorGen'] == 'L8_L9'].copy()
print(f'L8/L9 era rows   : {len(l8l9):,} rows (2013–2024)')
print(f'Cities           : {sorted(l8l9.city.unique())}')

# ── Variables for PCA ─────────────────────────
vars_pca = ['LST', 'NDVI', 'NDBI', 'NDWI']
# The master-table column 'NDWI' holds MNDWI (Xu, 2006); LAB is a display label.
LAB = {'NDWI': 'MNDWI'}
data = l8l9[vars_pca].dropna()
print(f'Valid rows for PCA: {len(data):,}')

# ── NDVI-NDBI correlation (redundancy between the two indices) ──
print('\n=== NDVI vs NDBI CORRELATION (UTSI double-counting check) ===')
print('Pooled L8/L9 sample, PROPERLY SCALED indices')
ndvi_ndbi_corr = data[['NDVI', 'NDBI']].corr().iloc[0, 1]
print(f'NDVI vs NDBI Pearson R (scaled, pooled n={len(data):,}): {ndvi_ndbi_corr:.4f}')
print('Single region-year values (scripts/gee/01_data_extraction/01h), raw / scaled:')
print('  Puttur 2024   : raw -0.713, scaled -0.686')
print('  Tirupati 2024 : raw -0.725, scaled -0.661')
print('  Chittoor 2024 : raw -0.800, scaled -0.713')
print('Interpretation: |R| > 0.7 = strong redundancy risk in PCA')

# Full correlation matrix — all four variables, for completeness
print('\n=== FULL CORRELATION MATRIX (all 4 PCA variables, scaled) ===')
print(data.corr().round(4).rename(index=LAB, columns=LAB))

# ── Normalise to [0, 1]
scaler = MinMaxScaler()
data_norm = scaler.fit_transform(data)
data_norm_df = pd.DataFrame(data_norm, columns=vars_pca)

print('\n=== NORMALISED VARIABLE MEANS ===')
for v in vars_pca:
    print(f'  {LAB.get(v, v):6s}: {data_norm_df[v].mean():.4f}')

# ── Run PCA ───────────────────────────────
pca = PCA(n_components=4)
pca.fit(data_norm)

print('\n=== PCA EXPLAINED VARIANCE ===')
for i, ev in enumerate(pca.explained_variance_ratio_):
    print(f'  PC{i+1}: {ev*100:.2f}%')
print('Before the scaling correction: PC1=59.77%, PC2=24.40%, PC3=15.57%, PC4=0.27%')

# ── Extract PC1 loadings ────────────────────────────────────────────────
pc1 = pca.components_[0]
loadings = dict(zip(vars_pca, pc1))

print('\n=== PC1 RAW LOADINGS ===')
for v, l in loadings.items():
    print(f'  {LAB.get(v, v):6s}: {l:+.4f}')

if loadings['LST'] < 0:
    pc1 = -pc1
    loadings = dict(zip(vars_pca, pc1))
    print('\n(Signs flipped — LST oriented positive)')

print('\n=== PC1 ORIENTED LOADINGS ===')
for v, l in loadings.items():
    print(f'  {LAB.get(v, v):6s}: {l:+.4f}')

# ── Derive UTSI weights ─────────────────
abs_loadings = {v: abs(l) for v, l in loadings.items()}
total = sum(abs_loadings.values())
weights = {v: abs_loadings[v]/total for v in vars_pca}

print('\n=== UTSI WEIGHTS (SCALED DATA, normalised to sum = 1) ===')
print(f'  w_LST  = {weights["LST"]:.3f}')
print(f'  w_NDBI = {weights["NDBI"]:.3f}')
print(f'  w_NDVI = {weights["NDVI"]:.3f}')
print(f'  w_MNDWI = {weights["NDWI"]:.3f}')
print(f'  Sum    = {sum(weights.values()):.3f}')

# ── Weights computed before the reflectance scaling correction (Section 3.3) ──
weights_before_scaling = {'LST': 0.303, 'NDBI': 0.322, 'NDVI': 0.241, 'NDWI': 0.135}
print('\n=== WEIGHT COMPARISON: scaled reflectance vs. before the scaling correction (raw DN) ===')
print(f'  {"Variable":8s} {"Raw DN":>12s} {"Scaled":>8s} {"Change":>8s}')
print(f'  {"-"*40}')
for v in vars_pca:
    diff = weights[v] - weights_before_scaling[v]
    flag = 'MATERIAL CHANGE' if abs(diff) > 0.05 else 'minor/no change'
    print(f'  {LAB.get(v, v):8s} {weights_before_scaling[v]:>12.3f} {weights[v]:>8.3f} {diff:>+8.3f}  {flag}')

# ── Per-city verification ────────────────────────────
print('\n=== PC1 VARIANCE EXPLAINED BY CITY ===')
for city in sorted(l8l9.city.unique()):
    city_data = l8l9[l8l9.city == city][vars_pca].dropna()
    city_norm = scaler.transform(city_data)
    pca_city = PCA(n_components=1)
    pca_city.fit(city_norm)
    print(f'  {city:10s}: PC1 explains {pca_city.explained_variance_ratio_[0]*100:.1f}% of variance')

# ── Save weights ─────────────────────
weights_out = pd.DataFrame([{
    'w_LST':  weights['LST'],
    'w_NDBI': weights['NDBI'],
    'w_NDVI': weights['NDVI'],
    'w_NDWI': weights['NDWI'],
    'PC1_variance_explained': pca.explained_variance_ratio_[0],
    'NDVI_NDBI_correlation': ndvi_ndbi_corr,
    'index_NDWI': 'MNDWI_Xu2006',
    'era_used': 'L8_L9_2013_2024',
    'scaling': 'PROPERLY_SCALED_REFLECTANCE'
}])
weights_path = os.path.join(FOLDER, 'UTSI_PCA_Weights_MNDWI_SCALED.csv')
weights_out.to_csv(weights_path, index=False)
print(f'\nWeights saved: {weights_path}')
