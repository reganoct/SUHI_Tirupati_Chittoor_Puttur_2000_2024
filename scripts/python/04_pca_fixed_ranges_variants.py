# ==========================================================================
# 04_pca_fixed_ranges_variants.py
# Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
# --------------------------------------------------------------------------
# Purpose : Reproduces the PCA weights of 03 (check), then writes the
#           corridor-wide fixed normalisation ranges and the signed PC1
#           weights of the UTSI variants V0-V5 (V3: NDBI orthogonalised to
#           NDVI by OLS on the pooled normalised sample).
# Input   : SUHI_Master_24yr_2000_2024_MNDWI_SCALED.csv (209,771 rows)
# Output  : fixed_normalisation_ranges.csv, utsi_variant_weights.csv,
#           utsi_v3_orthogonalisation.txt
# Used in : Section 3.3, Supplementary Table S7 (ranges and weights are
#           read by scripts/gee/04_utsi_and_cooling/04d)
# Run     : Google Colab; reads and writes Google Drive MyDrive/SUHI_outputs.
# ==========================================================================

from google.colab import drive
drive.mount('/content/drive', force_remount=True)

import os
import numpy as np
import pandas as pd
from sklearn.preprocessing import MinMaxScaler
from sklearn.decomposition import PCA

FOLDER = '/content/drive/MyDrive/SUHI_outputs'
MASTER = 'SUHI_Master_24yr_2000_2024_MNDWI_SCALED.csv'

# ---- load (as in 03_pca_weights) ----
master = pd.read_csv(os.path.join(FOLDER, MASTER))
l8l9 = master[master['sensorGen'] == 'L8_L9'].copy()
VARS = ['LST', 'NDVI', 'NDBI', 'NDWI']        # NDWI column = MNDWI (Xu 2006)
data = l8l9[VARS].dropna()

print('Master rows          :', f'{len(master):,}', '(expect 209,771)')
print('L8/L9 rows for PCA   :', f'{len(data):,}', '(expect 100,643)')

# ---- normalise (as in 03_pca_weights) ----
scaler = MinMaxScaler()
norm = pd.DataFrame(scaler.fit_transform(data), columns=VARS, index=data.index)


def pc1_weights(frame, cols):
    """PCA on the given (already normalised) columns, n_components = all.
    Returns signed weights (LST-positive orientation), raw loadings and
    PC1 explained variance."""
    p = PCA(n_components=len(cols))
    p.fit(frame[cols].values)
    load = dict(zip(cols, p.components_[0]))
    if 'LST' in load and load['LST'] < 0:
        load = {k: -v for k, v in load.items()}
    tot = sum(abs(v) for v in load.values())
    w = {k: v / tot for k, v in load.items()}
    return w, load, p.explained_variance_ratio_[0]


# ---- 1. GATE -----------------------------------------------------------
r = data['NDVI'].corr(data['NDBI'])
w0, l0, ev0 = pc1_weights(norm, VARS)

gate = [
    ('n = 100,643',          len(data) == 100643),
    ('r(NDVI,NDBI) = -0.7361', round(r, 4) == -0.7361),
    ('PC1 = 62.02 %',        round(ev0 * 100, 2) == 62.02),
    ('w_LST = 0.344',        round(abs(w0['LST']), 3) == 0.344),
    ('w_NDBI = 0.316',       round(abs(w0['NDBI']), 3) == 0.316),
    ('w_NDVI = 0.333',       round(abs(w0['NDVI']), 3) == 0.333),
    ('w_MNDWI = 0.007',      round(abs(w0['NDWI']), 3) == 0.007),
]
print('\n=== CHECK: must reproduce 03_pca_weights ===')
for label, ok in gate:
    print(f'  {"PASS" if ok else "FAIL"}  {label}')
GATE_OK = all(ok for _, ok in gate)
print('GATE', 'PASSED' if GATE_OK else 'FAILED')
if not GATE_OK:
    raise RuntimeError('Gate failed: 03_pca_weights not reproduced. Nothing computed '
                       'or saved.')

# ---- 2. Fixed normalisation ranges (the MinMaxScaler's own fit) ----
ranges = pd.DataFrame({'variable': VARS,
                       'min': scaler.data_min_,
                       'max': scaler.data_max_})
print('\n=== FIXED RANGES (pooled L8/L9 sample, all cities, 2013-2024) ===')
for _, row in ranges.iterrows():
    print(f'  {row.variable:5s}  min {row["min"]:+.6f}   max {row["max"]:+.6f}')

# ---- 3. VARIANTS -------------------------------------------------------
results = []


def keep(name, w, ev, note):
    for k, v in w.items():
        results.append({'variant': name, 'variable': k, 'weight': v,
                        'PC1_var_explained': ev, 'note': note})


keep('V0_current', w0, ev0, 'LST, NDVI, NDBI, MNDWI; gate')

w1, l1, ev1 = pc1_weights(norm, ['LST', 'NDVI', 'NDBI'])
keep('V1_noMNDWI', w1, ev1, 'MNDWI dropped')

w2, l2, ev2 = pc1_weights(norm, ['LST', 'NDVI', 'NDWI'])
keep('V2_noNDBI', w2, ev2, 'NDBI dropped')

# V3: NDBI_norm regressed on NDVI_norm (OLS, pooled); keep the residual
b, a = np.polyfit(norm['NDVI'].values, norm['NDBI'].values, 1)
norm3 = norm.copy()
norm3['NDBIres'] = norm['NDBI'] - (a + b * norm['NDVI'])
r_check = norm3['NDBIres'].corr(norm3['NDVI'])
w3, l3, ev3 = pc1_weights(norm3, ['LST', 'NDVI', 'NDBIres', 'NDWI'])
keep('V3_NDBIorthNDVI', w3, ev3,
     f'NDBI_res = NDBI_n - ({a:.6f} + {b:.6f}*NDVI_n)')

keep('V4_LSTonly', {'LST': 1.0}, np.nan, 'no PCA')
keep('V5_equal', {'LST': 0.25, 'NDVI': -0.25, 'NDBI': 0.25, 'NDWI': -0.25},
     np.nan, 'no PCA; signs as Eq. 5')

print('\n=== V3 orthogonalisation (pooled, normalised space) ===')
print(f'  NDBI_n = {a:.6f} + {b:.6f} * NDVI_n   (OLS)')
print(f'  corr(NDBI_res, NDVI_n) = {r_check:.2e}   (must be ~0)')

wt = pd.DataFrame(results)
print('\n=== SIGNED PC1 WEIGHTS BY VARIANT (sum of |w| = 1) ===')
for v, g in wt.groupby('variant', sort=False):
    ev = g['PC1_var_explained'].iloc[0]
    evs = 'n/a' if pd.isna(ev) else f'{ev * 100:.2f} %'
    parts = '  '.join(f'{r.variable}={r.weight:+.3f}' for r in g.itertuples())
    print(f'  {v:16s} PC1 {evs:>8s} | {parts}')

print('\nSign check: LST and NDBI (or NDBI_res) should be +, NDVI and MNDWI -.')
print('If any sign differs from that, report it -- do not flip it by hand.')

# ---- 4. SAVE (new filenames; nothing existing is overwritten) ---------
ranges_path = os.path.join(FOLDER, 'fixed_normalisation_ranges.csv')
weights_path = os.path.join(FOLDER, 'utsi_variant_weights.csv')
ranges.to_csv(ranges_path, index=False)
wt.to_csv(weights_path, index=False)
with open(os.path.join(FOLDER, 'utsi_v3_orthogonalisation.txt'), 'w') as fh:
    fh.write(f'a={a!r}\nb={b!r}\n')
print('\nSaved:', ranges_path)
print('Saved:', weights_path)
print('Saved:', os.path.join(FOLDER, 'utsi_v3_orthogonalisation.txt'))
