# ==========================================================================
# 11_segmented_regression.py
# Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
# --------------------------------------------------------------------------
# Purpose : Segmented regression of each annual series: (A) a level shift
#           at the sensor-era boundary with a linear trend (OLS and
#           Newey-West lag-1 p); (B) unknown-breakpoint scans with
#           permutation sup-F p-values (seed 42, 5000 permutations).
#           n = 24-25 per series, so power is low.
# Input   : SUHI_Master_24yr_2000_2024_MNDWI_SCALED.csv (209,771 rows)
# Output  : segmented_regression.csv
# Used in : Section 4.1
# Run     : Google Colab; reads and writes Google Drive MyDrive/SUHI_outputs.
# ==========================================================================

import sys, subprocess
subprocess.run([sys.executable, '-m', 'pip', 'install', '-q', 'pymannkendall'], check=False)
import numpy as np, pandas as pd, pymannkendall as mk
import statsmodels.api as sm
from google.colab import drive
drive.mount('/content/drive')

MASTER = '/content/drive/MyDrive/SUHI_outputs/SUHI_Master_24yr_2000_2024_MNDWI_SCALED.csv'
OUT    = '/content/drive/MyDrive/SUHI_outputs/segmented_regression.csv'
EXPECTED_TAU = {
 ('Chittoor','LST'):-0.3333, ('Chittoor','NDVI'):0.3867, ('Chittoor','NDBI'):-0.2800, ('Chittoor','NDWI'):-0.3533,
 ('Puttur','LST'):-0.3667,   ('Puttur','NDVI'):0.5400,   ('Puttur','NDBI'):-0.5400,   ('Puttur','NDWI'):-0.1267,
 ('Tirupati','LST'):-0.2246, ('Tirupati','NDVI'):0.3188, ('Tirupati','NDBI'):-0.3841, ('Tirupati','NDWI'):-0.0435,
}
N_PERM, SEED, MIN_SEG = 5000, 42, 5

df = pd.read_csv(MASTER); print('rows:', len(df), '| columns:', list(df.columns))
def pick(cands):
    for c in cands:
        if c in df.columns: return c
    raise KeyError('None of %s found in columns %s' % (cands, list(df.columns)))
CITY = pick(['city','City']); YEAR = pick(['year','Year']); ERA = pick(['sensorGen','sensor_era','Sensor_era','era'])
VARS = [v for v in ['LST','NDVI','NDBI','NDWI'] if v in df.columns]; assert len(VARS) == 4
ann = df.groupby([CITY, YEAR])[VARS].mean().reset_index().sort_values([CITY, YEAR])

# Sensor-era boundary derived from the data (label-independent): the first year whose
# modal era label differs from the 2000 label. Must be a single clean switch.
boundary = {}
for c, g in df.groupby(CITY):
    lab = g.groupby(YEAR)[ERA].agg(lambda s: s.mode().iat[0]).sort_index()
    first = lab.iloc[0]; changed = lab[lab != first]
    assert len(changed) > 0 and lab.loc[changed.index[0]:].nunique() == 1 and lab.loc[:changed.index[0]].iloc[:-1].nunique() == 1, \
        'Era label does not switch cleanly for %s: %s' % (c, lab.to_dict())
    boundary[c] = int(changed.index[0])
print('Era labels in column %s:' % ERA, sorted(df[ERA].astype(str).unique()))
print('Era boundary years (first year with the later-era label):', boundary)

def design(t, kind, bp=None):
    cols = [np.ones_like(t), t]
    if kind == 'step':  cols.append((t >= bp).astype(float))
    if kind == 'hinge': cols.append(np.maximum(0.0, t - bp))
    return np.column_stack(cols)

def scan(t, y, kind, rng):
    cand = [b for b in t if (t < b).sum() >= MIN_SEG and (t >= b).sum() >= MIN_SEG]
    X0 = design(t, 'none'); H0 = X0 @ np.linalg.pinv(X0)
    fit0 = H0 @ y; res0 = y - fit0
    Hs = {b: design(t, kind, b) @ np.linalg.pinv(design(t, kind, b)) for b in cand}
    def F_all(yv):
        s0 = ((yv - yv @ H0) ** 2).sum(axis=-1)
        out = []
        for b in cand:
            s1 = ((yv - yv @ Hs[b]) ** 2).sum(axis=-1)          # H symmetric
            out.append((s0 - s1) / (s1 / (len(t) - 3)))
        return np.array(out)
    Fo = F_all(y); i = int(np.argmax(Fo)); F_obs = Fo[i]; b_best = cand[i]
    perm = fit0[None, :] + np.array([rng.permutation(res0) for _ in range(N_PERM)])
    Fp = F_all(perm).max(axis=0)
    return b_best, float(F_obs), float((Fp >= F_obs).mean())

rng = np.random.default_rng(SEED)
rows, gate_bad = [], 0
for city in ['Chittoor','Puttur','Tirupati']:
    g = ann[ann[CITY] == city]
    t = g[YEAR].values.astype(float)
    for var in VARS:
        y = g[var].values.astype(float)
        tau = mk.original_test(y).Tau
        if abs(tau - EXPECTED_TAU[(city, var)]) > 0.002: gate_bad += 1; print('GATE MISMATCH', city, var, tau)
        B = boundary[city]
        X0 = sm.add_constant(t); m0 = sm.OLS(y, X0).fit()
        Xs = np.column_stack([np.ones_like(t), t, (t >= B).astype(float)])
        ms = sm.OLS(y, Xs).fit(); mh = sm.OLS(y, Xs).fit(cov_type='HAC', cov_kwds={'maxlags': 1})
        ci = ms.conf_int()[2]
        bs, Fs, ps = scan(t, y, 'step', rng); bh, Fh, ph = scan(t, y, 'hinge', rng)
        rows.append(dict(city=city, variable=var, n=len(y), era_boundary=B,
            step_at_boundary=ms.params[2], ci95_lo=ci[0], ci95_hi=ci[1],
            p_step_ols=ms.pvalues[2], p_step_hac=mh.pvalues[2], dAIC_step_vs_linear=ms.aic - m0.aic,
            best_step_year=bs, supF_step=Fs, p_perm_step=ps,
            best_hinge_year=bh, supF_hinge=Fh, p_perm_hinge=ph))
out = pd.DataFrame(rows).round(4)
print('\nGATE:', 'PASSED (all 12 tau match 06_mann_kendall)' if gate_bad == 0 else 'FAILED (%d mismatches) - DO NOT USE' % gate_bad)
pd.set_option('display.width', 250); pd.set_option('display.max_columns', 30)
out['variable'] = out['variable'].replace({'NDWI': 'MNDWI'})   # label only; the data column NDWI holds MNDWI
print(out.to_string(index=False)); out.to_csv(OUT, index=False); print('\nSaved:', OUT)
