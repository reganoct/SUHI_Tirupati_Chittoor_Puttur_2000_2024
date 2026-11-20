# ==========================================================================
# 08_autocorrelation_hamed_rao.py
# Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
# --------------------------------------------------------------------------
# Purpose : Per series: lag-1 autocorrelation, Ljung-Box p, whether the
#           Hamed-Rao correction applies, and the original and corrected
#           Mann-Kendall p-values. The first block checks that tau and p
#           reproduce 06.
# Input   : SUHI_Master_24yr_2000_2024_MNDWI_SCALED.csv (209,771 rows)
# Output  : autocorrelation_hamed_rao.csv
# Used in : Supplementary Table S6
# Run     : Google Colab; reads and writes Google Drive MyDrive/SUHI_outputs.
# ==========================================================================

import sys, subprocess
subprocess.run([sys.executable, '-m', 'pip', 'install', '-q', 'pymannkendall'], check=False)
import numpy as np, pandas as pd, pymannkendall as mk
from statsmodels.stats.diagnostic import acorr_ljungbox
from statsmodels.tsa.stattools import acf
from google.colab import drive
drive.mount('/content/drive')

MASTER = '/content/drive/MyDrive/SUHI_outputs/SUHI_Master_24yr_2000_2024_MNDWI_SCALED.csv'
OUT    = '/content/drive/MyDrive/SUHI_outputs/autocorrelation_hamed_rao.csv'

EXPECTED = {
 ('Chittoor','LST'):(-0.3333,0.0208,0.4454), ('Chittoor','NDVI'):(0.3867,0.0072,0.0120),
 ('Chittoor','NDBI'):(-0.2800,0.0526,0.4982), ('Chittoor','NDWI'):(-0.3533,0.0142,0.2072),
 ('Puttur','LST'):(-0.3667,0.0109,0.9548),   ('Puttur','NDVI'):(0.5400,0.0000,0.0109),
 ('Puttur','NDBI'):(-0.5400,0.0002,0.2343),  ('Puttur','NDWI'):(-0.1267,0.3875,0.1239),
 ('Tirupati','LST'):(-0.2246,0.1303,0.2795), ('Tirupati','NDVI'):(0.3188,0.0309,0.0919),
 ('Tirupati','NDBI'):(-0.3841,0.0092,0.2002),('Tirupati','NDWI'):(-0.0435,0.8473,0.0081),
}
TOL_TAU, TOL_P = 0.002, 0.0006

df = pd.read_csv(MASTER)
print('rows:', len(df), '| columns:', list(df.columns))   # expect 209,771 rows
def pick(cands):
    for c in cands:
        if c in df.columns: return c
    raise KeyError('None of %s found in columns %s' % (cands, list(df.columns)))
CITY = pick(['city','City']); YEAR = pick(['year','Year'])
VARS = [v for v in ['LST','NDVI','NDBI','NDWI'] if v in df.columns]
assert len(VARS) == 4, 'Expected LST, NDVI, NDBI, NDWI columns; found %s' % VARS

ann = df.groupby([CITY, YEAR])[VARS].mean().reset_index().sort_values([CITY, YEAR])
print('annual-mean rows:', len(ann), '(expected 74)')
print(ann.groupby(CITY)[YEAR].agg(['count','min','max']))

def series_stats(x):
    x = np.asarray(x, float); n = len(x); t = np.arange(n)
    o = mk.original_test(x); h = mk.hamed_rao_modification_test(x)
    resid = x - (o.slope * t + o.intercept)
    out = dict(n=n, tau=o.Tau, p_original=o.p, p_hamed_rao=h.p, sen_slope=o.slope)
    for name, s in (('raw', x), ('detrended', resid)):
        out['lb_' + name]   = acorr_ljungbox(s, lags=[1], return_df=True)['lb_pvalue'].iloc[0]
        out['acf1_' + name] = acf(s, nlags=1, fft=False)[1]
    return out

rows = []
for (city, var), exp in EXPECTED.items():
    x = ann.loc[ann[CITY] == city, var].values
    r = series_stats(x); r.update(city=city, variable=var); rows.append(r)
res = pd.DataFrame(rows)

def gate(variant):
    ok = 0; detail = []
    for _, r in res.iterrows():
        e_tau, e_p, e_lb = EXPECTED[(r.city, r.variable)]
        lb = r['lb_' + variant]
        p_rep = r.p_hamed_rao if lb < 0.05 else r.p_original
        good = (abs(r.tau - e_tau) <= TOL_TAU and abs(p_rep - e_p) <= TOL_P and abs(lb - e_lb) <= TOL_P)
        ok += good
        detail.append((r.city, r.variable, good, round(r.tau - e_tau, 4), round(p_rep - e_p, 4), round(lb - e_lb, 4)))
    return ok, detail

best = None
for v in ('raw', 'detrended'):
    ok, detail = gate(v); print('\nGate variant "%s": %d / 12 series reproduce 06_mann_kendall' % (v, ok))
    if best is None or ok > best[1]: best = (v, ok, detail)
variant, ok, detail = best
print('\nBest-matching Ljung-Box input:', variant)
for d in detail:
    if not d[2]: print('  MISMATCH', d)
print('GATE PASSED - table below reproduces 06_mann_kendall' if ok == 12 else
      'GATE FAILED - DO NOT USE THIS TABLE.')

res['ljung_box_p'] = res['lb_' + variant]; res['lag1_acf'] = res['acf1_' + variant]
res['HR_applied'] = np.where(res.ljung_box_p < 0.05, 'Yes', 'No')
res['p_reported'] = np.where(res.HR_applied == 'Yes', res.p_hamed_rao, res.p_original)
table = res[['city','variable','n','lag1_acf','ljung_box_p','HR_applied','p_original','p_hamed_rao','p_reported','tau','sen_slope']].round(4)
table['variable'] = table['variable'].replace({'NDWI': 'MNDWI'})   # label only; the data column NDWI holds MNDWI
pd.set_option('display.width', 200)
print('\n=== AUTOCORRELATION TABLE (Ljung-Box input = %s) ===' % variant); print(table.to_string(index=False))
table.to_csv(OUT, index=False); print('\nSaved:', OUT)


for city, var in [('Chittoor','NDVI'),('Puttur','NDVI'),('Tirupati','NDWI')]:
    x = ann.loc[ann[CITY]==city, var].values
    o, h = mk.original_test(x), mk.hamed_rao_modification_test(x)
    print(city, 'MNDWI' if var=='NDWI' else var, 'p_orig=%.6f p_HR=%.6f var_s ratio (HR/orig)=%.4f' % (o.p, h.p, h.var_s/o.var_s))
