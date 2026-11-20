# ==========================================================================
# 09_within_era_mann_kendall.py
# Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
# --------------------------------------------------------------------------
# Purpose : Mann-Kendall tests within each sensor era separately (Landsat
#           5/7, 2000-2012; Landsat 8/9, 2013-2024), after checking that the
#           full-series tau values reproduce 06. Each era has only 11-13
#           annual values, so the tests have low power.
# Input   : SUHI_Master_24yr_2000_2024_MNDWI_SCALED.csv (209,771 rows)
# Output  : within_era_mann_kendall.csv
# Used in : Table 4, Section 4.1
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

# --- Full-series gate values ---
EXPECTED = {
 ('Chittoor','LST'):(-0.3333, 0.0208), ('Chittoor','NDVI'):(0.3867, 0.0072),
 ('Chittoor','NDBI'):(-0.2800, 0.0526), ('Chittoor','NDWI'):(-0.3533, 0.0142),
 ('Puttur','LST'):(-0.3667, 0.0109),   ('Puttur','NDVI'):(0.5400, 0.0000),
 ('Puttur','NDBI'):(-0.5400, 0.0002),  ('Puttur','NDWI'):(-0.1267, 0.3875),
 ('Tirupati','LST'):(-0.2246, 0.1303), ('Tirupati','NDVI'):(0.3188, 0.0309),
 ('Tirupati','NDBI'):(-0.3841, 0.0092),('Tirupati','NDWI'):(-0.0435, 0.8473),
}
TOL_TAU = 0.002

# --- Load and prepare ---
df = pd.read_csv(MASTER)
print('Master CSV rows:', len(df), '| columns:', list(df.columns))

def pick(cands):
    for c in cands:
        if c in df.columns: return c
    raise KeyError('None of %s found' % cands)

CITY = pick(['city','City']); YEAR = pick(['year','Year'])
ERA  = pick(['sensorGen','sensor_era','Sensor_era','era'])
VARS = ['LST','NDVI','NDBI','NDWI']
LAB = {'NDWI': 'MNDWI'}   # display label only; the data column NDWI holds MNDWI (Xu 2006)
assert all(v in df.columns for v in VARS), 'Missing variable columns'

# Annual means per city
ann = df.groupby([CITY, YEAR])[VARS].mean().reset_index().sort_values([CITY, YEAR])
print('Annual-mean rows:', len(ann))

# Attach era label to annual means: majority era per (city, year) from pixel data
era_mode = df.groupby([CITY, YEAR])[ERA].agg(lambda x: x.mode().iloc[0]).reset_index()
era_mode.rename(columns={ERA: 'era_label'}, inplace=True)
ann = ann.merge(era_mode, on=[CITY, YEAR], how='left')
print('\nEra labels per city:')
print(ann.groupby([CITY, 'era_label'])[YEAR].agg(['count','min','max']).to_string())

# Identify boundary year per city (first year of L8/L9 era)
cities = sorted(ann[CITY].unique())
boundary = {}
for c in cities:
    l8_years = ann.loc[(ann[CITY] == c) & (ann['era_label'].str.contains('L8|L9', case=False, na=False)), YEAR]
    boundary[c] = int(l8_years.min()) if len(l8_years) > 0 else None
    print(f'  {c}: L8/L9 era starts at {boundary[c]}')

# =====================================================================
# GATE CHECK
# =====================================================================
print('\n' + '='*60)
print('GATE CHECK: full-series tau reproduction')
print('='*60)

def run_mk(x):
    """Run MK with Ljung-Box decision for Hamed-Rao, return dict."""
    x = np.asarray(x, float)
    n = len(x)
    if n < 4:
        return dict(n=n, tau=np.nan, p=np.nan, slope=np.nan, method='too_short',
                    lb_p=np.nan, acf1=np.nan, significant=None)
    o = mk.original_test(x)
    lb = acorr_ljungbox(x, lags=[1], return_df=True)['lb_pvalue'].iloc[0]
    acf1 = acf(x, nlags=1, fft=False)[1]
    if lb < 0.05:
        try:
            h = mk.hamed_rao_modification_test(x)
            p_rep = h.p
            method = 'Hamed-Rao'
        except Exception:
            p_rep = o.p
            method = 'Original (HR failed)'
    else:
        p_rep = o.p
        method = 'Original'
    sig = p_rep < 0.05 if not np.isnan(p_rep) else None
    return dict(n=n, tau=o.Tau, p=p_rep, p_orig=o.p, slope=o.slope,
                method=method, lb_p=lb, acf1=acf1, significant=sig)

gate_ok = 0
for (city, var), (exp_tau, exp_p) in EXPECTED.items():
    x = ann.loc[ann[CITY] == city, var].values
    r = run_mk(x)
    match = abs(r['tau'] - exp_tau) <= TOL_TAU
    gate_ok += match
    flag = 'OK' if match else 'MISMATCH'
    print(f'  {city:10s} {LAB.get(var, var):5s} tau={r["tau"]:+.4f} (exp {exp_tau:+.4f})  [{flag}]')

if gate_ok == 12:
    print('\nGATE PASSED — all 12 full-series tau values reproduce 06_mann_kendall and 08_autocorrelation_hamed_rao.')
else:
    print(f'\nGATE FAILED ({gate_ok}/12). DO NOT USE within-era results.')
    print('Compare with the output of 06_mann_kendall.')
    # Continue, but flag the mismatch.

# =====================================================================
# WITHIN-ERA MANN-KENDALL
# =====================================================================
print('\n' + '='*60)
print('WITHIN-ERA MANN-KENDALL TRENDS')
print('='*60)

rows = []
for city in cities:
    ca = ann[ann[CITY] == city].copy()
    by = boundary[city]
    if by is None:
        print(f'  {city}: no L8/L9 era found, skipping')
        continue

    era1 = ca[ca[YEAR] < by].sort_values(YEAR)   # L5/L7 era
    era2 = ca[ca[YEAR] >= by].sort_values(YEAR)   # L8/L9 era

    for var in VARS:
        for era_name, era_df, yr_range in [
            ('L5_L7', era1, f'{int(era1[YEAR].min())}–{int(era1[YEAR].max())}'),
            ('L8_L9', era2, f'{int(era2[YEAR].min())}–{int(era2[YEAR].max())}'),
        ]:
            x = era_df[var].values
            r = run_mk(x)
            r.update(city=city, variable=var, era=era_name, years=yr_range)
            rows.append(r)

            sig_str = 'Yes' if r['significant'] else ('No' if r['significant'] is not None else 'N/A')
            print(f'  {city:10s} {LAB.get(var, var):5s} {era_name:5s} ({yr_range:11s})  '
                  f'n={r["n"]:2d}  tau={r["tau"]:+.4f}  p={r["p"]:.4f}  '
                  f'slope={r["slope"]:+.6f}  [{r["method"]:12s}]  sig={sig_str}')

res = pd.DataFrame(rows)

# =====================================================================
# DIRECTION CONSISTENCY CHECK
# =====================================================================
print('\n' + '='*60)
print('DIRECTION CONSISTENCY ACROSS ERAS')
print('='*60)

for city in cities:
    for var in VARS:
        e1 = res[(res.city == city) & (res.variable == var) & (res.era == 'L5_L7')]
        e2 = res[(res.city == city) & (res.variable == var) & (res.era == 'L8_L9')]
        if len(e1) == 0 or len(e2) == 0:
            continue
        t1, t2 = e1.iloc[0]['tau'], e2.iloc[0]['tau']
        s1, s2 = e1.iloc[0]['slope'], e2.iloc[0]['slope']
        same_dir = (t1 > 0 and t2 > 0) or (t1 < 0 and t2 < 0) or (t1 == 0 or t2 == 0)
        flag = 'SAME' if same_dir else 'OPPOSITE'
        # Compare with full-series expected
        exp_tau = EXPECTED.get((city, var), (None,))[0]
        print(f'  {city:10s} {LAB.get(var, var):5s} L5/L7 tau={t1:+.4f} slope={s1:+.6f}  |  '
              f'L8/L9 tau={t2:+.4f} slope={s2:+.6f}  |  '
              f'direction: {flag}  |  full-series tau={exp_tau:+.4f}')

# =====================================================================
# SUMMARY TABLE
# =====================================================================
print('\n' + '='*60)
print('SUMMARY TABLE')
print('='*60)

table = res[['city','variable','era','years','n','tau','p','slope','method','significant','lb_p','acf1']].copy()
table = table.round({'tau':4,'p':4,'slope':6,'lb_p':4,'acf1':4})
pd.set_option('display.width', 220)
pd.set_option('display.max_columns', 15)
table['variable'] = table['variable'].replace(LAB)   # label only
print(table.to_string(index=False))

# Save CSV
OUT = '/content/drive/MyDrive/SUHI_outputs/within_era_mann_kendall.csv'
table.to_csv(OUT, index=False)
print('\nSaved:', OUT)

# =====================================================================
# LOW-POWER CAVEAT
# =====================================================================
print('\n' + '='*60)
print('LOW-POWER CAVEAT')
print('='*60)
for city in cities:
    for era_name in ['L5_L7','L8_L9']:
        sub = res[(res.city == city) & (res.era == era_name)]
        if len(sub) > 0:
            n = sub.iloc[0]['n']
            # MK critical n for alpha=0.05 is roughly 10 for tau=1.0,
            # but for realistic tau (0.3-0.5) power is very low at n<15
            print(f'  {city:10s} {era_name:5s}  n={n:2d}  '
                  f'{"(adequate for strong trends)" if n >= 15 else "(LOW POWER: non-significance is inconclusive)"}')

print('\n--- within-era tests complete ---')
