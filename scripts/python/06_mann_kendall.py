# ==========================================================================
# 06_mann_kendall.py
# Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
# --------------------------------------------------------------------------
# Purpose : Annual means per region, Ljung-Box lag-1 test, and Mann-Kendall
#           trend test with Sen's slope; the Hamed-Rao variance correction
#           is used where lag-1 autocorrelation is significant. Also repeats
#           the tests without the year 2000.
# Input   : SUHI_Master_24yr_2000_2024_MNDWI_SCALED.csv (209,771 rows)
# Output  : Mann_Kendall_Results_AllCities_MNDWI_SCALED.csv,
#           Sensitivity_MK_No2000_MNDWI_SCALED.csv
# Used in : Table 3, Supplementary Table S1
# Run     : Google Colab; reads and writes Google Drive MyDrive/SUHI_outputs.
# ==========================================================================

LAB = {'NDWI': 'MNDWI'}   # display label only

# ── Mount Drive and install packages ──
from google.colab import drive
drive.mount('/content/drive', force_remount=True)

# pip install pymannkendall
# pip install statsmodels

print('Setup complete')

# ── Imports ──
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import pymannkendall as mk
from statsmodels.stats.diagnostic import acorr_ljungbox
import warnings, os
warnings.filterwarnings('ignore')

FOLDER = '/content/drive/MyDrive/SUHI_outputs'
print('Libraries imported')

# ── Load the master table ──
df = pd.read_csv(os.path.join(FOLDER, 'SUHI_Master_24yr_2000_2024_MNDWI_SCALED.csv'))
df['year'] = df['year'].astype(int)

print(f'Loaded {len(df):,} rows (SCALED)')
print(f'   Before the scaling correction the table had 209,807 rows; expected here: 209,771')
print(f'   Year range : {df.year.min()} – {df.year.max()}')
print(f'   Cities     : {sorted(df.city.unique())}')
print(f'   Variables  : LST, NDVI, NDBI, MNDWI (stored as column NDWI; Xu 2006, PROPERLY SCALED)')
print(f'   Null values: {df.isnull().sum().sum()}')

# ── Annual means ──
variables = ['LST', 'NDVI', 'NDBI', 'NDWI']
cities    = sorted(df['city'].unique())

annual = df.groupby(['city', 'year'])[variables].mean().reset_index()
annual = annual.sort_values(['city', 'year']).reset_index(drop=True)

print(f'\nAnnual means: {len(annual)} rows')
print(f'   Expected: {len(cities)} cities × 25 years = {len(cities)*25}')

# ── Mann-Kendall with Ljung-Box / Hamed-Rao selection ──
def run_mk_with_autocorr(series, variable, city):
    lb = acorr_ljungbox(series, lags=[1], return_df=True)
    lb_p = float(lb['lb_pvalue'].values[0])
    autocorr = lb_p < 0.05

    if autocorr:
        result = mk.hamed_rao_modification_test(series)
        method = 'Hamed-Rao'
    else:
        result = mk.original_test(series)
        method = 'Original MK'

    return {
        'city':           city,
        'variable':       variable,
        'lb_pvalue':      round(lb_p, 4),
        'autocorr':       autocorr,
        'method':         method,
        'MK_tau':         round(result.Tau, 4),
        'MK_pvalue':      round(result.p, 4),
        'significant':    'Yes' if result.p < 0.05 else 'No',
        'trend_direction':result.trend,
        'sens_slope':     round(result.slope, 6),
        'sens_intercept': round(result.intercept, 4),
        'n_years':        len(series)
    }

print('MK function with Ljung-Box + Hamed-Rao defined')

# ── Run for all regions and variables ──
print('\n' + '='*70)
print('MANN-KENDALL TREND ANALYSIS — SCALED DATA — ALL CITIES ALL VARIABLES')
print('='*70)

results_list = []

for city in cities:
    city_data = annual[annual['city'] == city].sort_values('year')
    print(f'\n--- {city} ---')
    for var in variables:
        res = run_mk_with_autocorr(city_data[var].values, var, city)
        results_list.append(res)
        sig_flag = 'SIGNIFICANT' if res['significant'] == 'Yes' else 'not significant'
        print(f'  {LAB.get(var, var):5s}: τ={res["MK_tau"]:+.3f}  p={res["MK_pvalue"]:.4f}  '
              f'slope={res["sens_slope"]:+.6f}/yr  '
              f'[{res["method"]}]  {sig_flag}')

results_df = pd.DataFrame(results_list)

# ── Significance flags before the reflectance scaling correction, for comparison ──
print('\n' + '='*70)
print('COMPARISON: significance flags, scaled reflectance vs. raw DN')
print('='*70)
print('Flags that differ are marked below.')

significance_before_scaling = {
    ('Chittoor', 'LST'):  'Yes', ('Chittoor', 'NDVI'): 'Yes',
    ('Chittoor', 'NDBI'): 'Yes', ('Chittoor', 'NDWI'): 'No',
    ('Puttur', 'LST'):    'Yes', ('Puttur', 'NDVI'):   'Yes',
    ('Puttur', 'NDBI'):   'Yes', ('Puttur', 'NDWI'):   'No',
    ('Tirupati', 'LST'):  'No',  ('Tirupati', 'NDVI'): 'Yes',
    ('Tirupati', 'NDBI'): 'Yes', ('Tirupati', 'NDWI'): 'No',
}

for _, row in results_df.iterrows():
    key = (row.city, row.variable)
    orig_sig = significance_before_scaling.get(key, 'UNKNOWN')
    new_sig = row.significant
    flag = 'FLIPPED' if orig_sig != new_sig else 'same'
    print(f'  {row.city:10s} {LAB.get(row.variable, row.variable):5s}: raw DN={orig_sig:3s} -> '
          f'scaled={new_sig:3s}  {flag}')

# ── Autocorrelation summary ──
print('\n' + '='*70)
print('AUTOCORRELATION SUMMARY (Ljung-Box lag-1) — SCALED DATA')
print('='*70)
print(f'{"City":10s} {"Variable":6s} {"LB p-value":12s} '
      f'{"Autocorr?":12s} {"Method used"}')
print('-'*60)
for _, row in results_df.iterrows():
    print(f'{row.city:10s} {LAB.get(row.variable, row.variable):6s} {row.lb_pvalue:12.4f} '
          f'{str(row["autocorr"]):12s} {row.method}')

# ── LST mean by sensor era ──
print('\n' + '='*70)
print('SENSOR ERA CHECK — LST MEAN BY ERA (SCALED — LST unaffected by fix)')
print('='*70)
era = df.groupby(['city', 'sensorGen'])['LST'].agg(
    ['mean', 'std', 'count']).reset_index()
era.columns = ['city', 'sensor_era', 'LST_mean', 'LST_std', 'n_pixels']
era[['LST_mean', 'LST_std']] = era[['LST_mean', 'LST_std']].round(2)
print(era.to_string(index=False))
print('(LST does not depend on the reflectance scaling.)')

# ── Save results ──
out_csv = os.path.join(FOLDER, 'Mann_Kendall_Results_AllCities_MNDWI_SCALED.csv')
results_df.to_csv(out_csv, index=False)
print(f'\nResults CSV: {out_csv}')

# ── Sensitivity: exclude the year 2000 ──
print('\n' + '='*70)
print('SENSITIVITY CHECK — MK WITHOUT YEAR 2000 (LST only, SCALED)')
print('='*70)

annual_no2000 = annual[annual['year'] > 2000]
sens_results  = []

for city in cities:
    city_data = annual_no2000[
        annual_no2000['city'] == city].sort_values('year')
    res = run_mk_with_autocorr(city_data['LST'].values, 'LST_excl2000', city)
    sens_results.append(res)
    print(f'{city}: τ={res["MK_tau"]:+.3f}  p={res["MK_pvalue"]:.4f}  '
          f'slope={res["sens_slope"]:+.4f}°C/yr  [{res["method"]}]')

sens_df   = pd.DataFrame(sens_results)
sens_path = os.path.join(FOLDER, 'Sensitivity_MK_No2000_MNDWI_SCALED.csv')
sens_df.to_csv(sens_path, index=False)
print(f'\nSensitivity results: {sens_path}')

# ── Summary for Table 3 ──
print('\n' + '='*70)
print('TABLE 3 VALUES')
print('='*70)

for city in cities:
    print(f'\n{city}:')
    for var in variables:
        r = results_df[(results_df['city']==city) &
                       (results_df['variable']==var)].iloc[0]
        print(f'  {LAB.get(var, var):5s}: τ={r["MK_tau"]:+.3f}  p={r["MK_pvalue"]:.4f}  '
              f'sig={r["significant"]:3s}  slope={r["sens_slope"]:+.6f}/yr  '
              f'[{r["method"]}]')

print('\n' + '='*70)
print('MANN-KENDALL COMPLETE')
print('='*70)
print(f'Results CSV : {out_csv}')
print(f'Sensitivity : {sens_path}')
