# ==========================================================================
# 12_sensitivity_exclusions.py
# Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
# --------------------------------------------------------------------------
# Purpose : Repeats the Table 3 trend tests after removing the anomalous
#           city-years (year 2000 in all regions, Puttur 2005, Chittoor and
#           Puttur 2013; Chittoor 2018 in separate scenarios). Uses the
#           Ljung-Box -> Hamed-Rao rule and reports Sen's slope against the
#           actual years as well as the index.
# Input   : SUHI_Master_24yr_2000_2024_MNDWI_SCALED.csv (209,771 rows)
# Output  : sensitivity_exclusions.csv
# Used in : Supplementary Table S5
# Run     : Google Colab; reads and writes Google Drive MyDrive/SUHI_outputs.
# ==========================================================================

from google.colab import drive
drive.mount('/content/drive', force_remount=True)

import subprocess, sys
try:
    import pymannkendall as mk
except ImportError:
    subprocess.run([sys.executable, '-m', 'pip', 'install', '-q',
                    'pymannkendall'], check=True)
    import pymannkendall as mk

import pandas as pd
import numpy as np
import os
import glob
import itertools

pd.set_option('display.width', 250)
pd.set_option('display.max_columns', 60)

# ── I/O ──────────────────────────────────────────────────────────────────────
FOLDER  = '/content/drive/MyDrive/SUHI_outputs'
CSV_OUT = os.path.join(FOLDER, 'sensitivity_exclusions.csv')

MASTER_CSV    = None
EXPECTED_ROWS = 209771
EXPECTED_N    = {'Chittoor': 25, 'Puttur': 25, 'Tirupati': 24}
REQ_COLS      = {'city', 'year', 'sensorGen', 'LST', 'NDVI', 'NDBI'}
CITIES        = ['Tirupati', 'Chittoor', 'Puttur']
VARIABLES     = ['LST', 'NDVI', 'NDBI']
ALPHA         = 0.05        # significance level
ALPHA_LB      = 0.05        # Ljung-Box threshold for applying Hamed-Rao

# Table 3 reference: (tau, index-based Sen slope)
TABLE3_REF = {
    ('LST',  'Tirupati'): (-0.225, -0.141757),
    ('LST',  'Chittoor'): (-0.333, -0.228254),
    ('LST',  'Puttur'):   (-0.367, -0.261589),
    ('NDVI', 'Tirupati'): (+0.319, +0.004500),
    ('NDVI', 'Chittoor'): (+0.387, +0.005885),
    ('NDVI', 'Puttur'):   (+0.540, +0.005876),
    ('NDBI', 'Tirupati'): (-0.384, -0.003280),
    ('NDBI', 'Chittoor'): (-0.280, -0.002604),
    ('NDBI', 'Puttur'):   (-0.540, -0.004082),
}

# Documented Table 3 FINAL p values (soft check on the LB -> HR rule).
# Puttur NDVI is documented as "<0.0001"; encoded as None = "below 1e-4".
TABLE3_PFINAL = {
    ('LST',  'Tirupati'): 0.1303,
    ('LST',  'Chittoor'): 0.0208,
    ('LST',  'Puttur'):   0.0109,
    ('NDVI', 'Tirupati'): 0.0309,
    ('NDVI', 'Chittoor'): 0.0072,
    ('NDVI', 'Puttur'):   None,
    ('NDBI', 'Tirupati'): 0.0092,
    ('NDBI', 'Chittoor'): 0.0526,
    ('NDBI', 'Puttur'):   0.0002,
}

# ── exclusion sets ───────────────────────────────────────────────────────────
DROP_2000     = [('Tirupati', 2000), ('Chittoor', 2000), ('Puttur', 2000)]
DROP_2013     = [('Chittoor', 2013), ('Puttur', 2013)]   # Tirupati 2013 absent
DROP_PUT2005  = [('Puttur', 2005)]
DROP_CHI2018  = [('Chittoor', 2018)]                     # candidate, unverified

CONFIRMED = DROP_2000 + DROP_2013 + DROP_PUT2005
WITH_CAND = CONFIRMED + DROP_CHI2018

SCENARIOS = {
    'S0_reference':        {'drop': [],           'vars': VARIABLES},
    'S1_drop2000':         {'drop': DROP_2000,    'vars': VARIABLES},
    'S2_drop2013':         {'drop': DROP_2013,    'vars': VARIABLES},
    'S3_dropPut2005':      {'drop': DROP_PUT2005, 'vars': VARIABLES},
    'S3b_dropChi2018':     {'drop': DROP_CHI2018, 'vars': VARIABLES},
    'S4a_confirmed_LST':   {'drop': CONFIRMED,    'vars': ['LST']},
    'S4b_confirmed_all':   {'drop': CONFIRMED,    'vars': VARIABLES},
    'S5a_withCand_LST':    {'drop': WITH_CAND,    'vars': ['LST']},
    'S5b_withCand_all':    {'drop': WITH_CAND,    'vars': VARIABLES},
}


class GateFailed(Exception):
    pass


# ══ loader (same block as the Fig 2 / Fig 3 scripts) ════════════════════════
def find_master_csv():
    if MASTER_CSV:
        return MASTER_CSV
    patterns = [os.path.join(FOLDER, '**', '*.csv'),
                '/content/drive/MyDrive/*.csv']
    seen, cands = set(), []
    for pat in patterns:
        for p in glob.glob(pat, recursive=True):
            if p in seen:
                continue
            seen.add(p)
            try:
                cols = set(pd.read_csv(p, nrows=0).columns)
            except Exception:
                continue
            if REQ_COLS.issubset(cols):
                cands.append((p, len(pd.read_csv(p, usecols=['city']))))
    good = [p for p, n in cands if n == EXPECTED_ROWS]
    if len(good) == 1:
        return good[0]
    for p, n in cands:
        print(f'   {n:>9,}  {p}')
    raise GateFailed(f'Expected one CSV with {EXPECTED_ROWS:,} rows; '
                     f'found {len(good)}.')


def load_annual_means():
    path = find_master_csv()
    raw = pd.read_csv(path)
    print(f'Using: {path}')
    print(f'  rows = {len(raw):,} (expected {EXPECTED_ROWS:,})')
    ann = (raw.groupby(['city', 'year'], as_index=False)[VARIABLES].mean()
              .sort_values(['city', 'year']).reset_index(drop=True))
    ann['year'] = ann['year'].astype(int)
    counts = ann.groupby('city').size().to_dict()
    print(f'  annual city-means: {counts} (expected {EXPECTED_N})')
    if counts != EXPECTED_N:
        raise GateFailed('Annual-mean counts differ from 06_mann_kendall.')
    return ann


# ── statistics ───────────────────────────────────────────────────────────────
def sen_slope_per_year(years, values):
    """Theil-Sen slope from actual year differences (correct across gaps)."""
    years = np.asarray(years, float)
    values = np.asarray(values, float)
    sl = [(values[j] - values[i]) / (years[j] - years[i])
          for i, j in itertools.combinations(range(len(values)), 2)
          if years[j] != years[i]]
    return float(np.median(sl)) if sl else np.nan


def lag1_acf(x):
    x = np.asarray(x, float)
    x = x - x.mean()
    d = np.sum(x ** 2)
    if len(x) < 3 or d == 0:
        return np.nan
    return float(np.sum(x[:-1] * x[1:]) / d)


def ljung_box_p(x, lag=1):
    try:
        from statsmodels.stats.diagnostic import acorr_ljungbox
        r = acorr_ljungbox(np.asarray(x, float), lags=[lag], return_df=True)
        return float(r['lb_pvalue'].iloc[0])
    except Exception as e:
        print(f'   (Ljung-Box unavailable: {e})')
        return np.nan


def analyse(years, values):
    """Return the full statistic set under the documented rule."""
    r_o = mk.original_test(values)
    try:
        p_hr = float(mk.hamed_rao_modification_test(values).p)
    except Exception:
        p_hr = np.nan

    lb = ljung_box_p(values, 1)
    # Significance rule: Hamed-Rao p where Ljung-Box is significant and the
    # Hamed-Rao p is computable (Puttur NDBI returns NaN); otherwise the original p.
    hr_used = (not np.isnan(lb)) and (lb < ALPHA_LB) and (not np.isnan(p_hr))
    p_final = p_hr if hr_used else r_o.p

    return dict(
        n=len(values),
        tau=r_o.Tau,
        p_orig=r_o.p,
        p_hr=p_hr,
        lb_p=lb,
        acf1=lag1_acf(values),
        hr_used=hr_used,
        p_final=p_final,
        slope_idx=r_o.slope,                               # Table 3 method
        slope_yr=sen_slope_per_year(years, values),
        sig=('sig' if p_final < ALPHA else 'n.s.'),
        sig_orig=('sig' if r_o.p < ALPHA else 'n.s.'),
    )


# ── load ─────────────────────────────────────────────────────────────────────
print('=' * 86)
print('Table 3 exclusion sensitivity test')
print('=' * 86)
ann = load_annual_means()

# ── hard gate: tau + index slope vs Table 3 ──────────────────────────────────
print('\nHARD GATE -- S0 must reproduce Table 3 tau and index-based slope:')
bad = 0
S0 = {}
for var in VARIABLES:
    for city in CITIES:
        s = ann[ann['city'] == city].sort_values('year')
        res = analyse(s['year'].values, s[var].values)
        S0[(var, city)] = res
        t_ref, s_ref = TABLE3_REF[(var, city)]
        ok = (abs(res['tau'] - t_ref) <= 0.0015 and
              abs(res['slope_idx'] - s_ref) <= max(1e-6, 0.005 * abs(s_ref)))
        bad += (not ok)
        print(f'   {var:5s} {city:9s} tau {res["tau"]:+.4f} vs {t_ref:+.3f} | '
              f'slope_idx {res["slope_idx"]:+.6f} vs {s_ref:+.6f}  '
              f'{"ok" if ok else "FAIL"}')
if bad:
    raise GateFailed(f'{bad} series do not match Table 3 -- stopping.')
print('   -> hard gate passed.')

# ── soft check: does the LB -> HR rule reproduce Table 3 final p? ────────────
print('\nSOFT CHECK -- Ljung-Box -> Hamed-Rao rule vs documented Table 3 p:')
print(f'   {"var":5s} {"city":9s} {"acf1":>8s} {"lb_p":>8s} {"HR?":>4s} '
      f'{"p_final":>9s} {"T3 p":>9s}  match')
mismatch = 0
for var in VARIABLES:
    for city in CITIES:
        r = S0[(var, city)]
        ref = TABLE3_PFINAL[(var, city)]
        if ref is None:
            m = r['p_final'] < 1e-4
            ref_s = '<0.0001'
        else:
            m = abs(r['p_final'] - ref) <= 0.002
            ref_s = f'{ref:.4f}'
        mismatch += (not m)
        print(f'   {var:5s} {city:9s} {r["acf1"]:+8.4f} {r["lb_p"]:8.4f} '
              f'{"yes" if r["hr_used"] else "no":>4s} {r["p_final"]:9.4f} '
              f'{ref_s:>9s}  {"ok" if m else "MISMATCH"}')
if mismatch:
    print(f'   -> {mismatch} mismatch(es). The significance rule as '
          f'implemented here does NOT fully reproduce Table 3.')
    print('      Scenario verdicts below are conditional on this rule;')
    print('      reconcile before citing them.')
else:
    print('   -> rule reproduces the documented Table 3 p values.')

# ── outlier scan on the full LST series, candidate-free baseline ─────────────
print('\n' + '-' * 86)
print('LST annual series -- deviation from each city median (robust MAD z).')
print('Candidate/confirmed years marked. Any UNMARKED year with |z| > 3.5')
print('is an outlier the valid-fraction screen did not catch.')
flagged_all = set(WITH_CAND)
for city in CITIES:
    s = ann[ann['city'] == city].sort_values('year')
    base = s[~s['year'].isin([y for c, y in flagged_all if c == city])]
    med = base['LST'].median()
    mad = np.median(np.abs(base['LST'] - med)) or np.nan
    print(f'\n  {city}: median {med:.2f} °C, MAD {mad:.2f} '
          f'(baseline excludes marked years)')
    for _, r in s.iterrows():
        yr = int(r['year'])
        z = 0.6745 * (r['LST'] - med) / mad if mad and not np.isnan(mad) else np.nan
        tag = ''
        if (city, yr) in CONFIRMED:
            tag = '  <-- CONFIRMED anomaly'
        elif (city, yr) in DROP_CHI2018:
            tag = '  <-- CANDIDATE (scene-level unverified)'
        elif abs(z) > 3.5:
            tag = '  <-- UNMARKED OUTLIER'
        if tag:
            print(f'     {yr}  {r["LST"]:6.2f} °C   z={z:+6.2f}{tag}')

# ── scenarios ────────────────────────────────────────────────────────────────
rows = []
for sname, spec in SCENARIOS.items():
    drop_set = set(spec['drop'])
    for var in VARIABLES:
        apply_drop = var in spec['vars']
        for city in CITIES:
            s = ann[ann['city'] == city].sort_values('year')
            if apply_drop:
                s = s[~s.apply(lambda r: (city, int(r['year'])) in drop_set,
                               axis=1)]
            if len(s) < 8:
                rows.append(dict(scenario=sname, var=var, city=city,
                                 n=len(s), sig='too few'))
                continue
            r = analyse(s['year'].values, s[var].values)
            r.update(scenario=sname, var=var, city=city,
                     span=int(s['year'].max() - s['year'].min()))
            rows.append(r)

res = pd.DataFrame(rows)

# index-vs-year spacing distortion, made explicit
res['spacing'] = res['span'] / (res['n'] - 1)
res['slope_pct_diff'] = np.where(
    res['slope_idx'].abs() > 0,
    (res['slope_yr'] - res['slope_idx']) / res['slope_idx'].abs() * 100,
    np.nan)

# comparison against S0
base = res[res['scenario'] == 'S0_reference'].set_index(['var', 'city'])
for col, newc in [('sig', 'sig_S0'), ('tau', 'tau_S0'),
                  ('slope_yr', 'slopeyr_S0'), ('sig_orig', 'sigorig_S0')]:
    res[newc] = res.apply(lambda r: base.loc[(r['var'], r['city']), col], axis=1)
res['verdict']   = np.where(res['sig'] == res['sig_S0'], '', 'CHANGED')
res['d_tau']     = res['tau'] - res['tau_S0']
res['d_slopeyr'] = res['slope_yr'] - res['slopeyr_S0']
# ROBUST = the verdict change holds whether p_orig or the documented p is used
res['robust'] = np.where(
    res['verdict'] == 'CHANGED',
    np.where(res['sig'] != res['sig_S0'],
             np.where(res['sig_orig'] != res['sigorig_S0'],
                      'robust', 'method-dependent'), ''), '')

print('\n' + '=' * 86)
print('RESULTS by scenario   (p_final = documented LB -> HR rule)')
print('=' * 86)
SHOW = ['var', 'city', 'n', 'span', 'tau', 'p_orig', 'p_hr', 'lb_p',
        'hr_used', 'p_final', 'slope_idx', 'slope_yr', 'sig',
        'd_tau', 'd_slopeyr', 'verdict', 'robust']
for sname in SCENARIOS:
    print(f'\n--- {sname} ---')
    print(res[res['scenario'] == sname][SHOW]
          .to_string(index=False, float_format=lambda v: f'{v:+.4f}'))

print('\n' + '=' * 86)
print(f'SIGNIFICANCE VERDICT CHANGES vs S0   (alpha = {ALPHA}, documented rule)')
print('=' * 86)
chg = res[res['verdict'] == 'CHANGED']
if chg.empty:
    print('  NONE under any scenario -> the anomalies do not alter the')
    print('  Table 3 conclusions.')
else:
    print(chg[['scenario', 'var', 'city', 'n', 'tau_S0', 'tau',
               'sig_S0', 'sig', 'p_final', 'robust']]
          .to_string(index=False, float_format=lambda v: f'{v:+.4f}'))
    nr = (chg['robust'] == 'robust').sum()
    print(f'\n  {len(chg)} change(s); {nr} robust to the p-choice, '
          f'{len(chg) - nr} method-dependent.')

print('\n' + '-' * 86)
print('Index-vs-year slope distortion (|%| > 1), including S0:')
dist = res[res['slope_pct_diff'].abs() > 1]
if dist.empty:
    print('  none')
else:
    print(dist[['scenario', 'var', 'city', 'n', 'span', 'spacing',
                'slope_idx', 'slope_yr', 'slope_pct_diff']]
          .drop_duplicates(subset=['scenario', 'city', 'var'])
          .to_string(index=False, float_format=lambda v: f'{v:+.4f}'))

res.to_csv(CSV_OUT, index=False)
print(f'\nSaved -> {CSV_OUT}')
print('Sensitivity test only. Nothing downstream modified.')
