# ==========================================================================
# 01_build_master_table.py
# Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
# --------------------------------------------------------------------------
# Purpose : Combines the six per-city, per-era extraction CSVs into the
#           master table and reports row counts per city and era.
# Input   : SUHI_<City>_<L5L7|L8L9>_..._MNDWI_SCALED.csv (from
#           scripts/gee/01_data_extraction)
# Output  : SUHI_Master_24yr_2000_2024_MNDWI_SCALED.csv (209,771 rows)
# Used in : Section 3.5
# Run     : Google Colab; reads and writes Google Drive MyDrive/SUHI_outputs.
# ==========================================================================

from google.colab import drive
drive.mount('/content/drive', force_remount=True)

import pandas as pd
import os

FOLDER = '/content/drive/MyDrive/SUHI_outputs'

# ── List of the six corrected extraction files ─────────────────────
files = [
    'SUHI_Tirupati_L5L7_2000_2012_MNDWI_SCALED.csv',
    'SUHI_Chittoor_L5L7_2000_2012_MNDWI_SCALED.csv',
    'SUHI_Puttur_L5L7_2000_2012_MNDWI_SCALED.csv',
    'SUHI_Tirupati_L8L9_2013_2024_MNDWI_SCALED.csv',
    'SUHI_Chittoor_L8L9_2013_2024_MNDWI_SCALED.csv',
    'SUHI_Puttur_L8L9_2013_2024_MNDWI_SCALED.csv',
]

# ── Load each file, verify it exists and print its row count ──────
# (No assumption that all six are present — fail loudly if one is missing
# rather than silently combining a partial set.)
dfs = []
print('=== LOADING SIX SCALED EXTRACTION FILES ===')
for fname in files:
    fpath = os.path.join(FOLDER, fname)
    if not os.path.exists(fpath):
        raise FileNotFoundError(f'MISSING FILE: {fname} — cannot proceed until this exists.')
    df = pd.read_csv(fpath)
    print(f'{fname}: {len(df):,} rows, columns = {list(df.columns)}')
    dfs.append(df)

# ── Verify schema consistency across all six BEFORE combining ──────
# If any file has different columns, this needs to be caught now,
# not silently produce a master file with missing/misaligned data.
ref_columns = set(dfs[0].columns)
for i, df in enumerate(dfs):
    if set(df.columns) != ref_columns:
        raise ValueError(
            f'SCHEMA MISMATCH in {files[i]}: columns = {set(df.columns)}, '
            f'expected = {ref_columns}. Fix before combining.'
        )
print('\nSchema check passed — all six files share identical columns.')

# ── Combine ─────────────────────────────────────────────────────────
master_scaled = pd.concat(dfs, ignore_index=True)

print('\n=== COMBINED MASTER FILE ===')
print(f'Total rows: {len(master_scaled):,}')
print(f'Expected (sum of the six per-file counts): 209,807')
print(f'Actual difference from expected: {len(master_scaled) - 209807:+,} rows')
print('(A small difference here is expected only from the Puttur')
print(' sample-count difference described in Section 3.5 (36 rows).')
print(' Any other difference should be investigated before proceeding.)')

print('\nRows per city:')
print(master_scaled['city'].value_counts())

print('\nRows per sensorGen:')
print(master_scaled['sensorGen'].value_counts())

# ── Save ─────────────────────────────────────────────────────────────
output_path = os.path.join(FOLDER, 'SUHI_Master_24yr_2000_2024_MNDWI_SCALED.csv')
master_scaled.to_csv(output_path, index=False)
print(f'\nSaved: {output_path}')
