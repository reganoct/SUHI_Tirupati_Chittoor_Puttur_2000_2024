# ==========================================================================
# 02_verify_master_table.py
# Surface thermal dynamics, Tirupati-Chittoor-Puttur corridor (Landsat, April-June 2000-2024)
# --------------------------------------------------------------------------
# Purpose : Confirms that a copy of the master table is the one used in the
#           paper: SHA-256 checksum, row count and columns.
# Input   : SUHI_Master_24yr_2000_2024_MNDWI_SCALED.csv (from Zenodo or from
#           01_build_master_table.py)
# Output  : Console only.
# Run     : python 02_verify_master_table.py [path/to/master.csv]
#           (default path: Google Drive MyDrive/SUHI_outputs, for Colab)
# ==========================================================================

import hashlib
import os
import sys

import pandas as pd

EXPECTED_SHA256 = "a7f919dbb2e1908fa2723c793f922fb90c3f55e138d5b5b262102c0c3d7d5762"
EXPECTED_ROWS = 209771
DEFAULT_PATH = "/content/drive/MyDrive/SUHI_outputs/SUHI_Master_24yr_2000_2024_MNDWI_SCALED.csv"


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


path = sys.argv[1] if len(sys.argv) > 1 else DEFAULT_PATH
if not os.path.exists(path):
    sys.exit(f"File not found: {path}")

digest = sha256(path)
table = pd.read_csv(path)

print(f"File     : {path}")
print(f"Size     : {os.path.getsize(path):,} bytes")
print(f"SHA-256  : {digest}")
print(f"Rows     : {len(table):,}")
print(f"Columns  : {list(table.columns)}")
print()
print("Checksum matches the published table" if digest == EXPECTED_SHA256
      else "Checksum DIFFERS from the published table")
print("Row count matches (209,771)" if len(table) == EXPECTED_ROWS
      else f"Row count differs: expected {EXPECTED_ROWS:,}")
