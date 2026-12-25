"""Fetch the GTEx release 8 single-tissue expression-QTL records for rs2074585.

    python3 code/gtex_eqtl_lookup_v8.py

Only the public variant ID is sent to gtexportal.org. Python 3.8+ with pandas.
Writes data/screen/gtex_v8_eqtl_rs2074585.csv.
"""
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd

API = "https://gtexportal.org/api/v2/association/singleTissueEqtl"
OUT = Path(__file__).resolve().parents[1] / "data" / "screen" / "gtex_v8_eqtl_rs2074585.csv"

rows, page = [], 0
while True:
    query = urllib.parse.urlencode(
        {"variantId": "chr15_90466252_G_A_b38", "datasetId": "gtex_v8", "itemsPerPage": 250, "page": page}
    )
    req = urllib.request.Request(API + "?" + query, headers={"Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=60) as resp:
        body = json.loads(resp.read().decode())
    rows.extend(body.get("data", []))
    page += 1
    time.sleep(0.5)
    if page >= body.get("paging_info", {}).get("numberOfPages", 1):
        break
cols = ["variantId", "snpId", "geneSymbol", "gencodeId", "tissueSiteDetailId", "nes", "pValue"]
pd.DataFrame(rows)[cols].sort_values(["geneSymbol", "tissueSiteDetailId"]).to_csv(OUT, index=False)
print(len(rows), "records written to", OUT)
