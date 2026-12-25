"""Look up GTEx splice-QTL records for the allergy splice candidates.

Run on any computer with normal internet access:

    python3 gtex_sqtl_lookup.py gtex_sqtl_variant_ids.csv

It reads the variant IDs (column "variantId", form chr4_105897896_G_A_b38),
asks the GTEx portal API for the significant single-tissue sQTLs of each one,
and writes two files next to the input:

    gtex_sqtl_records.csv   one row per variant, tissue and splicing phenotype
    gtex_sqtl_summary.csv   one row per variant: tissues, best p-value, genes

Only the public variant IDs are sent to gtexportal.org. Python 3.8+, no packages.
This script was written without a test run, because the place it was written
could not reach this GTEx endpoint. Check the first rows it prints.
"""
import csv
import json
import os
import sys
import time
import urllib.parse
import urllib.request

API = "https://gtexportal.org/api/v2/association/singleTissueSqtl"
DATASET = "gtex_v8"  # change to gtex_v10 to query the newer release


def fetch(variant_id):
    rows, page = [], 0
    while True:
        query = urllib.parse.urlencode(
            {"variantId": variant_id, "datasetId": DATASET, "itemsPerPage": 250, "page": page}
        )
        req = urllib.request.Request(API + "?" + query, headers={"Accept": "application/json"})
        with urllib.request.urlopen(req, timeout=60) as resp:
            body = json.loads(resp.read().decode())
        rows.extend(body.get("data", []))
        pages = body.get("paging_info", {}).get("numberOfPages", 1)
        page += 1
        time.sleep(0.5)
        if page >= pages:
            return rows


def main(path):
    folder = os.path.dirname(os.path.abspath(path))
    with open(path, newline="") as fh:
        variants = list(csv.DictReader(fh))
    records, summary = [], []
    for v in variants:
        try:
            rows = fetch(v["variantId"])
            status = "ok"
        except Exception as exc:  # report and keep going
            rows, status = [], "error: %s" % exc
        for r in rows:
            records.append(
                {
                    "gene_scored": v["gene"],
                    "rsid": v["rsid"],
                    "variantId": v["variantId"],
                    "tissue": r.get("tissueSiteDetailId"),
                    "sqtl_gene": r.get("geneSymbol"),
                    "phenotypeId": r.get("phenotypeId"),
                    "pValue": r.get("pValue"),
                    "nes": r.get("nes"),
                }
            )
        pvals = [r["pValue"] for r in rows if r.get("pValue") is not None]
        tissues = sorted({r.get("tissueSiteDetailId") for r in rows if r.get("tissueSiteDetailId")})
        genes = sorted({r.get("geneSymbol") for r in rows if r.get("geneSymbol")})
        summary.append(
            {
                "gene_scored": v["gene"],
                "rsid": v["rsid"],
                "variantId": v["variantId"],
                "status": status,
                "n_records": len(rows),
                "n_tissues": len(tissues),
                "best_pValue": min(pvals) if pvals else "",
                "sqtl_genes": ";".join(genes),
                "same_gene_as_scored": v["gene"] in genes,
                "lung": "Lung" in tissues,
                "whole_blood": "Whole_Blood" in tissues,
                "tissues": ";".join(tissues),
            }
        )
        print(v["gene"], v["rsid"], status, len(rows), "records in", len(tissues), "tissues", genes)

    for name, rows in (("gtex_sqtl_records.csv", records), ("gtex_sqtl_summary.csv", summary)):
        if rows:
            with open(os.path.join(folder, name), "w", newline="") as fh:
                writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
                writer.writeheader()
                writer.writerows(rows)
    print("wrote gtex_sqtl_summary.csv and gtex_sqtl_records.csv in", folder)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "gtex_sqtl_variant_ids.csv")
