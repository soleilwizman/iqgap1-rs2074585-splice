"""GTEx sQTL lookup, own-gene aware.  python3 gtex_sqtl_lookup_v2.py [ids.csv] [gtex_v8|gtex_v10]
Writes gtex_sqtl_{records,summary}_<dataset>.csv. Own-gene columns ignore neighbouring genes.
junction_bp = distance from the variant to the nearer end of the affected intron."""
import csv, os, sys
import gtex_sqtl_lookup as old

ALIASES = {"PPP2R4": {"PTPA"}, "AIM1L": {"CRYBG2"}, "MRVI1": {"IRAG1"}}

def main(path, dataset):
    old.DATASET = dataset
    folder = os.path.dirname(os.path.abspath(path)); records, summary = [], []
    for v in csv.DictReader(open(path, newline="")):
        names = {v["gene"]} | ALIASES.get(v["gene"], set()); pos = int(v["variantId"].split("_")[1])
        try: rows, status = old.fetch(v["variantId"]), "ok"
        except Exception as exc: rows, status = [], "error: %s" % exc
        for r in rows:
            r["bp"] = min(abs(int(x) - pos) for x in r["phenotypeId"].split(":")[1:3]); r["own"] = r["geneSymbol"] in names
            records.append(dict(gene_scored=v["gene"], rsid=v["rsid"], variantId=v["variantId"], tissue=r["tissueSiteDetailId"], sqtl_gene=r["geneSymbol"], own_gene=r["own"], junction_bp=r["bp"], phenotypeId=r["phenotypeId"], pValue=r["pValue"], nes=r["nes"]))
        own = [r for r in rows if r["own"]]; tis = sorted({r["tissueSiteDetailId"] for r in own})
        near = min((r["bp"] for r in own), default=""); best = min(own, key=lambda r: r["pValue"], default=None)
        summary.append(dict(gene_scored=v["gene"], rsid=v["rsid"], status=status, n_all=len(rows), n_own=len(own), own_tissues=len(tis),
            own_best_p=best["pValue"] if best else "", own_best_junction_bp=best["bp"] if best else "", own_nearest_junction_bp=near,
            own_p_at_nearest=min((r["pValue"] for r in own if r["bp"] == near), default=""), own_lung="Lung" in tis, own_blood="Whole_Blood" in tis,
            other_genes=";".join(sorted({r["geneSymbol"] for r in rows if not r["own"]})), tissues=";".join(tis)))
        s = summary[-1]; print(*[s[k] for k in list(s)[:12]], sep="\t", flush=True)
    for name, rows in (("records", records), ("summary", summary)):
        if rows:
            with open(os.path.join(folder, "gtex_sqtl_%s_%s.csv" % (name, dataset)), "w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "gtex_sqtl_variant_ids.csv", sys.argv[2] if len(sys.argv) > 2 else "gtex_v10")
