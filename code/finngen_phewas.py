"""FinnGen release 12 scan of rs2074585 and the insertion rs59240733, and GWAS Catalog lookups.

Writes four tables to the current folder:
  finngen_r12_phewas_rs2074585.csv           rs2074585 against all FinnGen endpoints
  finngen_r12_rs2074585_vs_insertion.csv     the same endpoints for both variants, with the odds between them
  gwas_catalog_rs2074585.csv                 GWAS Catalog associations that name rs2074585
  gwas_catalog_IQGAP1_mapped.csv             GWAS Catalog associations mapped to IQGAP1

The FinnGen portal reports statistics only for endpoints with p < 0.05. Effects are per alternate allele
(A for rs2074585, the insertion allele for rs59240733).
"""
import json, ssl, time, urllib.parse, urllib.request
import numpy as np, pandas as pd

CTX = ssl.create_default_context()   # on macOS, pass cafile="/etc/ssl/cert.pem" if verification fails
SNP, INS = "15-90466252-G-A", "15-90494302-G-GTATT"   # GRCh38


def get_json(url, timeout=180):
    req = urllib.request.Request(url, headers={"Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=timeout, context=CTX) as r:
        return json.loads(r.read().decode())


def finngen(variant):
    time.sleep(0.6)
    return pd.DataFrame(get_json("https://r12.finngen.fi/api/variant/" + variant)["results"])


def bh(p, n_tests):
    """Benjamini-Hochberg q-values for the reported p-values, over n_tests endpoints in all."""
    order = np.argsort(p); ranked = p[order] * n_tests / (np.arange(len(p)) + 1)
    q = np.minimum.accumulate(ranked[::-1])[::-1]; out = np.empty(len(p)); out[order] = np.minimum(q, 1)
    return out


def log_abf(beta, se, prior_sd=0.2):
    """Wakefield approximate Bayes factor (natural log) for an effect against no effect."""
    v, w = se ** 2, prior_sd ** 2
    return 0.5 * np.log(v / (v + w)) + 0.5 * (beta / se) ** 2 * w / (v + w)


keep = ["phenocode", "phenostring", "category", "beta", "sebeta", "pval", "mlogp", "maf", "maf_case",
        "maf_control", "n_case", "n_control", "n_sample"]
a = finngen(SNP)[keep].sort_values("mlogp", ascending=False).reset_index(drop=True)
a["OR_per_A"] = np.exp(a.beta)
a["risk_allele"] = np.where(a.beta.isna(), "", np.where(a.beta > 0, "A", "G"))
has = a.pval.notna()
a["fdr_bh"] = np.nan
a.loc[has, "fdr_bh"] = bh(a.loc[has, "pval"].values, len(a))
a.to_csv("finngen_r12_phewas_rs2074585.csv", index=False)
print(len(a), "endpoints |", int(has.sum()), "with statistics | Bonferroni:",
      int((a.pval < 0.05 / len(a)).sum()), "| FDR < 0.05:", int((a.fdr_bh < 0.05).sum()))

b = finngen(INS)[["phenocode", "beta", "sebeta", "pval", "mlogp"]]
m = a[["phenocode", "phenostring", "beta", "sebeta", "pval", "mlogp", "n_case", "n_control"]].merge(
    b, on="phenocode", suffixes=("_snp", "_ins"))
both = m.pval_snp.notna() & m.pval_ins.notna()
m.loc[both, "log10_odds_snp_vs_ins"] = (log_abf(m.beta_snp[both], m.sebeta_snp[both])
                                        - log_abf(m.beta_ins[both], m.sebeta_ins[both])) / np.log(10)
m["odds_snp_vs_ins"] = 10 ** m.log10_odds_snp_vs_ins
m.sort_values("mlogp_snp", ascending=False).to_csv("finngen_r12_rs2074585_vs_insertion.csv", index=False)

BASE = "https://www.ebi.ac.uk/gwas/rest/api/v2/associations"


def gwas(filt):
    rows, page = [], 0
    while page < 8:
        qs = urllib.parse.urlencode({**filt, "size": 500, "page": page, "sort": "p_value", "direction": "asc"})
        time.sleep(0.6)
        pay = get_json(BASE + "?" + qs)
        got = (pay.get("_embedded") or {}).get("associations") or []
        rows += got
        if not got or len(rows) >= (pay.get("page") or {}).get("totalElements", 0):
            break
        page += 1
    return pd.DataFrame([{
        "association_id": r.get("association_id"),
        "rs_ids": ";".join(x.get("rs_id", "") for x in r.get("snp_allele") or [] if isinstance(x, dict)),
        "effect_allele": ";".join(r.get("snp_effect_allele") or []),
        "p_mantissa": r.get("pvalue_mantissa"), "p_exponent": r.get("pvalue_exponent"), "p_value": r.get("p_value"),
        "or_per_copy": r.get("or_per_copy_num"), "beta": None if r.get("beta") in (None, "-") else r.get("beta"),
        "ci_lower": r.get("ci_lower"), "ci_upper": r.get("ci_upper"), "risk_frequency": r.get("risk_frequency"),
        "efo_traits": "; ".join(t.get("efo_trait", "") for t in r.get("efo_traits") or [] if isinstance(t, dict)),
        "reported_trait": "; ".join(r.get("reported_trait") or []) if isinstance(r.get("reported_trait"), list)
        else r.get("reported_trait"),
        "mapped_genes": ";".join(r.get("mapped_genes") or []), "study": r.get("accession_id"),
        "pubmed_id": r.get("pubmed_id"), "first_author": r.get("first_author")} for r in rows])


gwas({"rs_id": "rs2074585"}).to_csv("gwas_catalog_rs2074585.csv", index=False)
gwas({"mapped_gene": "IQGAP1"}).to_csv("gwas_catalog_IQGAP1_mapped.csv", index=False)
