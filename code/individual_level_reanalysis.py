"""Individual-level reanalysis of the RNA tests in the IQGAP1 rs2074585 paper.

    python3 code/individual_level_reanalysis.py

The paper's first tests pooled sequencing reads. Reads from one person are not independent,
so this script treats the person (or, for the decay block, the sample) as the unit:
people with any upstream read, permutation of genotype labels across people, bootstrap over
people, leave-one-person-out, and a beta-binomial model. It also breaks allele-specific
expression down by site. Python 3.8+ with numpy, pandas and scipy.
Writes data/rna/individual_level_summary.csv and data/rna/iqgap1_ase_per_site.csv.
"""
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.stats import beta as beta_dist, betabinom, chi2, fisher_exact

REPO = Path(__file__).resolve().parents[1]
RNG = np.random.default_rng(20261224)
OUT = []


def note(test, quantity, value):
    OUT.append({"test": test, "quantity": quantity, "value": value})
    print(f"  {quantity}: {value}")


def pooled(up, norm):
    return up.sum() / (up.sum() + norm.sum()) if (up.sum() + norm.sum()) else np.nan


def perm_p(up, norm, carrier, strata=None, n=20000):
    """Shuffle carrier labels across people (within strata if given); statistic = pooled share in carriers minus non-carriers."""
    up, norm, carrier = np.asarray(up), np.asarray(norm), np.asarray(carrier, bool)
    stat = lambda c: pooled(up[c], norm[c]) - pooled(up[~c], norm[~c])
    obs, hits = stat(carrier), 0
    idx = [np.arange(len(up))] if strata is None else [np.flatnonzero(np.asarray(strata) == s) for s in pd.unique(strata)]
    for _ in range(n):
        c = carrier.copy()
        for ix in idx:
            c[ix] = RNG.permutation(carrier[ix])
        hits += stat(c) >= obs
    return obs, (hits + 1) / (n + 1)


def boot_share(up, norm, n=10000):
    up, norm = np.asarray(up), np.asarray(norm)
    i = RNG.integers(0, len(up), (n, len(up)))
    s = up[i].sum(1) / (up[i].sum(1) + norm[i].sum(1))
    return np.percentile(s, [2.5, 97.5])


def bb_fit(up, norm, x, fix_b1=None):
    """Beta-binomial with log link: share = exp(b0 + b1 * x), overdispersion phi."""
    up, tot, x = np.asarray(up), np.asarray(up) + np.asarray(norm), np.asarray(x, float)

    def nll(th):
        b0, b1, lphi = (th[0], fix_b1, th[1]) if fix_b1 is not None else th
        p = np.clip(np.exp(b0 + b1 * x), 1e-9, 1 - 1e-9)
        phi = np.exp(lphi)
        return -betabinom.logpmf(up, tot, p * phi, (1 - p) * phi).sum()

    best = None
    for l0 in (2.0, 5.0, 8.0):
        start = [np.log(pooled(up[x == 0], (tot - up)[x == 0]) + 1e-6), l0] if fix_b1 is not None else [np.log(pooled(up[x == 0], (tot - up)[x == 0]) + 1e-6), 1.0, l0]
        r = minimize(nll, start, method="Nelder-Mead", options=dict(maxiter=20000, xatol=1e-7, fatol=1e-9))
        if best is None or r.fun < best.fun:
            best = r
    return best


def geuvadis():
    print("\n=== Geuvadis (459 people) ===")
    d = pd.read_csv(REPO / "data/rna/iqgap1_test1_per_sample.csv")
    d["G"] = 2 - d.A_alleles_rs2074585
    d["ins"] = d.insertion_alleles_rs59240733
    up, norm = d.upstream_reads, d.normal_reads
    for g, name in [(2, "G/G"), (1, "G/A"), (0, "A/A")]:
        q = d[d.G == g]
        lo, hi = boot_share(q.upstream_reads, q.normal_reads)
        loo = [pooled(q.upstream_reads.drop(i), q.normal_reads.drop(i)) for i in q.index]
        top = q.upstream_reads.sort_values(ascending=False)
        note("Geuvadis", f"{name}: people", len(q))
        note("Geuvadis", f"{name}: people with at least one upstream read", int((q.upstream_reads > 0).sum()))
        note("Geuvadis", f"{name}: upstream / all junction reads", f"{int(q.upstream_reads.sum())} / {int(q.upstream_reads.sum() + q.normal_reads.sum())}")
        note("Geuvadis", f"{name}: median junction reads per person", float((q.upstream_reads + q.normal_reads).median()))
        note("Geuvadis", f"{name}: pooled upstream share % (bootstrap 95% over people)", f"{100 * pooled(q.upstream_reads, q.normal_reads):.3f} ({100 * lo:.3f} to {100 * hi:.3f})")
        note("Geuvadis", f"{name}: leave-one-person-out range of share %", f"{100 * min(loo):.3f} to {100 * max(loo):.3f}")
        note("Geuvadis", f"{name}: most upstream reads in one person; share of upstream reads from top 3 people", f"{int(top.iloc[0])}; {top.iloc[:3].sum() / max(top.sum(), 1):.2f}")
    car = d.G > 0
    tab = [[int((d[car].upstream_reads > 0).sum()), int((d[car].upstream_reads == 0).sum())], [int((d[~car].upstream_reads > 0).sum()), int((d[~car].upstream_reads == 0).sum())]]
    note("Geuvadis", "people with any upstream read, G carriers vs A/A (Fisher exact, two-sided)", f"{tab[0][0]} of {sum(tab[0])} vs {tab[1][0]} of {sum(tab[1])}, p = {fisher_exact(tab)[1]:.2e}")
    obs, p = perm_p(up, norm, car)
    note("Geuvadis", "permutation of carrier labels across people (20,000), one-sided p", f"{p:.1e}")
    obs, p = perm_p(up, norm, car, strata=d["pop"])
    note("Geuvadis", "same permutation within population, one-sided p", f"{p:.1e}")
    obs, p = perm_p(up, norm, car, strata=d["lab"])
    note("Geuvadis", "same permutation within sequencing lab, one-sided p", f"{p:.1e}")
    eur = d[d["pop"] != "Yoruba"]
    te = [[int(((eur.G > 0) & (eur.upstream_reads > 0)).sum()), int(((eur.G > 0) & (eur.upstream_reads == 0)).sum())], [int(((eur.G == 0) & (eur.upstream_reads > 0)).sum()), int(((eur.G == 0) & (eur.upstream_reads == 0)).sum())]]
    note("Geuvadis", "Europeans only: people with any upstream read, G carriers vs A/A (Fisher exact)", f"{te[0][0]} of {sum(te[0])} vs {te[1][0]} of {sum(te[1])}, p = {fisher_exact(te)[1]:.2e}")
    # dose: G/G against G/A among carriers, beta-binomial with log link
    c = d[car]
    x = (c.G == 2).astype(float)
    full = bb_fit(c.upstream_reads, c.normal_reads, x)
    h2 = bb_fit(c.upstream_reads, c.normal_reads, x, fix_b1=np.log(2))
    h1 = bb_fit(c.upstream_reads, c.normal_reads, x, fix_b1=0.0)
    ratio = np.exp(full.x[1])
    grid = np.linspace(np.log(1.0), np.log(40.0), 400)
    prof = np.array([bb_fit(c.upstream_reads, c.normal_reads, x, fix_b1=b).fun for b in grid[::8]])
    ok = grid[::8][2 * (prof - full.fun) <= chi2.ppf(0.95, 1)]
    note("Geuvadis", "G/G to G/A ratio of upstream share, beta-binomial (profile 95%)", f"{ratio:.2f} ({np.exp(ok.min()):.2f} to {np.exp(ok.max()):.2f})")
    note("Geuvadis", "beta-binomial overdispersion phi (large = close to binomial)", f"{np.exp(full.x[2]):.1f}")
    note("Geuvadis", "likelihood-ratio p, ratio = 2 (one G copy doubles to two)", f"{chi2.sf(2 * (h2.fun - full.fun), 1):.2e}")
    note("Geuvadis", "likelihood-ratio p, ratio = 1", f"{chi2.sf(2 * (h1.fun - full.fun), 1):.2e}")
    gg, ga = d[d.G == 2], d[d.G == 1]
    i, j = RNG.integers(0, len(gg), (10000, len(gg))), RNG.integers(0, len(ga), (10000, len(ga)))
    rb = (gg.upstream_reads.values[i].sum(1) / (gg.upstream_reads.values[i].sum(1) + gg.normal_reads.values[i].sum(1))) / np.maximum(ga.upstream_reads.values[j].sum(1) / (ga.upstream_reads.values[j].sum(1) + ga.normal_reads.values[j].sum(1)), 1e-12)
    note("Geuvadis", "G/G to G/A ratio, bootstrap 95% over people", f"{np.percentile(rb, 2.5):.2f} to {np.percentile(rb, 97.5):.2f}")
    # insertion fixed at two copies
    f = d[d.ins == 2]
    het, aa = f[f.G == 1], f[f.G == 0]
    t2 = [[int((het.upstream_reads > 0).sum()), int((het.upstream_reads == 0).sum())], [int((aa.upstream_reads > 0).sum()), int((aa.upstream_reads == 0).sum())]]
    note("Geuvadis", "two insertion copies: G/A people with any upstream read vs A/A people (Fisher exact on people)", f"{t2[0][0]} of {sum(t2[0])} vs {t2[1][0]} of {sum(t2[1])}, p = {fisher_exact(t2)[1]:.3f}")
    note("Geuvadis", "two insertion copies: upstream reads per G/A person", sorted(het.upstream_reads.tolist(), reverse=True))
    note("Geuvadis", "two insertion copies: junction reads per G/A person", sorted((het.upstream_reads + het.normal_reads).tolist(), reverse=True))


def mage():
    print("\n=== MAGE (39 people) ===")
    d = pd.read_csv(REPO / "data/rna/iqgap1_mage_per_person.csv")
    d["G"], d["ins"], up, norm = d.rs2074585_G_alleles, d.rs59240733_insertion_copies, d.upstream_fragments, d.normal_fragments

    def block(q, label):
        car = q.G > 0
        tab = [[int((q[car].upstream_fragments > 0).sum()), int((q[car].upstream_fragments == 0).sum())], [int((q[~car].upstream_fragments > 0).sum()), int((q[~car].upstream_fragments == 0).sum())]]
        note("MAGE", f"{label}: people with any upstream fragment, G carriers vs A/A (Fisher exact on people)", f"{tab[0][0]} of {sum(tab[0])} vs {tab[1][0]} of {sum(tab[1])}, p = {fisher_exact(tab)[1]:.2e}")
        obs, p = perm_p(q.upstream_fragments, q.normal_fragments, car)
        note("MAGE", f"{label}: permutation of carrier labels across people, one-sided p", f"{p:.1e}")

    for g, name in [(2, "G/G"), (1, "G/A"), (0, "A/A")]:
        q = d[d.G == g]
        lo, hi = boot_share(q.upstream_fragments, q.normal_fragments)
        note("MAGE", f"{name}: people; with any upstream fragment; upstream / all", f"{len(q)}; {int((q.upstream_fragments > 0).sum())}; {int(q.upstream_fragments.sum())} / {int(q.upstream_fragments.sum() + q.normal_fragments.sum())}")
        note("MAGE", f"{name}: pooled share % (bootstrap 95% over people)", f"{100 * pooled(q.upstream_fragments, q.normal_fragments):.3f} ({100 * lo:.3f} to {100 * hi:.3f})")
    block(d, "all 39")
    block(d[~d.in_geuvadis], f"{int((~d.in_geuvadis).sum())} people not in Geuvadis")
    dec, aa = d[(d.G == 1) & (d.ins == 2)], d[d.G == 0]
    t = [[int((dec.upstream_fragments > 0).sum()), int((dec.upstream_fragments == 0).sum())], [int((aa.upstream_fragments > 0).sum()), int((aa.upstream_fragments == 0).sum())]]
    note("MAGE", "G/A people with two insertion copies vs A/A: people with any upstream fragment (Fisher exact on people)", f"{t[0][0]} of {sum(t[0])} vs {t[1][0]} of {sum(t[1])}, p = {fisher_exact(t)[1]:.4f}")
    q = pd.concat([dec, aa])
    obs, p = perm_p(q.upstream_fragments, q.normal_fragments, q.G > 0)
    note("MAGE", "same two groups: permutation across people, one-sided p", f"{p:.1e}")
    note("MAGE", "G/A people with two insertion copies: upstream fragments per person", sorted(dec.upstream_fragments.tolist(), reverse=True))
    c = d[d.G > 0]
    full = bb_fit(c.upstream_fragments, c.normal_fragments, (c.G == 2).astype(float))
    note("MAGE", "G/G to G/A ratio of upstream share, beta-binomial", f"{np.exp(full.x[1]):.2f}")


def decay_block():
    print("\n=== Decay block (24 samples) ===")
    d = pd.read_csv(REPO / "data/rna/iqgap1_test2_per_sample.csv")
    for g in ["control", "WT + SMG5 KD", "KO only", "blocked"]:
        q = d[d.group == g]
        note("Decay block", f"{g}: samples; upstream / all fragments; share %", f"{len(q)}; {int(q.iqgap1_upstream_fragments.sum())} / {int(q.iqgap1_upstream_fragments.sum() + q.iqgap1_normal_fragments.sum())}; {100 * pooled(q.iqgap1_upstream_fragments, q.iqgap1_normal_fragments):.2f}")
    b, c = d[d.group == "blocked"], d[d.group == "control"]
    x1, n1 = int(b.iqgap1_upstream_fragments.sum()), int(b.iqgap1_upstream_fragments.sum() + b.iqgap1_normal_fragments.sum())
    x0, n0 = int(c.iqgap1_upstream_fragments.sum()), int(c.iqgap1_upstream_fragments.sum() + c.iqgap1_normal_fragments.sum())
    lo, hi = beta_dist.ppf(0.025, x1, x0 + 1), beta_dist.ppf(0.975, x1 + 1, x0)
    note("Decay block", "fold rise, blocked over control (exact conditional 95%, fragments pooled)", f"{(x1 / n1) / (x0 / n0):.1f} ({lo / (1 - lo) * n0 / n1:.1f} to {hi / (1 - hi) * n0 / n1:.0f})")
    sb, sc = (b.iqgap1_upstream_fragments / (b.iqgap1_upstream_fragments + b.iqgap1_normal_fragments)).values, (c.iqgap1_upstream_fragments / (c.iqgap1_upstream_fragments + c.iqgap1_normal_fragments)).values
    allv = np.concatenate([sb, sc]); obs = sb.mean() - sc.mean(); k = 0; tot = 0
    for idx in combinations(range(len(allv)), len(sc)):
        m = np.zeros(len(allv), bool); m[list(idx)] = True
        k += (allv[~m].mean() - allv[m].mean()) >= obs - 1e-12; tot += 1
    note("Decay block", "exact permutation p over samples (all 455 ways to pick 3 controls), one-sided", f"{k} / {tot} = {k / tot:.4f}")
    note("Decay block", "blocked samples above the highest control", f"{int((sb > sc.max()).sum())} of {len(sb)}; lowest blocked {100 * sb.min():.2f}%, highest control {100 * sc.max():.2f}%")
    for cl in sorted(b.cell_line.unique()):
        q = b[b.cell_line == cl]
        note("Decay block", f"blocked, {cl}: share %", f"{100 * pooled(q.iqgap1_upstream_fragments, q.iqgap1_normal_fragments):.2f} ({len(q)} samples)")


def ase():
    print("\n=== Allele-specific expression by site (per-site allele counts) ===")
    a = pd.read_csv(REPO / "data/rna/iqgap1_test3_allele_counts.csv")
    a["n"] = a.ref_fragments + a.alt_fragments
    rows = []
    for s, q in a.groupby("site_GRCh37_chr15"):
        c = q[q.G_copy_carries == "control"]
        r0 = c.ref_fragments.sum() / c.n.sum() if c.n.sum() else np.nan
        for o in ("ref", "alt"):
            h = q[(q.G_copy_carries == o) & (q.n > 0)]
            if not len(h):
                continue
            g, n = (h.ref_fragments if o == "ref" else h.alt_fragments).sum(), h.n.sum()
            exp = r0 if o == "ref" else 1 - r0
            ok = exp == exp and 0 < exp < 1
            rows.append(dict(site_GRCh37_chr15=s, G_copy_carries=o, people_GA=len(h), fragments=int(n), G_copy_share=g / n,
                             homozygous_people=int((c.n > 0).sum()), share_expected_from_homozygotes=exp,
                             ratio_G_to_A=(g / n) / (1 - g / n) if g < n else np.nan,
                             ratio_corrected=((g / n) / (1 - g / n)) / (exp / (1 - exp)) if ok and g < n else np.nan))
    t = pd.DataFrame(rows)
    t.to_csv(REPO / "data/rna/iqgap1_ase_per_site.csv", index=False)
    big = t[t.people_GA >= 30]
    print(big.round(3).to_string(index=False))
    note("ASE", "sites with 30 or more G/A people: raw G-to-A ratio range", f"{big.ratio_G_to_A.min():.3f} to {big.ratio_G_to_A.max():.3f} ({len(big)} sites)")
    note("ASE", "same sites: ratio corrected against homozygotes, range", f"{big.ratio_corrected.min():.3f} to {big.ratio_corrected.max():.3f}")
    # per-person corrected ratio at sites with 20 or more homozygous people
    ctl = a[a.G_copy_carries == "control"].groupby("site_GRCh37_chr15").agg(ref=("ref_fragments", "sum"), n=("n", "sum"), k=("ind", "nunique"))
    r0 = (ctl.ref / ctl.n)[ctl.k >= 20]
    h = a[(a.G_copy_carries != "control") & a.site_GRCh37_chr15.isin(r0.index) & (a.n >= 10)].copy()
    h["g"] = np.where(h.G_copy_carries == "ref", h.ref_fragments, h.alt_fragments)
    h["exp"] = np.where(h.G_copy_carries == "ref", h.site_GRCh37_chr15.map(r0), 1 - h.site_GRCh37_chr15.map(r0))
    h["lr"] = np.log((h.g + 0.5) / (h.n - h.g + 0.5)) - np.log(h.exp / (1 - h.exp))
    h["w"] = np.minimum(h.n, 200)
    P = h.groupby("ind").apply(lambda x: np.average(x.lr, weights=x.w))
    bs = [P.values[RNG.integers(0, len(P), len(P))].mean() for _ in range(5000)]
    note("ASE", "bias-corrected G-to-A ratio per person, mean (bootstrap 95% over people)", f"{np.exp(P.mean()):.3f} ({np.exp(np.percentile(bs, 2.5)):.3f} to {np.exp(np.percentile(bs, 97.5)):.3f}); {len(P)} people, {len(r0)} sites")
    note("ASE", "people with corrected ratio below 1", f"{int((P < 0).sum())} of {len(P)}")
    p = pd.read_csv(REPO / "data/rna/iqgap1_ase_per_person.csv")
    note("ASE", "primary per-person table: people; fragments per person median (min to max); sites per person median", f"{len(p)}; {int(p.fragments.median())} ({int(p.fragments.min())} to {int(p.fragments.max())}); {int(p.heterozygous_exonic_sites.median())}")
    i = RNG.integers(0, len(p), (10000, len(p)))
    b = p.fragments_G_haplotype.values[i].sum(1) / p.fragments.values[i].sum(1)
    share = p.fragments_G_haplotype.sum() / p.fragments.sum()
    note("ASE", "primary table: pooled G share (bootstrap 95% over people); people below one half", f"{share:.4f} ({np.percentile(b, 2.5):.4f} to {np.percentile(b, 97.5):.4f}); {int((p.G_haplotype_share < 0.5).sum())} of {len(p)}")
    note("ASE", "implied total mRNA of a G/A person relative to A/A, if the copies act independently", f"{(1 + share / (1 - share)) / 2:.3f}")
    for pop, q in p.groupby("population"):
        note("ASE", f"primary table, {pop}: people; pooled G share", f"{len(q)}; {q.fragments_G_haplotype.sum() / q.fragments.sum():.4f}")


def finngen_intervals():
    print("\n=== FinnGen odds ratios per A allele with 95% intervals ===")
    f = pd.read_csv(REPO / "data/biobank/finngen_r12_phewas_rs2074585.csv").set_index("phenocode")
    for code in ["H7_ALLERGICCONJUNCTIVITIS", "POLLENALLERG", "L12_ATOPIC", "RHEUMA_SEROPOS_STRICT", "AUTOIMMUNE_HYPERTHYROIDISM", "E4_GRAVES_STRICT", "G6_MS"]:
        b, se = f.loc[code, "beta"], f.loc[code, "sebeta"]
        note("FinnGen", f"{code}: odds ratio (95% interval); cases", f"{np.exp(b):.3f} ({np.exp(b - 1.96 * se):.3f} to {np.exp(b + 1.96 * se):.3f}); {int(f.loc[code, 'n_case'])}")


if __name__ == "__main__":
    geuvadis(); mage(); decay_block(); ase(); finngen_intervals()
    pd.DataFrame(OUT).to_csv(REPO / "data/rna/individual_level_summary.csv", index=False)
    print("\nwrote data/rna/individual_level_summary.csv and data/rna/iqgap1_ase_per_site.csv")
