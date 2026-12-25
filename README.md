# IQGAP1 rs2074585: data and code

Data tables, code and figure files for the paper
"A common IQGAP1 variant removes a frame-breaking splice acceptor at an allergy and basophil locus".

## Layout

| Folder | What it holds |
|---|---|
| `data/screen/` | The 21 splice hits with their SpliceAI and Pangolin scores, the GTEx splice-QTL records for them (releases 8 and 10), and the GTEx release 8 expression-QTL records for rs2074585. |
| `data/finemapping/` | Open Targets Platform credible sets that contain rs2074585 or the insertion rs59240733, with the posterior for each variant and, for each study, how many of its credible sets have an indel as lead. |
| `data/rna/` | Per-person or per-sample counts for the four RNA tests: Geuvadis junction reads (test 1), the decay block in E-MTAB-9330 (test 2), allele-specific expression in Geuvadis (per person, and per site in `iqgap1_test3_allele_counts.csv`), and MAGE. `individual_level_summary.csv` lists every people-level statistic quoted in the paper, and `iqgap1_ase_per_site.csv` gives the G to A ratio at each of the five transcribed sites, raw and corrected against homozygotes. |
| `data/biobank/` | FinnGen release 12 associations of rs2074585 with all 2,470 endpoints, the same scan compared with the insertion (`iqgap1_finngen_two_variant.csv` holds the posterior that Figure 8 plots), and GWAS Catalog associations. |
| `code/` | The scripts that produced the tables above. |
| `figures/` | Image files for Figures 1 and 3 to 8. |

## Code

| File | Produces |
|---|---|
| `gtex_sqtl_lookup_v8.py`, `gtex_sqtl_lookup_v10.py` | `data/screen/gtex_*` |
| `opentargets_query.py`, `IQGAP1_finemapping.py` | `data/finemapping/iqgap1_open_targets_credible_sets.csv` |
| `iqgap1_test1_geuvadis_code.txt` | `data/rna/iqgap1_test1_per_sample.csv` and Figure 4. Four scripts in one file, run in the order pull, count, chk, fin. They need the E-GEUV-1 sample table (`sdrf.txt`) and the two variants cut from `GEUVADIS.chr15.PH1PH2_465.IMPFRQFILT_BIALLELIC_PH.annotv2.genotypes.vcf.gz` (`two.vcf`). |
| `iqgap1_test2_and_ase_code.txt` | `data/rna/iqgap1_test2_per_sample.csv`, `data/rna/iqgap1_ase_per_person.csv`, Figures 5 and 6. The file also holds the rules that were fixed before counting. |
| `iqgap1_test3_code.txt` | `data/rna/iqgap1_test3_allele_counts.csv`. Three scripts in one file (pull2, ase, stress) for the allele-specific expression test. |
| `finngen_phewas.py` | `data/biobank/finngen_r12_*` and `data/biobank/gwas_catalog_*` |
| `gtex_eqtl_lookup_v8.py` | `data/screen/gtex_v8_eqtl_rs2074585.csv` |
| `individual_level_reanalysis.py` | `data/rna/individual_level_summary.csv` and `data/rna/iqgap1_ase_per_site.csv`. Repeats the RNA tests with people, not reads, as the unit: Fisher exact tests on people, shuffles of the carrier labels, bootstrap over people, a beta-binomial fit of the G/G to G/A ratio, exact intervals for the decay block, allele-specific expression site by site, and 95% intervals for the FinnGen odds ratios. Run `python3 code/individual_level_reanalysis.py` (seed 20261224, about 80 seconds). |
| `make_figures_1_3_8.py` | Figures 1, 3 and 8, from the tables in `data/`. Run `python3 code/make_figures_1_3_8.py`. The four SpliceAI values in Figure 3a are typed into the script. |

## Counts to check against the paper

- Geuvadis: 459 people, 63 upstream reads (45 in G/G, 18 in G/A, 0 in A/A).
- Geuvadis by person: 27 of 86 G/G, 18 of 173 G/A and 0 of 200 A/A people have at least one upstream read.
- Decay block: 1 of 441 junction fragments upstream in controls, 97 of 2,768 with decay blocked.
- MAGE: 39 people, 15 whose allele counts at the two variants differ and 24 whose counts agree.

## Not in this repository yet

- The full table of 662 scored variants and the SpliceAI and Pangolin screen code.
- The MAGE counting script (it reuses the scanner in `iqgap1_test2_and_ase_code.txt`).
- An image file for Figure 2, which is a diagram drawn in the manuscript itself.

## Data sources

All inputs are public: the NHGRI-EBI GWAS Catalog, Ensembl, the GTEx Portal, the Open Targets Platform,
the FinnGen and BioBank Japan PheWeb portals, gnomAD, ArrayExpress (E-GEUV-1, E-MTAB-9330) and the
European Nucleotide Archive (PRJNA851328).

## License

No license has been chosen yet.
