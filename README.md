# IQGAP1 rs2074585: data and code

Data tables, code and figure files for the paper
"A common IQGAP1 variant removes a frame-breaking splice acceptor at an allergy and basophil locus".

## Layout

| Folder | What it holds |
|---|---|
| `data/screen/` | The 21 splice hits with their SpliceAI and Pangolin scores, and the GTEx splice-QTL records for them (releases 8 and 10). |
| `data/finemapping/` | Open Targets Platform credible sets that contain rs2074585 or the insertion rs59240733, with the posterior for each variant. |
| `data/rna/` | Per-person or per-sample counts for the four RNA tests: Geuvadis junction reads (test 1), the decay block in E-MTAB-9330 (test 2), allele-specific expression in Geuvadis, and MAGE. |
| `data/biobank/` | FinnGen release 12 associations of rs2074585 with all 2,470 endpoints, the same scan compared with the insertion, and GWAS Catalog associations. |
| `code/` | The scripts that produced the tables above. |
| `figures/` | Image files for Figures 4 to 7. |

## Code

| File | Produces |
|---|---|
| `gtex_sqtl_lookup_v8.py`, `gtex_sqtl_lookup_v10.py` | `data/screen/gtex_*` |
| `opentargets_query.py`, `IQGAP1_finemapping.py` | `data/finemapping/iqgap1_open_targets_credible_sets.csv` |
| `iqgap1_test1_geuvadis_code.txt` | `data/rna/iqgap1_test1_per_sample.csv` and Figure 4. Four scripts in one file, run in the order pull, count, chk, fin. They need the E-GEUV-1 sample table (`sdrf.txt`) and the two variants cut from `GEUVADIS.chr15.PH1PH2_465.IMPFRQFILT_BIALLELIC_PH.annotv2.genotypes.vcf.gz` (`two.vcf`). |
| `iqgap1_test2_and_ase_code.txt` | `data/rna/iqgap1_test2_per_sample.csv`, `data/rna/iqgap1_ase_per_person.csv`, Figures 5 and 6. The file also holds the rules that were fixed before counting. |
| `finngen_phewas.py` | `data/biobank/*` |

## Counts to check against the paper

- Geuvadis: 459 people, 63 upstream reads (45 in G/G, 18 in G/A, 0 in A/A).
- Decay block: 1 of 441 junction fragments upstream in controls, 97 of 2,768 with decay blocked.
- MAGE: 39 people, 15 whose allele counts at the two variants differ and 24 whose counts agree.

## Not in this repository yet

- The full table of 662 scored variants and the SpliceAI and Pangolin screen code.
- The MAGE counting script (it reuses the scanner in `iqgap1_test2_and_ase_code.txt`).
- Image files for Figures 1, 2, 3 and 8.

## Data sources

All inputs are public: the NHGRI-EBI GWAS Catalog, Ensembl, the GTEx Portal, the Open Targets Platform,
the FinnGen and BioBank Japan PheWeb portals, gnomAD, ArrayExpress (E-GEUV-1, E-MTAB-9330) and the
European Nucleotide Archive (PRJNA851328).

## License

No license has been chosen yet.
