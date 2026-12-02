# bulk-RNA-seq-with-labels
47disease_9234samples_4113control
# Transcriptional convergence does not imply genetic convergence

Analysis code and intermediate data for the manuscript:

> **"Transcriptional convergence does not imply genetic convergence: shared proliferation programs across epithelial cancers and inflammatory bowel disease share no germline architecture"** (*Communications Biology*).

## Overview

We harmonized public multi-organ bulk RNA-sequencing data (TCGA + GEO) with manually curated diagnostic labels, derived a disease-level molecular comorbidity network, and tested whether transcriptional convergence is accompanied by genetic convergence using LD Score Regression (LDSC) and two-sample Mendelian randomization (MR).

## Data at a glance

- **47 disease phenotypes** across **17 organs**
- **9,234 disease samples** and **1,048 unique control samples** (organ-matched; controls are reused across diseases within the same organ)
- 47 disease-level log2 fold-change profiles over a shared gene universe (11,108 genes)

## Disease sample manifest

| #   | Disease                        | Organ           | Disease samples | Paired controls* |
| ---:| ------------------------------ | --------------- | ---------------:| ----------------:|
| 1   | non_eosinophilic_polyp         | nasal           | 5               | 32               |
| 2   | HN                             | kidney          | 6               | 178              |
| 3   | LN                             | kidney          | 6               | 178              |
| 4   | T2D                            | pancreas        | 7               | 148              |
| 5   | CD                             | colorectum      | 9               | 70               |
| 6   | eCRSwNP                        | nasal           | 9               | 32               |
| 7   | CRC                            | colorectum      | 10              | 70               |
| 8   | DCM                            | heart           | 10              | 5                |
| 9   | Intestinal_metaplasia          | stomach         | 10              | 46               |
| 10  | ICM                            | heart           | 11              | 5                |
| 11  | NASH                           | liver           | 11              | 80               |
| 12  | Allergic_rhinitis              | nasal           | 22              | 32               |
| 13  | Intestinal_type                | stomach         | 23              | 46               |
| 14  | Adenoma                        | colorectum      | 25              | 70               |
| 15  | UC                             | colorectum      | 27              | 70               |
| 16  | AKI                            | kidney          | 39              | 178              |
| 17  | AD                             | skin            | 46              | 46               |
| 18  | ADPKD                          | kidney          | 51              | 178              |
| 19  | NAFLD                          | liver           | 53              | 80               |
| 20  | cSCC                           | skin            | 53              | 46               |
| 21  | DN                             | kidney          | 59              | 178              |
| 22  | nephrotic_syndrome_unspecified | kidney          | 68              | 178              |
| 23  | Crohn_disease                  | small_intestine | 70              | 9                |
| 24  | IgAN                           | kidney          | 74              | 178              |
| 25  | Psoriasis                      | skin            | 96              | 46               |
| 26  | Diffuse_type                   | stomach         | 107             | 46               |
| 27  | Serous                         | uterus          | 122             | 35               |
| 28  | MN                             | kidney          | 125             | 178              |
| 29  | MCD                            | kidney          | 130             | 178              |
| 30  | PDAC                           | pancreas        | 139             | 148              |
| 31  | READ                           | colorectum      | 166             | 70               |
| 32  | FSGS                           | kidney          | 166             | 178              |
| 33  | KIRP                           | kidney          | 281             | 178              |
| 34  | GBM                            | brain           | 285             | 5                |
| 35  | LIHC                           | liver           | 369             | 80               |
| 36  | Endometrioid                   | uterus          | 383             | 35               |
| 37  | BLCA                           | bladder         | 408             | 19               |
| 38  | STAD                           | stomach         | 412             | 46               |
| 39  | COAD                           | colorectum      | 470             | 70               |
| 40  | LGG                            | brain           | 483             | 5                |
| 41  | LUSC                           | lung            | 501             | 110              |
| 42  | PRAD                           | prostate        | 501             | 52               |
| 43  | THCA                           | thyroid         | 505             | 59               |
| 44  | HNSC                           | head_neck       | 520             | 44               |
| 45  | KIRC                           | kidney          | 537             | 178              |
| 46  | LUAD                           | lung            | 746             | 110              |
| 47  | BRCA                           | breast          | 1078            | 110              |

> \* `Paired controls` = organ-matched normal samples used in that disease's differential-expression contrast. Because multiple diseases within one organ share the same control cohort, this column is **not additive**; the deduplicated control total across organs is **1,048**.

## Repository structure

```
epithelial-convergence/
├── README.md
├── data/
│   ├── DEG_summary.csv                       # 47-disease DEG manifest (this table)
│   ├── disease_similarity.csv                # 47×47 similarity matrix
│   ├── epithelial_cancer_shared_genes.csv    # shared proliferation genes
│   ├── epithelial_cancer_extended_shared_genes.csv
│   ├── gi_tract_shared_genes.csv             # GI-tract shared genes
│   ├── epithelial_cancer_enrichment.csv      # enrichment (Table 3)
│   ├── gi_tract_enrichment.csv
│   └── Supplementary_Table1-5.csv            # submission supplements
├── figures/
│   └── Figure1-6.png
├── scripts/
│   ├── build_log2cpm.py                      # data integration + normalization
│   ├── refine_labels.py                      # curated label back-fill
│   ├── deg_normalized.py                     # differential expression
│   ├── axis_enrichment.py                    # shared program + enrichment
│   ├── draw_comorbidity_network.py           # comorbidity network figure
│   └── ldsc_rg/
│       ├── run_ldsc_rs.py                    # LDSC genetic correlation
│       └── run_mr.py                         # two-sample MR
└── results/
    ├── ldsc_rg_all_pairs.csv                # LDSC all pairs (Table 4)
    └── mr_results.csv                        # MR results (Table 5)
```

## Primary data sources

- TCGA: https://portal.gdc.cancer.gov
- GEO: https://www.ncbi.nlm.nih.gov/geo
- FinnGen R12: https://www.finngen.fi

## License

- Data: CC-BY-4.0
- Code: MIT

## Citation

[待填：论文正式引用格式，投后补]
