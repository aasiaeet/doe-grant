# Task B summary

## Scientific value and feasibility

- Scientific value: 8/10
- Feasibility in 48h: 6/10

## Data sources

- MelonnPan package: https://github.com/biobakery/melonnpan (cloned into taskB/melonnpan_repo)
- Public paired IBDMDB/Franzosa data: https://github.com/egr95/FranzosaData/blob/main/FranzosaMicrobiome.rda?raw=true and https://github.com/egr95/FranzosaData/blob/main/FranzosaMetabolite.rda?raw=true
- Public validation metabolite table helper: /home/amir/repo/DOE/doc/figures/prelim/taskB/prepare_validation_targets.R

## Methods

MelonnPan-style baseline: per-metabolite elastic net on rank-normalized UniRef90 gene-family abundances, with arcsine-square-root transformed metabolite targets.
MiMeNet-like baseline: 2-layer multi-output MLP on the same rank-normalized microbiome features, using the same arcsine-square-root target transform.
TabPFN+ESM2: each UniRef90 feature was mapped to the UniProtKB accession suffix, embedded with facebook/esm2_t33_650M_UR50D, abundance-weighted into sample-level embeddings, reduced with PCA to 32 components, and fit with one real TabPFN v2 regressor per metabolite.

## Quantitative results

- Mean held-out R^2 over all 80 metabolites: MelonnPan -0.019, MiMeNet-like -0.241, TabPFN+ESM2 -0.035.
- Mean held-out R^2 over top 20 MelonnPan metabolites: MelonnPan 0.271, MiMeNet-like -0.104, TabPFN+ESM2 0.211.
- TabPFN+ESM2 beat MelonnPan on 38 of 80 metabolites.
- MiMeNet-like beat MelonnPan on 11 of 80 metabolites.

## Per-metabolite R^2

Full per-metabolite R^2 values for all 80 metabolites are saved in `/home/amir/repo/DOE/doc/figures/prelim/taskB/results.csv`. Top 10 by MelonnPan R^2:

```text
            metabolite  r2_melonnpan  r2_mimenet  r2_tabpfn_esm2
  C18-neg_Cluster_0832         0.497       0.092           0.440
  C18-neg_Cluster_0930         0.494       0.153           0.390
   C8-pos_Cluster_0878         0.412      -0.212           0.401
HILIC-pos_Cluster_1486         0.397      -0.116           0.308
  C18-neg_Cluster_2021         0.357      -0.230           0.227
HILIC-pos_Cluster_0379         0.303      -0.030           0.380
HILIC-pos_Cluster_2093         0.259      -0.297           0.260
  C18-neg_Cluster_0833         0.256      -0.213           0.127
HILIC-neg_Cluster_0125         0.252      -0.313           0.111
   C8-pos_Cluster_0341         0.238      -0.121           0.105
```

## Limitations and blockers

- TabPFN was run on PCA-reduced ESM2 sample embeddings (`p=32`) rather than all raw UniRef90 features, because TabPFN is designed for moderate-dimensional tabular inputs.
- The MelonnPan package does not ship an explicit sample-ID map linking the 65 NLIBD feature rows to the public validation metabolite rows, so the validation table was paired by cohort order within the public FranzosaData release.
- Protein sequences were fetched by UniProt accession suffix and mean-pooled from ESM2; this is a close but not perfect proxy for KO-specific representative sequence embeddings.
- Some long proteins may be truncated at 1022 amino acids for ESM2 token limits, though that is uncommon here.

## Files written

- Figure PDF: `/home/amir/repo/DOE/doc/figures/prelim/taskB/fig_baseline_comparison.pdf`
- Figure PNG: `/home/amir/repo/DOE/doc/figures/prelim/taskB/fig_baseline_comparison.png`
- Results table: `/home/amir/repo/DOE/doc/figures/prelim/taskB/results.csv`
- Reproduction script: `/home/amir/repo/DOE/doc/figures/prelim/taskB/run_taskB_benchmark.py`
- Validation preparation script: `/home/amir/repo/DOE/doc/figures/prelim/taskB/prepare_validation_targets.R`
