# Task A Summary

## Value / Feasibility

- Scientific value: 9/10
- Feasibility in 48h: 8/10

## Data source

- Primary source: NMDC Bio-Scales Populus study `nmdc:sty-11-r2h77870`.
- Study page: https://api.microbiomedata.org/studies/nmdc:sty-11-r2h77870
- MAG archive: https://data.microbiomedata.org/data/nmdc:omprc-11-0d5x1287/nmdc:wfmag-12-snpex953.1/nmdc_wfmag-12-snpex953.1_hqmq_bin.zip
- Raw metagenome generation record used to reach the MAG archive: `nmdc:omprc-11-0d5x1287`
- MAG analysis record: `nmdc:wfmag-12-snpex953.1`

## Selected MAGs

- Selected bins: 3300046727_52
- Strict selection criteria applied: completeness >= 80% and contamination < 5% whenever available.
- Selected bin metadata: completeness 87.32%, contamination 3.42%, gene count 3407.

## Gene counts

- Total genes parsed from selected MAG bins: 3360
- Annotated genes in selected MAG bins: 2454
- Dark matter genes in selected MAG bins: 906
- Balanced analysis subset: 1812 genes total
- Subset split: 906 annotated, 906 dark matter

## Methods

Functional annotation was taken from the NMDC MAG bundle itself, using the per-bin GFF annotations (`ko`, `pfam`, `cog`, `ec_number`, `cath_funfam`, and `product_source`). Dark matter was defined conservatively as predicted ORFs with a hypothetical-product call or no functional hits in the MAG bundle. Annotated genes were grouped into broad, reviewable functional categories using product-name / annotation keywords as a fallback instead of KEGG/Pfam pathway IDs.

ESM2 embeddings were generated with `facebook/esm2_t33_650M_UR50D` by mean pooling the last hidden state over each protein sequence. UMAP used `n_neighbors=15`, `min_dist=0.1`, and cosine distance after a 50-component PCA pre-reduction.

## Quantitative result

- Full-set kNN coherence statistic (k=5): 0.047
- Full-set random-label baseline: 0.043 ± 0.027
- Full-set permutation p-value: 3.437e-01
- Named-function kNN coherence statistic (k=5, excluding `other_annotated`): 0.361
- Named-function random-label baseline: 0.205 ± 0.079
- Named-function lift over shuffled baseline: 0.156
- Named-function permutation p-value: 4.196e-02

## Limitations

- I used the curated NMDC MAG bin archive rather than re-calling ORFs with pyrodigal, because the archive already contained the MAG-level protein FASTAs and annotation tables needed for a reproducible preliminary figure.
- This is a single Bio-Scales MAG-focused proof of concept, not a full study-wide survey.
- The category labels are broad, fallback functional classes derived from MAG annotations, not a KEGG pathway hierarchy.

## Reproducibility artifacts

- Script: [`run_taskA.py`](./run_taskA.py)
- Selected genes: [`data/processed/genes_selected.csv`](./data/processed/genes_selected.csv)
- All parsed genes: [`data/processed/genes_all.csv`](./data/processed/genes_all.csv)
- Embeddings: [`data/processed/embeddings.npy`](./data/processed/embeddings.npy)
- UMAP coords: [`data/processed/umap_coords.csv`](./data/processed/umap_coords.csv)
- Metrics: [`data/processed/metrics.json`](./data/processed/metrics.json)
- Manifest: [`data/processed/manifest.json`](./data/processed/manifest.json)

## Output

- PDF: [`fig_esm2_dark_matter_umap.pdf`](./fig_esm2_dark_matter_umap.pdf)
- PNG: [`fig_esm2_dark_matter_umap.png`](./fig_esm2_dark_matter_umap.png)
