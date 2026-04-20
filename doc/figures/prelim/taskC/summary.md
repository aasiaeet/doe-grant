# Task C: ICP-style recovery of synthetic rhizosphere control points

## Value and feasibility estimates

- Scientific value: 7/10. This directly supports the causal-control-point claim, but it is synthetic rather than DOE real-data evidence.
- Feasibility in 48 hours: 10/10. The full experiment runs on CPU in a few minutes and is reproducible from `sim_code.py`.

## Data source

Synthetic structural causal model generated locally. No external dataset was used.

The simulator mimics the Bio-Scales genotype x environment structure with:

- 27 plant genotypes.
- 50 microbial gene modules.
- 10 metabolite modules.
- 5 unobserved environmental confounders.
- 3 invariant true gene-to-metabolite causal edges: [(4, 1), (17, 6), (38, 3)].
- 20 environment-specific confounded gene-metabolite links.

Primary ROC panel uses 2 environments with 120 observations per environment. The environment-sweep panel uses 2, 3, 4, 5, 8, and 10 environments with 20 simulation replicates each.

## Methods

Naive baseline: rank all 50 x 10 = 500 candidate gene-metabolite pairs by absolute Spearman correlation across pooled observations.

ICP-style invariant screen: residualize gene and metabolite modules against observed genotype and environment indicators, fit a multivariate ridge model separately within each environment for each metabolite, then score each gene-metabolite pair by strong mean coefficient, consistent coefficient sign, and low cross-environment coefficient heterogeneity. This is a fast multivariate screening approximation to invariant causal prediction for preliminary visualization, not a full exhaustive subset ICP implementation.

All random seeds are fixed from seed `20260419`. Code, pair-level scores, and sweep summaries are saved in this directory.

## Key quantitative result

For the two-environment SCM:

- Spearman correlation AUC: 0.700.
- ICP-style invariance AUC: 0.998.
- Top-3 recovery: Spearman 0/3 true edges; ICP-style invariance 2/3 true edges.
- Top-10 recovery: Spearman 0/3 true edges; ICP-style invariance 3/3 true edges.

Across the environment sweep, the mean AUC at 10 environments was:

```text
              method  mean_auc   sd_auc  mean_top10_recovery
ICP-style invariance  0.982763 0.025153                 2.35
Spearman correlation  0.901543 0.046728                 0.40
```

## Limitations and caveats

- This is simulation evidence, not validation on Bio-Scales or WHONDRS.
- The implemented invariant score is an ICP-style multivariate screen rather than exhaustive subset ICP. Full Phase I analysis should run proper subset ICP or sparse ICP per metabolite module, with bootstrap stability and compositional-data handling.
- The simulator is designed to highlight a setting where unstable environment-specific confounding is strong. It demonstrates the conceptual advantage of invariance under the stated SCM, not a universal guarantee.
- Only observed genotype and environment indicators are controlled; latent confounders remain unobserved by design.

## Output files

- `fig_icp_synthetic.pdf`
- `fig_icp_synthetic.png`
- `sim_code.py`
- `data/pair_scores_two_env.csv`
- `environment_sweep_results.csv`
- `environment_sweep_summary.csv`
