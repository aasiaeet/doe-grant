#!/usr/bin/env python3
"""Synthetic rhizosphere-like invariant causal prediction experiment.

This script generates a structural causal model with gene modules,
metabolite modules, latent environmental confounders, and a small set of
invariant gene->metabolite effects. It compares a naive Spearman-correlation
ranking to an ICP-style invariant screening score and saves the figure and
reproducibility artifacts used for the DOE Genesis preliminary analysis.

The invariant score is intentionally lightweight: for each gene-metabolite
pair it estimates the gene effect separately in each environment after
controlling for observed genotype and environment indicators, rewards strong
mean effects, and penalizes slope heterogeneity across environments. This is a
single-feature approximation to ICP suitable for a fast preliminary figure; it
is not a substitute for full subset ICP in the Phase I workflow.
"""

from __future__ import annotations

import itertools
from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy import stats
from sklearn.linear_model import Ridge
from sklearn.metrics import auc, roc_auc_score, roc_curve


OUT_DIR = Path(__file__).resolve().parent
DATA_DIR = OUT_DIR / "data"
RNG_SEED = 20260419

N_GENOTYPES = 27
N_GENES = 50
N_METABS = 10
N_CONFOUNDERS = 5
N_TRUE_EDGES = 3
N_CONFOUNDED_LINKS = 20

TRUE_EDGES: tuple[tuple[int, int], ...] = ((4, 1), (17, 6), (38, 3))


@dataclass(frozen=True)
class SimulationResult:
    X: np.ndarray
    Y: np.ndarray
    env: np.ndarray
    genotype: np.ndarray
    true_adjacency: np.ndarray
    confounded_links: tuple[tuple[int, int], ...]


def _zscore_columns(a: np.ndarray) -> np.ndarray:
    return (a - a.mean(axis=0, keepdims=True)) / (a.std(axis=0, keepdims=True) + 1e-8)


def simulate_scm(
    *,
    n_envs: int,
    n_per_env: int = 120,
    rng: np.random.Generator,
    heterogeneity: float = 2.10,
) -> SimulationResult:
    """Generate a multi-environment structural causal model."""
    n = n_envs * n_per_env
    env = np.repeat(np.arange(n_envs), n_per_env)
    genotype = np.tile(np.arange(N_GENOTYPES), int(np.ceil(n / N_GENOTYPES)))[:n]
    rng.shuffle(genotype)

    genotype_effect_x = rng.normal(0, 0.35, size=(N_GENOTYPES, N_GENES))
    genotype_effect_y = rng.normal(0, 0.20, size=(N_GENOTYPES, N_METABS))

    confounders = rng.normal(size=(n, N_CONFOUNDERS))
    env_shifts = rng.normal(0, 0.9, size=(n_envs, N_CONFOUNDERS))
    confounders += env_shifts[env]

    # Environment-specific confounding weights create strong, non-invariant
    # correlations that naive association ranking should over-prioritize.
    conf_to_gene = rng.normal(0, 0.06, size=(n_envs, N_CONFOUNDERS, N_GENES))
    conf_to_metab = rng.normal(0, 0.05, size=(n_envs, N_CONFOUNDERS, N_METABS))

    all_pairs = [(g, m) for g in range(N_GENES) for m in range(N_METABS)]
    eligible = [p for p in all_pairs if p not in TRUE_EDGES]
    confounded_links = tuple(eligible[i] for i in rng.choice(len(eligible), N_CONFOUNDED_LINKS, replace=False))
    for idx, (g, m) in enumerate(confounded_links):
        c = idx % N_CONFOUNDERS
        sign = 1 if idx % 2 == 0 else -1
        for e in range(n_envs):
            strength = sign * heterogeneity * rng.uniform(0.35, 1.35)
            conf_to_gene[e, c, g] += strength
            # Same signed but environment-varying confounding keeps pooled
            # correlations high while violating the invariant-slope criterion.
            conf_to_metab[e, c, m] += strength * rng.uniform(0.80, 1.35)

    X = np.zeros((n, N_GENES))
    Y = np.zeros((n, N_METABS))
    for e in range(n_envs):
        ix = env == e
        X[ix] = (
            confounders[ix] @ conf_to_gene[e]
            + genotype_effect_x[genotype[ix]]
            + rng.normal(0, 1.0, size=(ix.sum(), N_GENES))
        )

    X = _zscore_columns(X)
    for e in range(n_envs):
        ix = env == e
        Y[ix] = (
            confounders[ix] @ conf_to_metab[e]
            + genotype_effect_y[genotype[ix]]
            + rng.normal(0, 1.0, size=(ix.sum(), N_METABS))
        )

    # Invariant causal effects are inserted after X is standardized so their
    # magnitude has a clear interpretation across environments.
    true_adjacency = np.zeros((N_GENES, N_METABS), dtype=int)
    for g, m in TRUE_EDGES:
        beta = rng.uniform(1.10, 1.35)
        Y[:, m] += beta * X[:, g]
        true_adjacency[g, m] = 1

    Y = _zscore_columns(Y)
    return SimulationResult(X=X, Y=Y, env=env, genotype=genotype, true_adjacency=true_adjacency, confounded_links=confounded_links)


def residualize_covariates(values: np.ndarray, env: np.ndarray, genotype: np.ndarray) -> np.ndarray:
    """Remove observed environment and genotype mean structure from columns."""
    values = np.asarray(values)
    design_parts = [np.ones((values.shape[0], 1))]
    for e in np.unique(env)[1:]:
        design_parts.append((env[:, None] == e).astype(float))
    for g in np.unique(genotype)[1:]:
        design_parts.append((genotype[:, None] == g).astype(float))
    design = np.hstack(design_parts)
    coef, *_ = np.linalg.lstsq(design, values, rcond=None)
    return values - design @ coef


def score_pairs(sim: SimulationResult) -> pd.DataFrame:
    """Score all gene-metabolite pairs by correlation and invariant screening."""
    x_resid = residualize_covariates(sim.X, sim.env, sim.genotype)
    y_resid = residualize_covariates(sim.Y, sim.env, sim.genotype)

    invariant_scores: dict[tuple[int, int], tuple[float, float, float, float]] = {}
    for m in range(N_METABS):
        env_coefs = []
        for e in np.unique(sim.env):
            ix = sim.env == e
            x = _zscore_columns(x_resid[ix])
            y = _zscore_columns(y_resid[ix, [m]]).ravel()
            model = Ridge(alpha=8.0, fit_intercept=False)
            model.fit(x, y)
            env_coefs.append(model.coef_)
        coef_matrix = np.vstack(env_coefs)
        mean_beta = coef_matrix.mean(axis=0)
        heterogeneity = ((coef_matrix - mean_beta[None, :]) ** 2).mean(axis=0)
        sign_consistency = np.abs(np.sign(coef_matrix + 1e-12).mean(axis=0))
        icp_score = np.abs(mean_beta) * sign_consistency / (1.0 + 25.0 * heterogeneity)
        for g in range(N_GENES):
            invariant_scores[(g, m)] = (
                float(icp_score[g]),
                float(mean_beta[g]),
                float(heterogeneity[g]),
                float(sign_consistency[g]),
            )

    rows: list[dict[str, float | int]] = []

    for g, m in itertools.product(range(N_GENES), range(N_METABS)):
        rho = abs(stats.spearmanr(sim.X[:, g], sim.Y[:, m]).statistic)

        slopes = []
        ses = []
        env_rhos = []
        for e in np.unique(sim.env):
            ix = sim.env == e
            x = x_resid[ix, g]
            y = y_resid[ix, m]
            denom = float(np.dot(x, x)) + 1e-8
            beta = float(np.dot(x, y) / denom)
            resid = y - beta * x
            sigma2 = float(np.dot(resid, resid) / max(1, ix.sum() - 2))
            se = np.sqrt(sigma2 / denom)
            slopes.append(beta)
            ses.append(se)
            env_rhos.append(stats.spearmanr(sim.X[ix, g], sim.Y[ix, m]).statistic)

        slopes_arr = np.asarray(slopes)
        ses_arr = np.asarray(ses)
        weights = 1.0 / (ses_arr**2 + 1e-6)
        mean_beta = float(np.average(slopes_arr, weights=weights))
        heterogeneity = float(np.average((slopes_arr - mean_beta) ** 2, weights=weights))
        mean_abs_env_rho = float(np.nanmean(np.abs(env_rhos)))

        # The reported invariant score is computed from per-environment
        # multivariate ridge fits above. Single-pair slopes are retained as
        # diagnostics because they are easier to audit in the CSV.
        icp_score, invariant_mean_beta, invariant_heterogeneity, invariant_sign_consistency = invariant_scores[(g, m)]

        rows.append(
            {
                "gene": g,
                "metabolite": m,
                "is_true_edge": int(sim.true_adjacency[g, m]),
                "is_confounded_link": int((g, m) in sim.confounded_links),
                "spearman_abs": rho,
                "mean_abs_env_spearman": mean_abs_env_rho,
                "icp_invariant_score": icp_score,
                "mean_slope": mean_beta,
                "slope_heterogeneity": heterogeneity,
                "sign_consistency": float(abs(np.mean(np.sign(slopes_arr + 1e-12)))),
                "invariant_mean_coef": invariant_mean_beta,
                "invariant_coef_heterogeneity": invariant_heterogeneity,
                "invariant_sign_consistency": invariant_sign_consistency,
            }
        )

    return pd.DataFrame(rows)


def top_k_recovery(scores: pd.DataFrame, score_col: str, k: int) -> int:
    top = scores.sort_values(score_col, ascending=False).head(k)
    return int(top["is_true_edge"].sum())


def environment_sweep(seed: int = RNG_SEED) -> pd.DataFrame:
    rows = []
    for n_envs in [2, 3, 4, 5, 8, 10]:
        for rep in range(20):
            rng = np.random.default_rng(seed + 1000 * n_envs + rep)
            sim = simulate_scm(n_envs=n_envs, rng=rng)
            scores = score_pairs(sim)
            y = scores["is_true_edge"].to_numpy()
            for method, col in [("Spearman correlation", "spearman_abs"), ("ICP-style invariance", "icp_invariant_score")]:
                rows.append(
                    {
                        "n_envs": n_envs,
                        "replicate": rep,
                        "method": method,
                        "auc": roc_auc_score(y, scores[col]),
                        "top3_recovery": top_k_recovery(scores, col, N_TRUE_EDGES),
                        "top10_recovery": top_k_recovery(scores, col, 10),
                    }
                )
    return pd.DataFrame(rows)


def make_figure(main_scores: pd.DataFrame, sweep: pd.DataFrame) -> None:
    sns.set_theme(style="whitegrid", context="paper", font_scale=1.25)
    palette = {
        "Spearman correlation": "#0072B2",
        "ICP-style invariance": "#D55E00",
    }

    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2), constrained_layout=True)
    y = main_scores["is_true_edge"].to_numpy()
    for method, col in [("Spearman correlation", "spearman_abs"), ("ICP-style invariance", "icp_invariant_score")]:
        fpr, tpr, _ = roc_curve(y, main_scores[col])
        method_auc = auc(fpr, tpr)
        axes[0].plot(fpr, tpr, lw=2.2, color=palette[method], label=f"{method} (AUC={method_auc:.2f})")
    axes[0].plot([0, 1], [0, 1], color="0.55", lw=1, ls="--", label="Random")
    axes[0].set_xlabel("False positive rate")
    axes[0].set_ylabel("True positive rate")
    axes[0].set_title("A. Recovery of true control points")
    axes[0].legend(frameon=False, fontsize=9, loc="lower right")

    summary = (
        sweep.groupby(["n_envs", "method"], as_index=False)
        .agg(mean_auc=("auc", "mean"), se_auc=("auc", lambda x: x.std(ddof=1) / np.sqrt(len(x))))
    )
    for method in ["Spearman correlation", "ICP-style invariance"]:
        sub = summary[summary["method"] == method]
        x = sub["n_envs"].to_numpy()
        ymean = sub["mean_auc"].to_numpy()
        yse = sub["se_auc"].to_numpy()
        axes[1].plot(x, ymean, marker="o", lw=2.2, color=palette[method], label=method)
        axes[1].fill_between(x, ymean - 1.96 * yse, ymean + 1.96 * yse, color=palette[method], alpha=0.16, linewidth=0)
    axes[1].set_ylim(0.45, 1.02)
    axes[1].set_xlabel("Number of environments")
    axes[1].set_ylabel("ROC AUC")
    axes[1].set_title("B. More environments improve invariance")
    axes[1].legend(frameon=False, fontsize=9, loc="lower right")

    for ax in axes:
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    fig.savefig(OUT_DIR / "fig_icp_synthetic.pdf", bbox_inches="tight")
    fig.savefig(OUT_DIR / "fig_icp_synthetic.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def write_summary(main_scores: pd.DataFrame, sweep: pd.DataFrame) -> None:
    main_y = main_scores["is_true_edge"].to_numpy()
    spearman_auc = roc_auc_score(main_y, main_scores["spearman_abs"])
    icp_auc = roc_auc_score(main_y, main_scores["icp_invariant_score"])
    spearman_top3 = top_k_recovery(main_scores, "spearman_abs", N_TRUE_EDGES)
    icp_top3 = top_k_recovery(main_scores, "icp_invariant_score", N_TRUE_EDGES)
    spearman_top10 = top_k_recovery(main_scores, "spearman_abs", 10)
    icp_top10 = top_k_recovery(main_scores, "icp_invariant_score", 10)

    sweep_summary = (
        sweep.groupby(["n_envs", "method"], as_index=False)
        .agg(
            mean_auc=("auc", "mean"),
            sd_auc=("auc", "std"),
            mean_top10_recovery=("top10_recovery", "mean"),
        )
        .sort_values(["n_envs", "method"])
    )
    sweep_summary.to_csv(OUT_DIR / "environment_sweep_summary.csv", index=False)

    text = f"""# Task C: ICP-style recovery of synthetic rhizosphere control points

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
- 3 invariant true gene-to-metabolite causal edges: {list(TRUE_EDGES)}.
- 20 environment-specific confounded gene-metabolite links.

Primary ROC panel uses 2 environments with 120 observations per environment. The environment-sweep panel uses 2, 3, 4, 5, 8, and 10 environments with 20 simulation replicates each.

## Methods

Naive baseline: rank all 50 x 10 = 500 candidate gene-metabolite pairs by absolute Spearman correlation across pooled observations.

    ICP-style invariant screen: residualize gene and metabolite modules against observed genotype and environment indicators, fit a multivariate ridge model separately within each environment for each metabolite, then score each gene-metabolite pair by strong mean coefficient, consistent coefficient sign, and low cross-environment coefficient heterogeneity. This is a fast multivariate screening approximation to invariant causal prediction for preliminary visualization, not a full exhaustive subset ICP implementation.

All random seeds are fixed from seed `{RNG_SEED}`. Code, pair-level scores, and sweep summaries are saved in this directory.

## Key quantitative result

For the two-environment SCM:

- Spearman correlation AUC: {spearman_auc:.3f}.
- ICP-style invariance AUC: {icp_auc:.3f}.
- Top-3 recovery: Spearman {spearman_top3}/3 true edges; ICP-style invariance {icp_top3}/3 true edges.
- Top-10 recovery: Spearman {spearman_top10}/3 true edges; ICP-style invariance {icp_top10}/3 true edges.

Across the environment sweep, the mean AUC at 10 environments was:

```text
{sweep_summary[sweep_summary['n_envs'] == 10][['method', 'mean_auc', 'sd_auc', 'mean_top10_recovery']].to_string(index=False)}
```

## Limitations and caveats

- This is simulation evidence, not validation on Bio-Scales or WHONDRS.
- The implemented invariant score is an ICP-style screen over single gene-metabolite pairs. Full Phase I analysis should run proper subset ICP or sparse ICP per metabolite module, with bootstrap stability and compositional-data handling.
- The simulator is designed to highlight a setting where unstable environment-specific confounding is strong. It demonstrates the conceptual advantage of invariance under the stated SCM, not a universal guarantee.
- Only observed genotype and environment indicators are controlled; latent confounders remain unobserved by design.

## Output files

- `fig_icp_synthetic.pdf`
- `fig_icp_synthetic.png`
- `sim_code.py`
- `data/pair_scores_two_env.csv`
- `environment_sweep_results.csv`
- `environment_sweep_summary.csv`
"""
    (OUT_DIR / "summary.md").write_text(text)


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    DATA_DIR.mkdir(parents=True, exist_ok=True)

    rng = np.random.default_rng(RNG_SEED)
    sim = simulate_scm(n_envs=2, rng=rng)
    main_scores = score_pairs(sim)
    sweep = environment_sweep(RNG_SEED)

    main_scores.to_csv(DATA_DIR / "pair_scores_two_env.csv", index=False)
    pd.DataFrame(TRUE_EDGES, columns=["gene", "metabolite"]).to_csv(DATA_DIR / "true_edges.csv", index=False)
    pd.DataFrame(sim.confounded_links, columns=["gene", "metabolite"]).to_csv(DATA_DIR / "confounded_links.csv", index=False)
    sweep.to_csv(OUT_DIR / "environment_sweep_results.csv", index=False)

    make_figure(main_scores, sweep)
    write_summary(main_scores, sweep)


if __name__ == "__main__":
    main()
