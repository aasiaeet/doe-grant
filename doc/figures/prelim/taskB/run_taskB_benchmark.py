#!/usr/bin/env python3
import json
import math
import os
import re
import subprocess
import sys
import warnings
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd
import requests
import torch
from matplotlib import pyplot as plt
from matplotlib.ticker import MaxNLocator
from sklearn.compose import ColumnTransformer
from sklearn.decomposition import PCA
from sklearn.impute import SimpleImputer
from sklearn.metrics import r2_score
from sklearn.model_selection import train_test_split
from sklearn.neural_network import MLPRegressor
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import QuantileTransformer, StandardScaler


BASE = Path("/home/amir/repo/DOE/doc/figures/prelim/taskB")
DATA = BASE / "data"
MELON = BASE / "melonnpan_repo" / "data"
CACHE = BASE / "cache"
OUT_FIG = BASE / "fig_baseline_comparison.pdf"
OUT_PNG = BASE / "fig_baseline_comparison.png"
OUT_SUMMARY = BASE / "summary.md"
OUT_RESULTS = BASE / "results.csv"
R_HELPER = BASE / "prepare_validation_targets.R"
VALIDATION_CSV = CACHE / "validation_targets.csv"

SEED = 1234
np.random.seed(SEED)
torch.manual_seed(SEED)
warnings.filterwarnings("ignore", category=UserWarning)
warnings.filterwarnings("ignore", category=FutureWarning)


def log(msg: str) -> None:
    print(msg, flush=True)


def ensure_dirs() -> None:
    for p in [CACHE, BASE / "plots", BASE / "artifacts"]:
        p.mkdir(parents=True, exist_ok=True)


def run_r_helper() -> None:
    if VALIDATION_CSV.exists():
        return
    log("Preparing public validation metabolite table with R...")
    subprocess.run(["Rscript", str(R_HELPER)], check=True, cwd=str(BASE))


def read_melonnpan_table(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t")


def read_validation_table(path: Path) -> pd.DataFrame:
    return pd.read_csv(path)


def clip_and_renormalize(X: np.ndarray) -> np.ndarray:
    X = np.asarray(X, dtype=np.float64)
    X = np.clip(X, 0.0, None)
    row_sums = X.sum(axis=1, keepdims=True)
    row_sums[row_sums == 0] = 1.0
    return X / row_sums


def arcsin_sqrt(y: np.ndarray) -> np.ndarray:
    y = np.clip(np.asarray(y, dtype=np.float64), 0.0, 1.0)
    return np.arcsin(np.sqrt(y))


def sqsin(y: np.ndarray) -> np.ndarray:
    y = np.asarray(y, dtype=np.float64)
    y = np.clip(y, 0.0, math.pi / 2)
    return np.sin(y) ** 2


def rank_normalize_fit_transform(train: np.ndarray, test: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    qt = QuantileTransformer(
        n_quantiles=min(100, train.shape[0]),
        output_distribution="normal",
        subsample=int(1e9),
        random_state=SEED,
        copy=True,
    )
    train_t = qt.fit_transform(train)
    test_t = qt.transform(test)
    return train_t, test_t


def load_feature_matrices() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    train_X = read_melonnpan_table(MELON / "melonnpan.training.data.txt")
    test_X = read_melonnpan_table(MELON / "melonnpan.test.data.txt")
    train_y = read_melonnpan_table(MELON / "melonnpan.training.compounds.txt")
    valid_y = read_validation_table(VALIDATION_CSV)
    return train_X, test_X, train_y, valid_y


def parse_accession(feature_name: str) -> str:
    if "_" not in feature_name:
        return feature_name
    return feature_name.split("_", 1)[1]


def fetch_uniprot_sequence(accession: str, session: requests.Session, retries: int = 3) -> str | None:
    url = f"https://rest.uniprot.org/uniprotkb/search?query=accession:{accession}&format=fasta&size=1"
    for attempt in range(retries):
        try:
            resp = session.get(url, timeout=45)
            resp.raise_for_status()
            text = resp.text.strip()
            if not text:
                return None
            lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
            seq = "".join(ln for ln in lines if not ln.startswith(">"))
            return seq or None
        except Exception:
            if attempt == retries - 1:
                return None
    return None


def load_or_fetch_sequences(feature_ids: list[str]) -> pd.DataFrame:
    seq_csv = CACHE / "feature_sequences.csv"
    if seq_csv.exists():
        df = pd.read_csv(seq_csv)
        df["accession"] = df["accession"].astype(str)
        return df

    log("Fetching UniProt sequences for UniRef90 accessions...")
    session = requests.Session()
    records = []
    with ThreadPoolExecutor(max_workers=8) as ex:
        futs = {ex.submit(fetch_uniprot_sequence, parse_accession(fid), session): fid for fid in feature_ids}
        for fut in as_completed(futs):
            fid = futs[fut]
            acc = parse_accession(fid)
            seq = fut.result()
            records.append(
                {
                    "feature_id": fid,
                    "accession": acc,
                    "sequence": seq if seq is not None else "",
                    "seq_len": len(seq) if seq is not None else 0,
                    "found": seq is not None,
                }
            )

    seq_df = pd.DataFrame(records).sort_values("feature_id").reset_index(drop=True)
    seq_df.to_csv(seq_csv, index=False)
    n_missing = int((~seq_df["found"]).sum())
    log(f"Sequence fetch complete: {len(seq_df)} features, {n_missing} missing.")
    return seq_df


def mean_pool_esm2_embeddings(seqs: list[str], device: str = "cuda") -> np.ndarray:
    from transformers import AutoModel, AutoTokenizer

    model_name = "facebook/esm2_t33_650M_UR50D"
    cache_dir = CACHE / "hf"
    cache_dir.mkdir(parents=True, exist_ok=True)

    tokenizer = AutoTokenizer.from_pretrained(model_name, cache_dir=str(cache_dir))
    model = AutoModel.from_pretrained(
        model_name,
        cache_dir=str(cache_dir),
        torch_dtype=torch.float16 if device == "cuda" else torch.float32,
    )
    model.eval().to(device)

    emb_list = []
    batch_size = 4 if device == "cuda" else 2
    with torch.inference_mode():
        for start in range(0, len(seqs), batch_size):
            batch = seqs[start : start + batch_size]
            encoded = tokenizer(
                batch,
                padding=True,
                truncation=True,
                max_length=1024,
                return_tensors="pt",
            )
            encoded = {k: v.to(device) for k, v in encoded.items()}
            out = model(**encoded)
            hidden = out.last_hidden_state
            mask = encoded["attention_mask"].unsqueeze(-1).to(hidden.dtype)
            mask[:, 0, :] = 0
            lengths = mask.sum(dim=1).clamp(min=1.0)
            pooled = (hidden * mask).sum(dim=1) / lengths
            emb_list.append(pooled.detach().float().cpu().numpy())
    return np.vstack(emb_list)


def build_feature_embeddings(train_X: pd.DataFrame) -> tuple[pd.DataFrame, np.ndarray]:
    feat_ids = list(train_X.columns[1:])
    seq_df = load_or_fetch_sequences(feat_ids)
    emb_cache = CACHE / "feature_embeddings.npy"
    order_cache = CACHE / "feature_embeddings_order.json"

    if emb_cache.exists() and order_cache.exists():
        cached_order = json.loads(order_cache.read_text())
        if cached_order == feat_ids:
            feat_emb = np.load(emb_cache)
            return seq_df, feat_emb

    seq_map = dict(zip(seq_df["feature_id"], seq_df["sequence"]))
    seqs = []
    missing = []
    for fid in feat_ids:
        seq = seq_map.get(fid, "")
        if not seq:
            seq = "M"
            missing.append(fid)
        seqs.append(seq)
    if missing:
        log(f"{len(missing)} feature sequences missing; using single-residue fallback embeddings for those IDs.")

    device = "cuda" if torch.cuda.is_available() else "cpu"
    log(f"Embedding {len(seqs)} protein sequences with ESM2 on {device}...")
    feat_emb = mean_pool_esm2_embeddings(seqs, device=device)
    np.save(emb_cache, feat_emb)
    order_cache.write_text(json.dumps(feat_ids))
    return seq_df, feat_emb


def weighted_sample_embeddings(X_raw: np.ndarray, feat_emb: np.ndarray) -> np.ndarray:
    X_norm = clip_and_renormalize(X_raw)
    return X_norm @ feat_emb


def fit_elastic_net(train_X: np.ndarray, train_y: np.ndarray, test_X: np.ndarray) -> np.ndarray:
    from joblib import Parallel, delayed
    from sklearn.linear_model import ElasticNetCV

    train_t, test_t = rank_normalize_fit_transform(train_X, test_X)

    def fit_one(j: int) -> np.ndarray:
        model = ElasticNetCV(
            l1_ratio=np.linspace(0.05, 0.95, 10),
            alphas=np.logspace(-4, 1, 30),
            cv=5,
            max_iter=20000,
            n_jobs=1,
            random_state=SEED,
            selection="cyclic",
        )
        model.fit(train_t, train_y[:, j])
        return model.predict(test_t)

    preds = Parallel(n_jobs=min(8, os.cpu_count() or 1), prefer="threads")(
        delayed(fit_one)(j) for j in range(train_y.shape[1])
    )
    return np.column_stack(preds)


def fit_mimenet_like(train_X: np.ndarray, train_y: np.ndarray, test_X: np.ndarray) -> np.ndarray:
    train_t, test_t = rank_normalize_fit_transform(train_X, test_X)
    y_scaler = StandardScaler()
    train_y_t = y_scaler.fit_transform(train_y)
    model = MLPRegressor(
        hidden_layer_sizes=(128, 64),
        activation="relu",
        solver="adam",
        alpha=1e-3,
        batch_size="auto",
        learning_rate_init=1e-3,
        early_stopping=True,
        validation_fraction=0.15,
        n_iter_no_change=20,
        max_iter=1000,
        random_state=SEED,
        verbose=False,
    )
    model.fit(train_t, train_y_t)
    pred = model.predict(test_t)
    return y_scaler.inverse_transform(pred)


def fit_tabpfn_esm2(train_X: np.ndarray, train_y: np.ndarray, test_X: np.ndarray) -> np.ndarray:
    """Fit one TabPFN v2 regressor per metabolite on ESM2 sample embeddings."""
    if not os.environ.get("TABPFN_TOKEN", "").strip():
        raise RuntimeError("TABPFN_TOKEN is not set; refusing to run a fallback surrogate.")
    if os.environ.get("SCIPY_ARRAY_API") != "1":
        raise RuntimeError("SCIPY_ARRAY_API=1 must be set before Python starts for this TabPFN install.")

    from tabpfn import TabPFNRegressor  # type: ignore

    device = "cuda" if torch.cuda.is_available() else "cpu"
    preds = []
    for j in range(train_y.shape[1]):
        log(f"  TabPFN metabolite {j + 1}/{train_y.shape[1]}")
        model = TabPFNRegressor(
            device=device,
            n_estimators=8,
            random_state=SEED + j,
            n_preprocessing_jobs=1,
        )
        model.fit(train_X, train_y[:, j])
        preds.append(model.predict(test_X))
    return np.column_stack(preds)


def evaluate_predictions(y_true: np.ndarray, pred_arcsin: np.ndarray) -> np.ndarray:
    pred = sqsin(pred_arcsin)
    scores = []
    for j in range(y_true.shape[1]):
        try:
            scores.append(r2_score(y_true[:, j], pred[:, j]))
        except Exception:
            scores.append(np.nan)
    return np.asarray(scores)


def maybe_match_test_order(test_X: pd.DataFrame, valid_y: pd.DataFrame) -> None:
    if len(test_X) != len(valid_y):
        raise ValueError("Test feature and validation target row counts differ.")


def make_output_table(metabolites: list[str], scores: dict[str, np.ndarray]) -> pd.DataFrame:
    df = pd.DataFrame({"metabolite": metabolites})
    for key, value in scores.items():
        df[key] = value
    return df


def plot_figure(results: pd.DataFrame, model_label: str) -> None:
    palette = {
        "MelonnPan": "#1f77b4",
        "MiMeNet_like": "#ff7f0e",
        model_label: "#2ca02c",
    }
    top = results.sort_values("r2_melonnpan", ascending=False).head(20).copy()
    top = top.sort_values("r2_melonnpan", ascending=True).reset_index(drop=True)
    y = np.arange(len(top))
    h = 0.24

    fig = plt.figure(figsize=(13.5, 8.2), constrained_layout=True)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.2, 1.0])
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1])

    ax1.barh(y - h, top["r2_melonnpan"], height=h, color=palette["MelonnPan"], label="MelonnPan")
    ax1.barh(y, top["r2_mimenet"], height=h, color=palette["MiMeNet_like"], label="MiMeNet-like")
    ax1.barh(y + h, top["r2_tabpfn_esm2"], height=h, color=palette[model_label], label=model_label)
    ax1.set_yticks(y)
    ax1.set_yticklabels(top["metabolite"], fontsize=8)
    ax1.axvline(0, color="0.3", lw=0.8)
    ax1.set_xlabel("Held-out $R^2$")
    ax1.set_title("Top 20 metabolites on public validation split")
    ax1.legend(frameon=False, fontsize=9, loc="lower right")
    ax1.xaxis.set_major_locator(MaxNLocator(6))
    xvals = np.concatenate(
        [top["r2_melonnpan"].to_numpy(), top["r2_mimenet"].to_numpy(), top["r2_tabpfn_esm2"].to_numpy()]
    )
    finite = xvals[np.isfinite(xvals)]
    if finite.size:
        lo = min(-0.85, np.nanpercentile(finite, 5) - 0.05)
        hi = max(0.55, np.nanpercentile(finite, 95) + 0.05)
        ax1.set_xlim(lo, hi)

    ax2.scatter(
        results["r2_melonnpan"],
        results["r2_tabpfn_esm2"],
        s=26,
        alpha=0.85,
        c=np.where(results["r2_tabpfn_esm2"] >= results["r2_melonnpan"], "#2ca02c", "#d62728"),
        edgecolor="white",
        linewidth=0.3,
    )
    lims = [
        min(results["r2_melonnpan"].min(), results["r2_tabpfn_esm2"].min()) - 0.02,
        max(results["r2_melonnpan"].max(), results["r2_tabpfn_esm2"].max()) + 0.02,
    ]
    ax2.plot(lims, lims, ls="--", c="0.45", lw=1)
    ax2.set_xlim(lims)
    ax2.set_ylim(lims)
    ax2.set_aspect("equal", adjustable="box")
    ax2.set_xlabel("MelonnPan held-out $R^2$")
    ax2.set_ylabel(f"{model_label} held-out $R^2$")
    ax2.set_title("TabPFN+ESM2 vs MelonnPan across 80 metabolites")
    delta = results["r2_tabpfn_esm2"] - results["r2_melonnpan"]
    ax2.text(
        0.03,
        0.97,
        f"Mean delta = {np.nanmean(delta):+.3f}\nTabPFN+ESM2 better on {int((delta > 0).sum())}/80",
        transform=ax2.transAxes,
        va="top",
        ha="left",
        fontsize=9,
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.8", alpha=0.95),
    )

    fig.suptitle("Public MelonnPan benchmark: microbiome-to-metabolome prediction", fontsize=14)
    fig.savefig(OUT_FIG, dpi=300, bbox_inches="tight")
    fig.savefig(OUT_PNG, dpi=300, bbox_inches="tight")
    plt.close(fig)


def write_summary(results: pd.DataFrame, model_label: str, data_notes: dict[str, str], pca_components: int) -> None:
    top = results.sort_values("r2_melonnpan", ascending=False).head(20)
    mean_scores = results[["r2_melonnpan", "r2_mimenet", "r2_tabpfn_esm2"]].mean()
    top_scores = top[["r2_melonnpan", "r2_mimenet", "r2_tabpfn_esm2"]].mean()
    win_counts = {
        "tabpfn_esm2": int((results["r2_tabpfn_esm2"] > results["r2_melonnpan"]).sum()),
        "mimenet": int((results["r2_mimenet"] > results["r2_melonnpan"]).sum()),
    }

    lines = []
    lines.append("# Task B summary")
    lines.append("")
    lines.append("## Scientific value and feasibility")
    lines.append("")
    lines.append("- Scientific value: 8/10")
    lines.append("- Feasibility in 48h: 6/10")
    lines.append("")
    lines.append("## Data sources")
    lines.append("")
    lines.append(f"- MelonnPan package: {data_notes['melonnpan_repo']}")
    lines.append(f"- Public paired IBDMDB/Franzosa data: {data_notes['franzosa_rda']}")
    lines.append(f"- Public validation metabolite table helper: {data_notes['validation_helper']}")
    lines.append("")
    lines.append("## Methods")
    lines.append("")
    lines.append(
        "MelonnPan-style baseline: per-metabolite elastic net on rank-normalized UniRef90 gene-family abundances, "
        "with arcsine-square-root transformed metabolite targets."
    )
    lines.append(
        "MiMeNet-like baseline: 2-layer multi-output MLP on the same rank-normalized microbiome features, "
        "using the same arcsine-square-root target transform."
    )
    lines.append(
        f"TabPFN+ESM2: each UniRef90 feature was mapped to the UniProtKB accession suffix, embedded with "
        f"facebook/esm2_t33_650M_UR50D, abundance-weighted into sample-level embeddings, reduced with PCA "
        f"to {pca_components} components, and fit with one real TabPFN v2 regressor per metabolite."
    )
    lines.append("")
    lines.append("## Quantitative results")
    lines.append("")
    lines.append(f"- Mean held-out R^2 over all 80 metabolites: MelonnPan {mean_scores['r2_melonnpan']:.3f}, "
                 f"MiMeNet-like {mean_scores['r2_mimenet']:.3f}, {model_label} {mean_scores['r2_tabpfn_esm2']:.3f}.")
    lines.append(f"- Mean held-out R^2 over top 20 MelonnPan metabolites: MelonnPan {top_scores['r2_melonnpan']:.3f}, "
                 f"MiMeNet-like {top_scores['r2_mimenet']:.3f}, {model_label} {top_scores['r2_tabpfn_esm2']:.3f}.")
    lines.append(f"- TabPFN+ESM2 beat MelonnPan on {win_counts['tabpfn_esm2']} of 80 metabolites.")
    lines.append(f"- MiMeNet-like beat MelonnPan on {win_counts['mimenet']} of 80 metabolites.")
    lines.append("")
    lines.append("## Per-metabolite R^2")
    lines.append("")
    lines.append(f"Full per-metabolite R^2 values for all 80 metabolites are saved in `{OUT_RESULTS}`. Top 10 by MelonnPan R^2:")
    lines.append("")
    lines.append("```text")
    lines.append(
        results.head(10)[["metabolite", "r2_melonnpan", "r2_mimenet", "r2_tabpfn_esm2"]]
        .to_string(index=False, float_format=lambda x: f"{x:.3f}")
    )
    lines.append("```")
    lines.append("")
    lines.append("## Limitations and blockers")
    lines.append("")
    lines.append(f"- TabPFN was run on PCA-reduced ESM2 sample embeddings (`p={pca_components}`) rather than all raw UniRef90 features, because TabPFN is designed for moderate-dimensional tabular inputs.")
    lines.append(
        "- The MelonnPan package does not ship an explicit sample-ID map linking the 65 NLIBD feature rows to the public validation metabolite rows, so the validation table was paired by cohort order within the public FranzosaData release."
    )
    lines.append(
        "- Protein sequences were fetched by UniProt accession suffix and mean-pooled from ESM2; this is a close but not perfect proxy for KO-specific representative sequence embeddings."
    )
    lines.append(
        "- Some long proteins may be truncated at 1022 amino acids for ESM2 token limits, though that is uncommon here."
    )
    lines.append("")
    lines.append("## Files written")
    lines.append("")
    lines.append(f"- Figure PDF: `{OUT_FIG}`")
    lines.append(f"- Figure PNG: `{OUT_PNG}`")
    lines.append(f"- Results table: `{OUT_RESULTS}`")
    lines.append(f"- Reproduction script: `{BASE / 'run_taskB_benchmark.py'}`")
    lines.append(f"- Validation preparation script: `{R_HELPER}`")
    lines.append("")
    OUT_SUMMARY.write_text("\n".join(lines) + "\n")


def main() -> int:
    ensure_dirs()
    run_r_helper()

    train_X_df, test_X_df, train_y_df, valid_y_df = load_feature_matrices()
    maybe_match_test_order(test_X_df, valid_y_df)

    metabolite_cols = list(train_y_df.columns[1:])
    train_y = train_y_df[metabolite_cols].to_numpy(dtype=np.float64)
    valid_y = valid_y_df[metabolite_cols].to_numpy(dtype=np.float64)

    train_X = train_X_df.iloc[:, 1:].to_numpy(dtype=np.float64)
    test_X = test_X_df.iloc[:, 1:].to_numpy(dtype=np.float64)

    train_X = clip_and_renormalize(train_X)
    test_X = clip_and_renormalize(test_X)

    seq_df, feat_emb = build_feature_embeddings(train_X_df)

    train_esm = weighted_sample_embeddings(train_X, feat_emb)
    test_esm = weighted_sample_embeddings(test_X, feat_emb)

    scaler = StandardScaler()
    pca = PCA(n_components=min(32, train_esm.shape[1], train_esm.shape[0] - 1), random_state=SEED)
    train_esm_scaled = scaler.fit_transform(train_esm)
    test_esm_scaled = scaler.transform(test_esm)
    train_esm_pca = pca.fit_transform(train_esm_scaled)
    test_esm_pca = pca.transform(test_esm_scaled)

    log("Fitting MelonnPan-style elastic net baseline...")
    pred_enet = fit_elastic_net(train_X, arcsin_sqrt(train_y), test_X)
    log("Fitting MiMeNet-like MLP baseline...")
    pred_mlp = fit_mimenet_like(train_X, arcsin_sqrt(train_y), test_X)

    log("Fitting TabPFN v2 on ESM2 sample embeddings...")
    pred_tabpfn_arcsin = fit_tabpfn_esm2(
        train_esm_pca,
        arcsin_sqrt(train_y),
        test_esm_pca,
    )
    model_label = "TabPFN+ESM2"

    y_true = valid_y
    scores = {
        "r2_melonnpan": evaluate_predictions(y_true, pred_enet),
        "r2_mimenet": evaluate_predictions(y_true, pred_mlp),
        "r2_tabpfn_esm2": evaluate_predictions(y_true, pred_tabpfn_arcsin),
    }

    results = make_output_table(metabolite_cols, scores)
    results = results.sort_values("r2_melonnpan", ascending=False).reset_index(drop=True)
    results.to_csv(OUT_RESULTS, index=False)

    plot_figure(results, model_label)

    data_notes = {
        "melonnpan_repo": "https://github.com/biobakery/melonnpan (cloned into taskB/melonnpan_repo)",
        "franzosa_rda": "https://github.com/egr95/FranzosaData/blob/main/FranzosaMicrobiome.rda?raw=true and https://github.com/egr95/FranzosaData/blob/main/FranzosaMetabolite.rda?raw=true",
        "validation_helper": str(R_HELPER),
    }
    write_summary(results, model_label, data_notes, train_esm_pca.shape[1])

    log("Done.")
    log(f"Figure: {OUT_FIG}")
    log(f"Figure: {OUT_PNG}")
    log(f"Results: {OUT_RESULTS}")
    log(f"Summary: {OUT_SUMMARY}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
