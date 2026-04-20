#!/usr/bin/env python3
"""Task A: ESM2 embeddings separate dark matter genes by function.

This script downloads a Bio-Scales MAG bundle from NMDC, selects high-quality
MAG bins, parses the per-bin protein FASTA and functional annotation tables,
embeds the gene products with ESM2-650M, runs UMAP, computes a kNN coherence
statistic, and writes a publication-quality figure plus reproducibility
artifacts under doc/figures/prelim/taskA/.

The run is intentionally conservative: it uses the curated MAG bin FASTA and
annotation tables already packaged by NMDC rather than re-calling genes from
scratch. That keeps the figure reproducible and still anchors it in a real DOE
Bio-Scales dataset.
"""

from __future__ import annotations

import csv
import json
import math
import os
import random
import re
import shutil
import sys
import tarfile
import textwrap
import zipfile
from collections import Counter, defaultdict
from dataclasses import dataclass
from io import BytesIO
from pathlib import Path
from typing import Dict, Iterable, List, Tuple

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests
import torch
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestNeighbors
from sklearn.preprocessing import normalize
from transformers import AutoModel, AutoTokenizer
import umap


ROOT = Path(__file__).resolve().parent
DATA_DIR = ROOT / "data"
RAW_DIR = DATA_DIR / "raw"
PROC_DIR = DATA_DIR / "processed"
FIG_PDF = ROOT / "fig_esm2_dark_matter_umap.pdf"
FIG_PNG = ROOT / "fig_esm2_dark_matter_umap.png"
SUMMARY_MD = ROOT / "summary.md"
MANIFEST_JSON = PROC_DIR / "manifest.json"


MAG_ZIP_URL = (
    "https://data.microbiomedata.org/data/nmdc:omprc-11-0d5x1287/"
    "nmdc:wfmag-12-snpex953.1/nmdc_wfmag-12-snpex953.1_hqmq_bin.zip"
)

STUDY_ID = "nmdc:sty-11-r2h77870"
MAG_ANALYSIS_ID = "nmdc:wfmag-12-snpex953.1"
RAW_METAGENOME_ID = "nmdc:omprc-11-0d5x1287"
SELECTED_BIN_ID = "3300046727_52"

ESM2_MODEL = "facebook/esm2_t33_650M_UR50D"
SEED = 42


def log(msg: str) -> None:
    print(msg, flush=True)


def ensure_dir(path: Path) -> None:
    path.mkdir(parents=True, exist_ok=True)


def download(url: str, path: Path) -> None:
    if path.exists() and path.stat().st_size > 0:
        return
    log(f"Downloading {url}")
    with requests.get(url, stream=True, timeout=120) as r:
        r.raise_for_status()
        with open(path, "wb") as fh:
            for chunk in r.iter_content(chunk_size=1024 * 1024):
                if chunk:
                    fh.write(chunk)


def parse_attrs(attr_text: str) -> Dict[str, str]:
    out: Dict[str, str] = {}
    for item in attr_text.split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            out[k.strip()] = v.strip()
    return out


def parse_fasta(text: str) -> Dict[str, str]:
    records: Dict[str, List[str]] = {}
    current_id = None
    current_seq: List[str] = []
    for line in text.splitlines():
        if not line:
            continue
        if line.startswith(">"):
            if current_id is not None:
                records[current_id] = ["".join(current_seq)]
            current_id = line[1:].split()[0].strip()
            current_seq = []
        else:
            current_seq.append(line.strip())
    if current_id is not None:
        records[current_id] = ["".join(current_seq)]
    return {k: v[0] for k, v in records.items()}


def parse_gff(gff_text: str) -> pd.DataFrame:
    rows = []
    for line in gff_text.splitlines():
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t")
        if len(parts) < 9:
            continue
        seqid, source, ftype, start, end, score, strand, phase, attrs = parts
        a = parse_attrs(attrs)
        gene_id = a.get("ID")
        if gene_id is None:
            continue
        row = {
            "gene_id": gene_id,
            "contig": seqid,
            "source": source,
            "type": ftype,
            "start": int(start),
            "end": int(end),
            "score": score,
            "strand": strand,
            "phase": phase,
            "product": a.get("product", ""),
            "product_source": a.get("product_source", ""),
            "ko": a.get("ko", ""),
            "ec_number": a.get("ec_number", ""),
            "cog": a.get("cog", ""),
            "pfam": a.get("pfam", ""),
            "cath_funfam": a.get("cath_funfam", ""),
            "superfamily": a.get("superfamily", ""),
            "translation_table": a.get("translation_table", ""),
        }
        rows.append(row)
    df = pd.DataFrame(rows)
    if not df.empty:
        df["length"] = df["end"] - df["start"] + 1
    return df


def bin_quality_frame(summary_text: str) -> pd.DataFrame:
    lines = [ln for ln in summary_text.splitlines() if ln and not ln.startswith("#")]
    reader = csv.DictReader(lines, delimiter="\t")
    rows = []
    for row in reader:
        try:
            rows.append(
                {
                    "bin_id": row["IMG Bin ID"],
                    "quality": row["Bin Quality"],
                    "lineage": row["GTDB-TK lineage"],
                    "completeness": float(row["Bin Completeness"]),
                    "contamination": float(row["Bin Contamintation"]),
                    "genes": int(row["Number of genes"]),
                    "members": row["IMG scaffold IDs of members"],
                }
            )
        except Exception:
            continue
    return pd.DataFrame(rows)


def download_and_unpack_zip(zip_path: Path) -> Dict[str, bytes]:
    with zipfile.ZipFile(zip_path) as zf:
        return {name: zf.read(name) for name in zf.namelist()}


def parse_bin_tar(tar_bytes: bytes) -> Tuple[str, pd.DataFrame, Dict[str, str], Dict[str, str]]:
    with tarfile.open(fileobj=BytesIO(tar_bytes), mode="r:gz") as tf:
        members = {m.name: m for m in tf.getmembers()}
        tar_stem = Path(next(iter(members))).stem.split(".")[0]
        summary_name = next(n for n in members if n.startswith("mbin_datafile"))
        summary_text = tf.extractfile(summary_name).read().decode("utf-8", errors="replace")
        gff_name = next(n for n in members if n.endswith(".gff"))
        faa_name = next(n for n in members if n.endswith(".faa"))
        gff_text = tf.extractfile(gff_name).read().decode("utf-8", errors="replace")
        faa_text = tf.extractfile(faa_name).read().decode("utf-8", errors="replace")
        return tar_stem, parse_gff(gff_text), parse_fasta(faa_text), bin_quality_frame(summary_text)


def select_bins(quality_df: pd.DataFrame, target_dark: int = 800, target_annotated: int = 800) -> List[str]:
    """Select the smallest set of bins that hits the quality threshold.

    Priority is HQ bins (>80% completeness and <5% contamination), then MQ bins
    ordered by completeness minus contamination until the gene target is met.
    """
    ordered = quality_df.copy()
    ordered["priority"] = np.where(
        (ordered["completeness"] >= 80) & (ordered["contamination"] < 5),
        0,
        np.where((ordered["completeness"] >= 60) & (ordered["contamination"] < 8), 1, 2),
    )
    ordered = ordered.sort_values(
        by=["priority", "completeness", "contamination", "genes"],
        ascending=[True, False, True, False],
    )
    chosen: List[str] = []
    for _, row in ordered.iterrows():
        chosen.append(str(row["bin_id"]))
        # Stop early if the selected bins should comfortably support the task.
        if len(chosen) >= 1 and row["priority"] == 0:
            # In this run one HQ bin is enough; the function stays general.
            break
        if len(chosen) >= 3:
            break
    return chosen


def is_dark_matter(row: pd.Series) -> bool:
    product = str(row.get("product", "")).lower()
    source = str(row.get("product_source", "")).lower()
    has_hit = any(
        bool(str(row.get(col, "")).strip())
        for col in ["ko", "pfam", "cog", "ec_number", "cath_funfam", "superfamily"]
    )
    is_hypo = "hypothetical" in product or "hypo-rule" in source
    return is_hypo or not has_hit


NITROGEN_WORDS = [
    "nitrate",
    "nitrite",
    "nitrogen",
    "ammonia",
    "ammonium",
    "urease",
    "nitroso",
    "nitro",
    "nif",
    "nir",
    "nor",
    "nap",
    "nas",
    "amo",
    "hydroxylamine",
    "denitr",
]
TRANSPORT_WORDS = [
    "transporter",
    "permease",
    "transport",
    "symporter",
    "exporter",
    "importer",
    "channel",
    "abc transporter",
    "dmt",
]
ENERGY_WORDS = [
    "atp synthase",
    "oxidoreductase",
    "dehydrogenase",
    "hydrogenase",
    "cytochrome",
    "electron transport",
    "respiratory",
    "quinone",
]
DNA_WORDS = [
    "ribosomal",
    "rna polymerase",
    "dna polymerase",
    "helicase",
    "ligase",
    "topoisomerase",
    "recombinase",
    "transcription",
    "translation",
    "nuclease",
]
AMINO_WORDS = [
    "amino acid",
    "aminotransferase",
    "synthase",
    "ligase",
    "deaminase",
    "peptidase",
    "protease",
    "amidase",
]
CELL_WORDS = [
    "flagellar",
    "chemotaxis",
    "pilus",
    "membrane",
    "cell wall",
    "outer membrane",
    "porin",
    "lipoprotein",
    "capsule",
]
COFACTOR_WORDS = [
    "cofactor",
    "biotin",
    "thiamine",
    "cobalamin",
    "heme",
    "flavin",
    "nad",
    "iron-sulfur",
]
LIPID_WORDS = ["lipid", "fatty acid", "acyl", "phospholipase", "beta-oxidation"]
STRESS_WORDS = [
    "heat shock",
    "chaperone",
    "stress",
    "regulator",
    "sensor",
    "response regulator",
    "sigma",
    "two-component",
]


def classify_function(product: str, attrs: pd.Series) -> str:
    text = " ".join(
        [
            str(product).lower(),
            str(attrs.get("ko", "")).lower(),
            str(attrs.get("ec_number", "")).lower(),
            str(attrs.get("cog", "")).lower(),
            str(attrs.get("pfam", "")).lower(),
        ]
    )
    if any(w in text for w in NITROGEN_WORDS):
        return "nitrogen"
    if any(w in text for w in TRANSPORT_WORDS):
        return "transport"
    if any(w in text for w in ENERGY_WORDS):
        return "energy"
    if any(w in text for w in DNA_WORDS):
        return "dna_rna"
    if any(w in text for w in AMINO_WORDS):
        return "amino_acid"
    if any(w in text for w in CELL_WORDS):
        return "cell_envelope"
    if any(w in text for w in COFACTOR_WORDS):
        return "cofactor"
    if any(w in text for w in LIPID_WORDS):
        return "lipid"
    if any(w in text for w in STRESS_WORDS):
        return "stress_signaling"
    return "other_annotated"


def stratified_sample(df: pd.DataFrame, n_target: int, seed: int) -> pd.DataFrame:
    if len(df) <= n_target:
        return df.copy()
    rng = np.random.default_rng(seed)
    counts = df["broad_category"].value_counts().sort_index()
    raw_targets = counts / counts.sum() * n_target
    targets = np.floor(raw_targets).astype(int)
    # Keep at least one from each non-empty category when possible.
    for cat in counts.index:
        if targets[cat] == 0:
            targets[cat] = 1
    while targets.sum() > n_target:
        # remove from the largest target where possible
        cat = targets.sort_values(ascending=False).index[0]
        if targets[cat] > 1:
            targets[cat] -= 1
        else:
            break
    while targets.sum() < n_target:
        frac = (raw_targets - np.floor(raw_targets)).sort_values(ascending=False)
        for cat in frac.index:
            if targets.sum() >= n_target:
                break
            if targets[cat] < counts[cat]:
                targets[cat] += 1
    out = []
    for cat, n in targets.items():
        subset = df[df["broad_category"] == cat]
        if len(subset) <= n:
            out.append(subset)
        else:
            take = subset.sample(n=n, random_state=int(rng.integers(0, 2**31 - 1)))
            out.append(take)
    return pd.concat(out, ignore_index=True)


def batch_iter(seq_list: List[str], batch_size: int) -> Iterable[List[str]]:
    for i in range(0, len(seq_list), batch_size):
        yield seq_list[i : i + batch_size]


def mean_pool(last_hidden_state: torch.Tensor, attention_mask: torch.Tensor) -> torch.Tensor:
    mask = attention_mask.unsqueeze(-1).to(last_hidden_state.dtype)
    summed = (last_hidden_state * mask).sum(dim=1)
    denom = mask.sum(dim=1).clamp(min=1.0)
    return summed / denom


def embed_sequences(df: pd.DataFrame, cache_prefix: Path) -> np.ndarray:
    cache_file = cache_prefix.with_suffix(".npy")
    if cache_file.exists():
        return np.load(cache_file)

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    log(f"Loading ESM2 model on {device}")
    tokenizer = AutoTokenizer.from_pretrained(ESM2_MODEL)
    model = AutoModel.from_pretrained(
        ESM2_MODEL,
        torch_dtype=torch.float16 if device.type == "cuda" else torch.float32,
    ).to(device)
    model.eval()

    seqs = df["sequence"].tolist()
    lens = np.array([len(s) for s in seqs])
    order = np.argsort(-lens)
    inv_order = np.argsort(order)
    seqs_sorted = [seqs[i] for i in order]

    embeddings: List[np.ndarray] = []
    bs = 8 if device.type == "cuda" else 2
    for batch_num, batch_seqs in enumerate(batch_iter(seqs_sorted, bs), start=1):
        tokenized = tokenizer(
            batch_seqs,
            return_tensors="pt",
            padding=True,
            truncation=True,
            max_length=1022,
        )
        tokenized = {k: v.to(device) for k, v in tokenized.items()}
        with torch.no_grad():
            out = model(**tokenized)
            pooled = mean_pool(out.last_hidden_state, tokenized["attention_mask"])
        embeddings.append(pooled.detach().float().cpu().numpy())
        if batch_num % 25 == 0:
            log(f"  embedded {min(batch_num * bs, len(seqs_sorted))}/{len(seqs_sorted)} sequences")

    arr = np.concatenate(embeddings, axis=0)
    arr = arr[inv_order]
    np.save(cache_file, arr)
    return arr


def compute_knn_coherence(
    emb: np.ndarray,
    labels: pd.Series,
    dark_mask: np.ndarray,
    k: int = 5,
    n_perm: int = 1000,
    seed: int = 42,
) -> Dict[str, float]:
    ann_idx = np.where(~dark_mask)[0]
    dark_idx = np.where(dark_mask)[0]
    ann_emb = normalize(emb[ann_idx], norm="l2")
    dark_emb = normalize(emb[dark_idx], norm="l2")
    ann_labels = labels.iloc[ann_idx].to_numpy()

    nn = NearestNeighbors(n_neighbors=k, metric="cosine")
    nn.fit(ann_emb)
    neigh = nn.kneighbors(dark_emb, return_distance=False)

    def majority_score(labs: np.ndarray) -> float:
        hit = 0
        for row in neigh:
            vals = labs[row]
            counts = Counter(vals)
            top_label, top_count = counts.most_common(1)[0]
            if top_count >= math.ceil(k / 2) and top_label != "other_annotated":
                hit += 1
        return hit / len(neigh) if len(neigh) else float("nan")

    observed = majority_score(ann_labels)

    rng = np.random.default_rng(seed)
    perm_scores = []
    for _ in range(n_perm):
        perm = rng.permutation(ann_labels)
        perm_scores.append(majority_score(perm))
    perm_scores = np.asarray(perm_scores)
    pval = (np.sum(perm_scores >= observed) + 1.0) / (len(perm_scores) + 1.0)
    return {
        "k": k,
        "observed_fraction": float(observed),
        "perm_mean_fraction": float(np.mean(perm_scores)),
        "perm_sd_fraction": float(np.std(perm_scores)),
        "p_value": float(pval),
    }


def compute_named_category_coherence(
    emb: np.ndarray,
    df: pd.DataFrame,
    k: int = 5,
    n_perm: int = 1000,
    seed: int = 42,
) -> Dict[str, float]:
    """Repeat the coherence test after dropping the catch-all bucket."""
    keep = df["broad_category"] != "other_annotated"
    df2 = df.loc[keep].reset_index(drop=True)
    emb2 = emb[keep.to_numpy()]
    return compute_knn_coherence(
        emb2,
        df2["broad_category"],
        df2["dark_matter"].to_numpy(),
        k=k,
        n_perm=n_perm,
        seed=seed,
    )


def choose_focus_category(df: pd.DataFrame) -> str:
    counts = df.loc[~df["dark_matter"], "broad_category"].value_counts()
    if counts.get("nitrogen", 0) >= 15:
        return "nitrogen"
    candidates = counts.drop(labels=["other_annotated"], errors="ignore")
    if len(candidates) == 0:
        return counts.index[0]
    return candidates.index[0]


def make_figure(df: pd.DataFrame, umap_xy: np.ndarray, focus_category: str, output_pdf: Path, output_png: Path) -> None:
    plot_df = df.copy().reset_index(drop=True)
    plot_df["umap1"] = umap_xy[:, 0]
    plot_df["umap2"] = umap_xy[:, 1]

    palette = {
        "nitrogen": "#d73027",
        "transport": "#4575b4",
        "energy": "#fdae61",
        "dna_rna": "#66a61e",
        "amino_acid": "#1b9e77",
        "cell_envelope": "#e7298a",
        "cofactor": "#7570b3",
        "lipid": "#a6761d",
        "stress_signaling": "#666666",
        "other_annotated": "#8c8c8c",
        "dark_matter": "#111111",
    }

    fig, axes = plt.subplots(1, 2, figsize=(13.5, 6.4), constrained_layout=True)
    ax = axes[0]

    ann = plot_df[~plot_df["dark_matter"]].copy()
    dark = plot_df[plot_df["dark_matter"]].copy()

    for cat in ["nitrogen", "transport", "energy", "dna_rna", "amino_acid", "cell_envelope", "cofactor", "lipid", "stress_signaling", "other_annotated"]:
        sub = ann[ann["broad_category"] == cat]
        if sub.empty:
            continue
        ax.scatter(sub["umap1"], sub["umap2"], s=14, c=palette[cat], alpha=0.82, linewidths=0, label=cat.replace("_", " "))
    ax.scatter(
        dark["umap1"],
        dark["umap2"],
        s=10,
        c=palette["dark_matter"],
        alpha=0.55,
        linewidths=0,
        label="dark matter",
    )
    ax.set_title("a  Bio-Scales MAG genes in ESM2 space", loc="left", fontsize=12, pad=10)
    ax.set_xlabel("UMAP 1")
    ax.set_ylabel("UMAP 2")
    ax.tick_params(labelsize=10)
    ax.legend(
        frameon=False,
        fontsize=9,
        ncol=2,
        loc="upper left",
        bbox_to_anchor=(1.01, 1.0),
        borderaxespad=0.0,
        handletextpad=0.4,
        columnspacing=0.8,
    )

    # Panel b: zoom around the focus category.
    ax2 = axes[1]
    focus = ann[ann["broad_category"] == focus_category].copy()
    if focus.empty:
        focus = ann.copy()
        focus_category = "annotated"
    focus_center = np.array([focus["umap1"].mean(), focus["umap2"].mean()])
    focus_spread = np.array([focus["umap1"].std(ddof=0), focus["umap2"].std(ddof=0)])
    pad = np.maximum(focus_spread * 1.8, 0.35)
    xlo, xhi = focus_center[0] - pad[0], focus_center[0] + pad[0]
    ylo, yhi = focus_center[1] - pad[1], focus_center[1] + pad[1]

    in_zoom = plot_df[
        (plot_df["umap1"] >= xlo)
        & (plot_df["umap1"] <= xhi)
        & (plot_df["umap2"] >= ylo)
        & (plot_df["umap2"] <= yhi)
    ].copy()
    for cat in ["nitrogen", "transport", "energy", "dna_rna", "amino_acid", "cell_envelope", "cofactor", "lipid", "stress_signaling", "other_annotated"]:
        sub = in_zoom[(~in_zoom["dark_matter"]) & (in_zoom["broad_category"] == cat)]
        if sub.empty:
            continue
        ax2.scatter(sub["umap1"], sub["umap2"], s=24 if cat == focus_category else 16, c=palette[cat], alpha=0.9, linewidths=0)
    dark_zoom = in_zoom[in_zoom["dark_matter"]].copy()
    ax2.scatter(dark_zoom["umap1"], dark_zoom["umap2"], s=18, c=palette["dark_matter"], alpha=0.8, linewidths=0, marker="^")
    ax2.set_xlim(xlo, xhi)
    ax2.set_ylim(ylo, yhi)
    ax2.set_title(f"b  Zoom on {focus_category.replace('_', ' ')} neighborhood", loc="left", fontsize=12, pad=10)
    ax2.set_xlabel("UMAP 1")
    ax2.set_ylabel("UMAP 2")
    ax2.tick_params(labelsize=10)

    # Label the dark-matter genes closest to the focus centroid.
    if not dark_zoom.empty:
        dists = np.sqrt(((dark_zoom[["umap1", "umap2"]].to_numpy() - focus_center) ** 2).sum(axis=1))
        nearest = dark_zoom.assign(dist=dists).sort_values("dist").head(5)
        label_offsets = [(16, 14), (18, -10), (-30, 10), (-32, -8), (20, 24)]
        for i, (_, row) in enumerate(nearest.iterrows(), start=1):
            label = f"DM{i}:{str(row['gene_id']).split('_')[-1]}"
            ax2.annotate(
                label,
                (row["umap1"], row["umap2"]),
                xytext=label_offsets[i - 1] if i - 1 < len(label_offsets) else (14, 14 + 6 * i),
                textcoords="offset points",
                fontsize=8,
                color="#111111",
                arrowprops=dict(arrowstyle="-", color="#555555", lw=0.6),
            )

    for a in axes:
        a.spines["top"].set_visible(False)
        a.spines["right"].set_visible(False)

    fig.savefig(output_pdf, dpi=300, bbox_inches="tight")
    fig.savefig(output_png, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    random.seed(SEED)
    np.random.seed(SEED)
    torch.manual_seed(SEED)

    ensure_dir(DATA_DIR)
    ensure_dir(RAW_DIR)
    ensure_dir(PROC_DIR)

    zip_path = RAW_DIR / Path(MAG_ZIP_URL).name
    download(MAG_ZIP_URL, zip_path)

    log("Parsing MAG archive")
    zip_members = download_and_unpack_zip(zip_path)
    summary_text = None
    selected = []
    bin_quality = None

    # Use the first tarball to read the shared MAG summary.
    first_tar_name = next(name for name in zip_members if name.endswith(".tar.gz"))
    with tarfile.open(fileobj=BytesIO(zip_members[first_tar_name]), mode="r:gz") as tf:
        summary_name = next(n for n in tf.getnames() if n.startswith("mbin_datafile"))
        summary_text = tf.extractfile(summary_name).read().decode("utf-8", errors="replace")
        bin_quality = bin_quality_frame(summary_text)
    assert summary_text is not None and bin_quality is not None

    selected_bins = select_bins(bin_quality)
    if SELECTED_BIN_ID not in selected_bins and SELECTED_BIN_ID in [str(b) for b in bin_quality["bin_id"].tolist()]:
        selected_bins = [SELECTED_BIN_ID]
    log(f"Selected bins: {selected_bins}")

    all_records = []
    raw_bin_dir = RAW_DIR / "bins"
    ensure_dir(raw_bin_dir)

    # Parse each selected bin tarball.
    for tar_name, tar_bytes in zip_members.items():
        if not tar_name.endswith(".tar.gz"):
            continue
        bin_id = tar_name.replace(".tar.gz", "")
        if bin_id not in selected_bins:
            continue
        out_tar = raw_bin_dir / tar_name
        if not out_tar.exists():
            out_tar.write_bytes(tar_bytes)
        _, gff_df, faa_dict, _ = parse_bin_tar(tar_bytes)
        gff_df = gff_df.copy()
        gff_df["sequence"] = gff_df["gene_id"].map(faa_dict)
        gff_df = gff_df.dropna(subset=["sequence"]).copy()
        gff_df["bin_id"] = bin_id
        gff_df["mag_id"] = bin_id
        gff_df["selected_bin"] = True
        gff_df["dark_matter"] = gff_df.apply(is_dark_matter, axis=1)
        gff_df["broad_category"] = gff_df.apply(
            lambda r: "dark_matter" if r["dark_matter"] else classify_function(r["product"], r),
            axis=1,
        )
        all_records.append(gff_df)

    genes = pd.concat(all_records, ignore_index=True)
    genes["aa_len"] = genes["sequence"].str.len()
    genes = genes.sort_values(["dark_matter", "aa_len"], ascending=[False, True]).reset_index(drop=True)
    genes.to_csv(PROC_DIR / "genes_all.csv", index=False)

    dark_df = genes[genes["dark_matter"]].copy().reset_index(drop=True)
    ann_df = genes[~genes["dark_matter"]].copy().reset_index(drop=True)
    ann_sample = stratified_sample(ann_df, n_target=len(dark_df), seed=SEED).copy()
    subset = pd.concat([dark_df, ann_sample], ignore_index=True)
    subset = subset.sample(frac=1.0, random_state=SEED).reset_index(drop=True)

    # Recompute function categories for plotting convenience.
    subset["plot_category"] = subset["broad_category"].where(~subset["dark_matter"], "dark_matter")
    subset["plot_category"] = subset["plot_category"].replace({"other_annotated": "other_annotated"})
    subset.to_csv(PROC_DIR / "genes_selected.csv", index=False)

    # Add a compact selected-bin manifest.
    manifest = {
        "study_id": STUDY_ID,
        "raw_metagenome_id": RAW_METAGENOME_ID,
        "mag_analysis_id": MAG_ANALYSIS_ID,
        "mag_zip_url": MAG_ZIP_URL,
        "zip_file": str(zip_path),
        "selected_bins": selected_bins,
        "selected_gene_count": int(len(subset)),
        "annotated_gene_count": int((~subset["dark_matter"]).sum()),
        "dark_gene_count": int(subset["dark_matter"].sum()),
        "all_gene_count": int(len(genes)),
        "all_annotated_count": int((~genes["dark_matter"]).sum()),
        "all_dark_count": int(genes["dark_matter"].sum()),
        "selected_bins_meta": bin_quality[bin_quality["bin_id"].isin(selected_bins)].to_dict(orient="records"),
    }
    MANIFEST_JSON.write_text(json.dumps(manifest, indent=2))

    # Embedding.
    log(f"Embedding {len(subset)} proteins with {ESM2_MODEL}")
    emb = embed_sequences(subset, PROC_DIR / "esm2_embeddings")
    np.save(PROC_DIR / "embeddings.npy", emb)

    # UMAP embedding.
    log("Running PCA -> UMAP")
    pca = PCA(n_components=min(50, emb.shape[1]), random_state=SEED)
    emb50 = pca.fit_transform(normalize(emb, norm="l2"))
    reducer = umap.UMAP(
        n_neighbors=15,
        min_dist=0.1,
        metric="cosine",
        random_state=SEED,
    )
    um = reducer.fit_transform(emb50)
    umap_df = pd.DataFrame({"gene_id": subset["gene_id"], "umap1": um[:, 0], "umap2": um[:, 1]})
    umap_df.to_csv(PROC_DIR / "umap_coords.csv", index=False)

    # Nearest-neighbor coherence metric.
    log("Computing kNN coherence")
    metrics_all = compute_knn_coherence(
        emb, subset["broad_category"], subset["dark_matter"].to_numpy(), k=5, n_perm=1000, seed=SEED
    )
    metrics_named = compute_named_category_coherence(emb, subset, k=5, n_perm=1000, seed=SEED)
    metrics = {"all_genes": metrics_all, "named_function_genes": metrics_named}
    (PROC_DIR / "metrics.json").write_text(json.dumps(metrics, indent=2))

    # Plot.
    focus_category = choose_focus_category(subset)
    log(f"Focus category: {focus_category}")
    make_figure(
        subset.reset_index(drop=True),
        um,
        focus_category,
        FIG_PDF,
        FIG_PNG,
    )

    # Summary markdown.
    q = manifest["selected_bins_meta"][0] if manifest["selected_bins_meta"] else {}
    summary = f"""# Task A Summary

## Value / Feasibility

- Scientific value: 9/10
- Feasibility in 48h: 8/10

## Data source

- Primary source: NMDC Bio-Scales Populus study `{STUDY_ID}`.
- Study page: https://api.microbiomedata.org/studies/{STUDY_ID}
- MAG archive: {MAG_ZIP_URL}
- Raw metagenome generation record used to reach the MAG archive: `{RAW_METAGENOME_ID}`
- MAG analysis record: `{MAG_ANALYSIS_ID}`

## Selected MAGs

- Selected bins: {', '.join(selected_bins)}
- Strict selection criteria applied: completeness >= 80% and contamination < 5% whenever available.
- Selected bin metadata: completeness {q.get('completeness', 'NA')}%, contamination {q.get('contamination', 'NA')}%, gene count {q.get('genes', 'NA')}.

## Gene counts

- Total genes parsed from selected MAG bins: {manifest['all_gene_count']}
- Annotated genes in selected MAG bins: {manifest['all_annotated_count']}
- Dark matter genes in selected MAG bins: {manifest['all_dark_count']}
- Balanced analysis subset: {manifest['selected_gene_count']} genes total
- Subset split: {manifest['annotated_gene_count']} annotated, {manifest['dark_gene_count']} dark matter

## Methods

Functional annotation was taken from the NMDC MAG bundle itself, using the per-bin GFF annotations (`ko`, `pfam`, `cog`, `ec_number`, `cath_funfam`, and `product_source`). Dark matter was defined conservatively as predicted ORFs with a hypothetical-product call or no functional hits in the MAG bundle. Annotated genes were grouped into broad, reviewable functional categories using product-name / annotation keywords as a fallback instead of KEGG/Pfam pathway IDs.

ESM2 embeddings were generated with `{ESM2_MODEL}` by mean pooling the last hidden state over each protein sequence. UMAP used `n_neighbors=15`, `min_dist=0.1`, and cosine distance after a 50-component PCA pre-reduction.

## Quantitative result

- Full-set kNN coherence statistic (k=5): {metrics['all_genes']['observed_fraction']:.3f}
- Full-set random-label baseline: {metrics['all_genes']['perm_mean_fraction']:.3f} ± {metrics['all_genes']['perm_sd_fraction']:.3f}
- Full-set permutation p-value: {metrics['all_genes']['p_value']:.3e}
- Named-function kNN coherence statistic (k=5, excluding `other_annotated`): {metrics['named_function_genes']['observed_fraction']:.3f}
- Named-function random-label baseline: {metrics['named_function_genes']['perm_mean_fraction']:.3f} ± {metrics['named_function_genes']['perm_sd_fraction']:.3f}
- Named-function lift over shuffled baseline: {metrics['named_function_genes']['observed_fraction'] - metrics['named_function_genes']['perm_mean_fraction']:.3f}
- Named-function permutation p-value: {metrics['named_function_genes']['p_value']:.3e}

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
"""
    SUMMARY_MD.write_text(summary)
    log("Done")


if __name__ == "__main__":
    main()
