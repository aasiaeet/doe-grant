#!/usr/bin/env python3
"""Regenerate Panel A/B UMAP figure from cached data.

Improvements vs. the previous render:

 - Panel A: black rectangle around the zoom region, text label, and an
   in-figure connector arrow to Panel B.
 - Panel B: tighter zoom (1.0 sigma instead of 1.8); the five nearest
   dark-matter genes are highlighted with a gold triangle and a separate
   numbered circle (1..5) placed in a callout column at the right edge of
   the panel, connected to the actual gene location by a thin leader arrow.
 - Higher DPI (450) for crisper rendering at column width.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import ConnectionPatch, Rectangle
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
PROC = ROOT / "data" / "processed"
FIG_PDF = ROOT / "fig_esm2_dark_matter_umap.pdf"
FIG_PNG = ROOT / "fig_esm2_dark_matter_umap.png"

PALETTE = {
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
CAT_ORDER = [
    "nitrogen", "transport", "energy", "dna_rna", "amino_acid",
    "cell_envelope", "cofactor", "lipid", "stress_signaling", "other_annotated",
]


def choose_focus_category(df: pd.DataFrame) -> str:
    counts = df.loc[~df["dark_matter"], "broad_category"].value_counts()
    if counts.get("nitrogen", 0) >= 15:
        return "nitrogen"
    cand = counts.drop(labels=["other_annotated"], errors="ignore")
    return cand.index[0] if len(cand) else counts.index[0]


def main() -> None:
    genes = pd.read_csv(PROC / "genes_selected.csv")
    umap = pd.read_csv(PROC / "umap_coords.csv")
    df = genes.merge(umap, on="gene_id", how="inner").reset_index(drop=True)
    df["dark_matter"] = df["dark_matter"].astype(bool)

    focus = choose_focus_category(df)
    ann = df[~df["dark_matter"]]
    foc = ann[ann["broad_category"] == focus]
    center = np.array([foc["umap1"].mean(), foc["umap2"].mean()])
    spread = np.array([foc["umap1"].std(ddof=0), foc["umap2"].std(ddof=0)])

    # --- Tighter zoom: 1.0 sigma + small absolute pad. ---
    pad = np.maximum(spread * 1.0, 0.30)
    xlo, xhi = center[0] - pad[0], center[0] + pad[0]
    ylo, yhi = center[1] - pad[1], center[1] + pad[1]

    in_zoom = df[(df["umap1"] >= xlo) & (df["umap1"] <= xhi)
                 & (df["umap2"] >= ylo) & (df["umap2"] <= yhi)]

    fig, (axA, axB) = plt.subplots(1, 2, figsize=(14.5, 6.6), constrained_layout=True)

    # ---- Panel A: full UMAP ----
    for cat in CAT_ORDER:
        sub = ann[ann["broad_category"] == cat]
        if sub.empty:
            continue
        axA.scatter(sub["umap1"], sub["umap2"], s=14, c=PALETTE[cat],
                    alpha=0.82, linewidths=0, label=cat.replace("_", " "))
    dark = df[df["dark_matter"]]
    axA.scatter(dark["umap1"], dark["umap2"], s=10, c=PALETTE["dark_matter"],
                alpha=0.55, linewidths=0, label="dark matter")

    rect = Rectangle((xlo, ylo), xhi - xlo, yhi - ylo,
                     linewidth=1.6, edgecolor="black", facecolor="none",
                     linestyle="-", zorder=5)
    axA.add_patch(rect)
    axA.text(xlo + (xhi - xlo) / 2, ylo - 0.25, "zoom region",
             ha="center", va="top", fontsize=10, fontweight="bold",
             color="black", zorder=6)

    axA.set_title("a  Bio-Scales MAG genes in ESM2 space", loc="left",
                  fontsize=13, pad=10)
    axA.set_xlabel("UMAP 1")
    axA.set_ylabel("UMAP 2")
    axA.tick_params(labelsize=10)
    axA.legend(frameon=False, fontsize=9, ncol=2, loc="upper left",
               bbox_to_anchor=(1.01, 1.0), borderaxespad=0.0,
               handletextpad=0.4, columnspacing=0.8)

    # ---- Panel B: zoom ----
    for cat in CAT_ORDER:
        sub = in_zoom[(~in_zoom["dark_matter"]) & (in_zoom["broad_category"] == cat)]
        if sub.empty:
            continue
        size = 32 if cat == focus else 18
        axB.scatter(sub["umap1"], sub["umap2"], s=size, c=PALETTE[cat],
                    alpha=0.9, linewidths=0)
    dark_zoom = in_zoom[in_zoom["dark_matter"]].copy()
    axB.scatter(dark_zoom["umap1"], dark_zoom["umap2"], s=22,
                c=PALETTE["dark_matter"], alpha=0.7, linewidths=0, marker="^")

    axB.set_xlim(xlo, xhi)
    axB.set_ylim(ylo, yhi)
    axB.set_title(f"b  Zoom on {focus.replace('_', ' ')} neighborhood",
                  loc="left", fontsize=13, pad=10)
    axB.set_xlabel("UMAP 1")
    axB.set_ylabel("UMAP 2")
    axB.tick_params(labelsize=10)

    # --- Highlight the 5 nearest dark-matter genes with gold triangles + ---
    # --- numbered callout circles spread along the right side of panel B. -
    if not dark_zoom.empty:
        dists = np.sqrt(((dark_zoom[["umap1", "umap2"]].to_numpy() - center) ** 2).sum(axis=1))
        nearest = dark_zoom.assign(dist=dists).sort_values("dist").head(5).reset_index(drop=True)

        # Gold triangle highlight on each actual gene location.
        axB.scatter(nearest["umap1"], nearest["umap2"],
                    s=110, c="#f1c40f", edgecolors="black",
                    linewidths=1.0, marker="^", zorder=8)

        # Callout circles at fixed axis-fraction positions on the right.
        callout_x_frac = 0.93
        callout_y_fracs = np.linspace(0.85, 0.20, len(nearest))
        for i, (_, row) in enumerate(nearest.iterrows()):
            n = i + 1
            cx = xlo + callout_x_frac * (xhi - xlo)
            cy = ylo + callout_y_fracs[i] * (yhi - ylo)
            axB.scatter([cx], [cy], s=320, facecolors="white",
                        edgecolors="black", linewidths=1.6, zorder=9)
            axB.text(cx, cy, str(n),
                     fontsize=12, fontweight="bold", color="black",
                     ha="center", va="center", zorder=10)
            axB.annotate("",
                         xy=(row["umap1"], row["umap2"]),
                         xytext=(cx, cy),
                         arrowprops=dict(arrowstyle="->", color="black",
                                         lw=0.9, shrinkA=10, shrinkB=8),
                         zorder=7)

        # Legend box in lower-left listing the full gene IDs.
        legend_lines = [
            f"{i+1}. DM gene  {str(row['gene_id']).split('_')[-1]}"
            for i, row in nearest.iterrows()
        ]
        legend_text = "nearest dark-matter genes\n" + "\n".join(legend_lines)
        axB.text(0.02, 0.02, legend_text, transform=axB.transAxes,
                 fontsize=9, va="bottom", ha="left",
                 bbox=dict(boxstyle="round,pad=0.35", facecolor="white",
                           edgecolor="black", linewidth=0.8, alpha=0.95),
                 zorder=10)

    # Connector arrow from Panel A rectangle to Panel B body.
    con = ConnectionPatch(
        xyA=(xhi, (ylo + yhi) / 2), coordsA=axA.transData,
        xyB=(xlo, (ylo + yhi) / 2), coordsB=axB.transData,
        arrowstyle="-|>", color="black", lw=1.4,
        shrinkA=3, shrinkB=3, mutation_scale=18,
        connectionstyle="arc3,rad=0.0",
    )
    fig.add_artist(con)

    for a in (axA, axB):
        a.spines["top"].set_visible(False)
        a.spines["right"].set_visible(False)

    fig.savefig(FIG_PDF, dpi=450, bbox_inches="tight")
    fig.savefig(FIG_PNG, dpi=450, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {FIG_PDF}")
    print(f"wrote {FIG_PNG}")


if __name__ == "__main__":
    main()
