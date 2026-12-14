#!/usr/bin/env python3
"""Render complete frozen external comparisons as editable vector figures."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

NAMES = {
    **{f"P{i}": f"P{i}" for i in range(1, 7)},
    "inflammatory_adhesion": "Inflammatory adhesion",
    "barrier_junction": "Barrier / junction",
    "angiogenic_response": "Angiogenic response",
    "flow_homeostasis": "Flow homeostasis",
    "oxidative_response": "Oxidative response",
    "hypoxia_glycolysis": "Hypoxia / glycolysis",
    "unfolded_protein_response": "Unfolded protein response",
    "mitochondrial_respiration": "Mitochondrial respiration",
}
ORDER = list(NAMES)
CONTRASTS = ["GSE60332_hydrocortisone_minus_control", "GSE206927_PPARG_KD_minus_NC_NT", "GSE206927_PPARG_KD_minus_NC_oxLDL"]
TITLES = ["Bone endothelium\nHydrocortisone / control", "Valvular endothelium\nPPARG KD − NC, no oxLDL", "Valvular endothelium\nPPARG KD − NC, with oxLDL"]


def main(args):
    root, out = Path(args.results), Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    frame = pd.read_csv(root/"conditional_reference_all.tsv", sep="\t")
    scores = pd.read_csv(root/"scores_by_sample_all.tsv", sep="\t")
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 9,
                         "axes.labelsize": 8, "svg.fonttype": "none", "pdf.fonttype": 42,
                         "ps.fonttype": 42, "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(2, 3, figsize=(10.2, 9.0), sharey=True)
    for row, adjustment in enumerate(["raw", "union1535_centered"]):
        for col, contrast in enumerate(CONTRASTS):
            ax = axes[row, col]
            selection = frame.loc[frame.contrast.eq(contrast) & frame.adjustment.eq(adjustment)]
            ax.axvline(0, color="#B9B9B9", linewidth=.7, zorder=0)
            ax.axhline(5.5, color="#D0D0D0", linewidth=.7)
            for y, name in enumerate(ORDER):
                is_nmf = name.startswith("P") and len(name) == 2
                color = "#0072B2" if is_nmf else "#555555"
                values = selection.loc[selection.representation.eq(name)].set_index("definition")
                if len(values) != 2:
                    raise AssertionError("Incomplete representation in figure")
                a, b = float(values.loc["top100", "observed_response"]), float(values.loc["all_weights", "observed_response"])
                if col == 0:
                    donors = scores.loc[scores.dataset.eq("GSE60332") & scores.definition.eq("top100")
                                        & scores.representation.eq(name) & scores.adjustment.eq(adjustment), "score"].to_numpy()
                    ax.scatter(donors, y+np.linspace(-.12, .12, len(donors)), s=9, color="#C8C8C8", linewidths=0, zorder=1)
                if is_nmf:
                    ax.plot([a, b], [y, y], color=color, alpha=.40, linewidth=.9, zorder=2)
                    ax.scatter(a, y-.07, marker="o", s=28, facecolor="white", edgecolor=color, linewidth=1, zorder=3)
                    ax.scatter(b, y+.07, marker="^", s=29, facecolor=color, edgecolor=color, linewidth=.7, zorder=3)
                else:
                    if not np.isclose(a, b, atol=1e-12):
                        raise AssertionError("Fixed baseline response changes across NMF definitions")
                    ax.scatter(a, y, marker="s", s=23, color=color, linewidth=0, zorder=3)
            ax.set_yticks(np.arange(len(ORDER)), [NAMES[n] for n in ORDER])
            ax.set_ylim(len(ORDER)-.4, -.6)
            ax.tick_params(axis="y", length=0)
            ax.grid(axis="x", color="#E9E9E9", linewidth=.5)
            ax.set_axisbelow(True)
            if row == 0:
                ax.set_title(TITLES[col], pad=10)
            ax.set_xlabel("Raw weighted response" if row == 0 else "Response relative to common background")
            ax.text(-.02, 1.025, chr(65+row*3+col), transform=ax.transAxes,
                    weight="bold", fontsize=11, va="bottom")
    handles = [Line2D([], [], color="#0072B2", marker="o", markerfacecolor="white", linestyle="None", label="NMF top 100"),
               Line2D([], [], color="#0072B2", marker="^", linestyle="None", label="NMF all positive weights"),
               Line2D([], [], color="#555555", marker="s", linestyle="None", label="Fixed functional panel"),
               Line2D([], [], color="#C8C8C8", marker="o", markersize=4, linestyle="None", label="Bone donor (top 100 / fixed panel)")]
    fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False, fontsize=8, bbox_to_anchor=(.56, .006))
    fig.subplots_adjust(left=.22, right=.99, top=.92, bottom=.095, wspace=.23, hspace=.22)
    for ext in ("svg", "pdf", "png", "tiff"):
        fig.savefig(out/f"Figure_external_baseline_comparison.{ext}", dpi=300, facecolor="white")
    # Journal submission panels retain all row labels and their own context title.
    for legend in fig.legends:
        legend.set_visible(False)
    for row in range(2):
        for col in range(3):
            chosen = axes[row, col]
            for other in axes.flat:
                other.set_visible(other is chosen)
            chosen.tick_params(axis="y", labelleft=True)
            chosen.set_title(TITLES[col], pad=10)
            for ext in ("pdf", "png"):
                fig.savefig(out/f"Figure8_panel_{chr(65+row*3+col)}.{ext}", dpi=300,
                            facecolor="white", bbox_inches="tight", pad_inches=.08)
    plt.close(fig)
    frame[["dataset", "contrast", "definition", "representation", "kind", "adjustment", "observed_response", "weight_coverage", "empirical_percentile", "q_BH_42", "q_BY_42"]].to_csv(out/"Figure_external_baseline_source.tsv", sep="\t", index=False)
    print(str(out))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", required=True)
    parser.add_argument("--out", required=True)
    main(parser.parse_args())
