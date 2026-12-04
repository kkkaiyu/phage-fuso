#!/usr/bin/env python3
"""QC figures for the geNomad run (light and dark variants).

Figure 1  genomad_qc_overview_{light,dark}.png
    virus_score, length and hallmark-count distributions, stacked by topology.
    Reference lines are geNomad's documented conservative values
    (min-score 0.80; min-virus-hallmarks 1), not thresholds we invented.
Figure 2  genomad_virus_per_genome_{light,dark}.png
    Distribution of predicted virus sequences per genome, one panel per
    assembly level (percent of genomes, so panels with different n compare).
Table     genomad_qc_by_topology.tsv  (the table view behind figure 1; written
          one level above --out-dir)

Usage:
    fuso plot genomad-qc            # defaults: results/global/genomad/{virus_summary,per_genome}.tsv
"""
import argparse
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

# Palette: validated categorical slots 1-3 (all-pairs safe) + neutral for "Other"
THEMES = {
    "light": dict(surface="#ffffff", ink="#191919", ink2="#666666", grid="#e7e7e7",
                  axis="#c2c2c2", cat=["#257de0", "#f47230", "#00b894"], other="#9c9c9c",
                  seq="#257de0", ref="#666666"),
    "dark": dict(surface="#191919", ink="#efefef", ink2="#9c9c9c", grid="#303030",
                 axis="#474747", cat=["#338ced", "#e76624", "#00a888"], other="#6b6b6b",
                 seq="#338ced", ref="#9c9c9c"),
}
FONT = ["system-ui", "Segoe UI", "Helvetica Neue", "Arial", "DejaVu Sans"]
LEVEL_ORDER = ["Complete Genome", "Chromosome", "Scaffold", "Contig"]


def style(t):
    plt.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": FONT, "font.size": 9,
        "axes.facecolor": t["surface"], "figure.facecolor": t["surface"],
        "savefig.facecolor": t["surface"], "text.color": t["ink"],
        "axes.labelcolor": t["ink2"], "xtick.color": t["ink2"], "ytick.color": t["ink2"],
        "axes.edgecolor": t["axis"], "axes.spines.top": False, "axes.spines.right": False,
    })


def topology_groups(v, max_named=3):
    """Provirus first, then most frequent topologies; the rest fold into 'Other'."""
    counts = v["topology"].value_counts()
    order = (["Provirus"] if "Provirus" in counts.index else []) + [
        k for k in counts.index if k != "Provirus"]
    named = order[:max_named]
    g = v["topology"].where(v["topology"].isin(named), "Other")
    cats = named + (["Other"] if (g == "Other").any() else [])
    return g, cats


def legend_labels(v, g, cats):
    out = {}
    for c in cats:
        s = v[g == c]
        z = 100 * (s["n_hallmarks"] == 0).mean()
        out[c] = f"{c}  (n={len(s):,}; {z:.0f}% with no hallmark)"
    return out


def stacked_hist(ax, data, g, cats, bins, colors, t, xlog=False):
    bottoms = np.zeros(len(bins) - 1)
    for c, col in zip(cats, colors):
        h, _ = np.histogram(data[g == c], bins=bins)
        width = np.diff(bins)
        ax.bar(bins[:-1], h, width=width, bottom=bottoms, align="edge", color=col,
               edgecolor=t["surface"], linewidth=0.8)
        bottoms += h
    ax.yaxis.grid(True, color=t["grid"], linewidth=0.8)
    ax.set_axisbelow(True)
    if xlog:
        ax.set_xscale("log")


def fig_overview(v, t, path, tag):
    style(t)
    g, cats = topology_groups(v)
    colors = [t["cat"][i] if c != "Other" else t["other"] for i, c in enumerate(cats)]
    labels = legend_labels(v, g, cats)
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.4), gridspec_kw=dict(wspace=0.28))

    # (a) score
    ax = axes[0]
    stacked_hist(ax, v["virus_score"], g, cats, np.arange(0.70, 1.0001, 0.02), colors, t)
    ax.axvline(0.80, color=t["ref"], linestyle=(0, (4, 3)), linewidth=1)
    ax.text(0.803, ax.get_ylim()[1] * 0.97, "conservative\n>= 0.80", color=t["ink2"],
            fontsize=8, va="top")
    ax.set_xlabel("virus_score"); ax.set_ylabel("virus sequences")
    ax.set_title("Score", loc="left", fontsize=10, color=t["ink"])

    # (b) length
    ax = axes[1]
    lo, hi = max(v["length"].min(), 1), v["length"].max()
    bins = np.logspace(np.log10(lo), np.log10(hi), 31)
    stacked_hist(ax, v["length"], g, cats, bins, colors, t, xlog=True)
    ticks = [2e3, 1e4, 5e4, 2.5e5]
    ax.set_xticks([x for x in ticks if lo <= x * 1.5 and x <= hi * 1.5])
    ax.set_xticklabels([f"{x / 1000:g} kb" for x in ticks if lo <= x * 1.5 and x <= hi * 1.5])
    ax.minorticks_off()
    ax.set_xlabel("length (log scale)")
    ax.set_title("Length", loc="left", fontsize=10, color=t["ink"])

    # (c) hallmarks
    ax = axes[2]
    cap = 15
    hm = v["n_hallmarks"].clip(upper=cap)
    stacked_hist(ax, hm, g, cats, np.arange(0, cap + 2) - 0.5, colors, t)
    ax.axvline(0.5, color=t["ref"], linestyle=(0, (4, 3)), linewidth=1)
    ax.text(0.97, 0.96, "dashed line: conservative preset\nrequires >= 1 hallmark",
            transform=ax.transAxes, ha="right", va="top", color=t["ink2"], fontsize=8)
    ax.set_xticks([0, 3, 6, 9, 12, 15]); ax.set_xticklabels(["0", "3", "6", "9", "12", "15+"])
    ax.set_xlabel("virus hallmark genes per sequence")
    ax.set_title("Hallmark genes", loc="left", fontsize=10, color=t["ink"])

    handles = [plt.Rectangle((0, 0), 1, 1, fc=c, ec="none") for c in colors]
    fig.legend(handles, [labels[c] for c in cats], loc="lower center", ncol=2,
               frameon=False, fontsize=8.5, bbox_to_anchor=(0.5, -0.13),
               labelcolor=t["ink2"])
    fig.suptitle("geNomad predictions: quality overview by topology", x=0.065, y=1.02,
                 ha="left", fontsize=12, color=t["ink"])
    fig.text(0.065, 0.955, f"{len(v):,} predicted virus sequences, default filters "
             "(min-score 0.70; no hallmark requirement for sequences >= 2.5 kb)",
             ha="left", fontsize=8.5, color=t["ink2"])
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def bin_counts(n):
    edges = [0, 1, 2, 3, 4, 5, 6, 9, 13, np.inf]
    labels = ["0", "1", "2", "3", "4", "5", "6-8", "9-12", "13+"]
    idx = np.digitize(n, edges[1:], right=False)
    return pd.Series(idx).value_counts().reindex(range(len(labels)), fill_value=0), labels


def fig_per_genome(pg, t, path):
    style(t)
    levels = [l for l in LEVEL_ORDER if l in set(pg["assembly_level"])] + sorted(
        set(pg["assembly_level"].dropna()) - set(LEVEL_ORDER))
    ncol = 2
    nrow = int(np.ceil(len(levels) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(10.5, 3.3 * nrow), sharey=True,
                             gridspec_kw=dict(hspace=0.55, wspace=0.12))
    axes = np.atleast_1d(axes).ravel()
    ymax = 0
    data = {}
    for lv in levels:
        s = pg[pg["assembly_level"] == lv]["n_virus_seqs"].to_numpy()
        c, labels = bin_counts(s)
        data[lv] = (100 * c.to_numpy() / len(s), s)
        ymax = max(ymax, data[lv][0].max())
    for ax, lv in zip(axes, levels):
        pct, s = data[lv]
        x = np.arange(len(labels))
        ax.bar(x, pct, width=0.78, color=t["seq"], edgecolor=t["surface"], linewidth=0.8)
        ax.set_xticks(x); ax.set_xticklabels(labels)
        ax.set_ylim(0, ymax * 1.15)
        ax.yaxis.grid(True, color=t["grid"], linewidth=0.8); ax.set_axisbelow(True)
        note = "  (small n: read with care)" if len(s) < 30 else ""
        ax.set_title(f"{lv}", loc="left", fontsize=10, color=t["ink"])
        ax.text(0.99, 0.95, f"n = {len(s):,} genomes{note}\nmedian {np.median(s):.0f} per genome\n"
                f"{100 * (s > 0).mean():.0f}% have >= 1",
                transform=ax.transAxes, ha="right", va="top", fontsize=8, color=t["ink2"],
                bbox=dict(fc=t["surface"], ec="none", pad=2.0))
    for ax in axes[len(levels):]:
        ax.set_visible(False)
    for i, ax in enumerate(axes[:len(levels)]):
        if i % ncol == 0:
            ax.set_ylabel("% of genomes")
        if i >= len(levels) - ncol:
            ax.set_xlabel("predicted virus sequences per genome")
    fig.suptitle("Predicted virus sequences per genome, by assembly level", x=0.065,
                 y=1.01, ha="left", fontsize=12, color=t["ink"])
    fig.text(0.065, 0.955 if nrow > 1 else 0.93,
             "Counts include whole-contig calls as well as proviruses; "
             "draft assemblies split genomes into many contigs.",
             ha="left", fontsize=8.5, color=t["ink2"])
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def main(argv=None):
    ap = argparse.ArgumentParser(prog="fuso plot genomad-qc")
    ap.add_argument("--virus", default="results/global/genomad/virus_summary.tsv")
    ap.add_argument("--per-genome", default="results/global/genomad/per_genome.tsv")
    ap.add_argument("--out-dir", default="results/global/genomad/figures")
    a = ap.parse_args(argv)
    os.makedirs(a.out_dir, exist_ok=True)
    v = pd.read_csv(a.virus, sep="\t", low_memory=False)
    pg = pd.read_csv(a.per_genome, sep="\t", low_memory=False)

    g, cats = topology_groups(v)
    rows = []
    for c in cats:
        s = v[g == c]
        rows.append(dict(topology=c, n=len(s), median_score=s["virus_score"].median(),
                         median_length=s["length"].median(),
                         median_hallmarks=s["n_hallmarks"].median(),
                         pct_no_hallmark=100 * (s["n_hallmarks"] == 0).mean(),
                         pct_score_ge_0_8=100 * (s["virus_score"] >= 0.8).mean()))
    tab = pd.DataFrame(rows).round(3)
    tab.to_csv(os.path.join(a.out_dir, "..", "genomad_qc_by_topology.tsv"), sep="\t", index=False)
    print(tab.to_string(index=False))

    for tag, t in THEMES.items():
        fig_overview(v, t, os.path.join(a.out_dir, f"genomad_qc_overview_{tag}.png"), tag)
        fig_per_genome(pg, t, os.path.join(a.out_dir, f"genomad_virus_per_genome_{tag}.png"))
    print("wrote figures to", a.out_dir)


if __name__ == "__main__":
    main()
