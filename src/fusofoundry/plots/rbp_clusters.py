#!/usr/bin/env python3
"""Visualise RBP (tier A) sequence clusters across phage genomes.

Inputs
  --cluster  mmseqs easy-cluster cluster tsv (rep <tab> member; member = ACC|CDS_ID|tierA|product)
  --cand     results/known/known_phages.tsv (acc, name, length, taxonomy, lifestyle, ...; .csv also accepted)
  --rbp      results/known/rbp_candidates.tsv (genome, cds_id, tier, start, end, strand, ...)
Outputs (in --outdir)
  rbp_cluster_heatmap.png   genome x RBP-cluster presence matrix (rows ordered by similarity)
  rbp_cluster_arrays.png    tier-A genes drawn along each genome, coloured by cluster
  rbp_cluster_table.tsv     cluster id, size, members
--id and --cov only label the figure; give the values used for `fuso rbp cluster`.
"""
import argparse
import math
import os

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyArrow, Patch  # noqa: E402
from scipy.cluster.hierarchy import leaves_list, linkage  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser(prog="fuso plot rbp-clusters")
    ap.add_argument("--cluster", default="results/known/rbp/rbpA_cluster.tsv")
    ap.add_argument("--cand", default="results/known/known_phages.tsv")
    ap.add_argument("--rbp", default="results/known/rbp_candidates.tsv")
    ap.add_argument("--outdir", default="results/known/rbp")
    ap.add_argument("--id", type=float, default=0.5, help="identity used for clustering (label only)")
    ap.add_argument("--cov", type=float, default=0.8, help="coverage used for clustering (label only)")
    a = ap.parse_args(argv)
    os.makedirs(a.outdir, exist_ok=True)

    # ---- clusters
    cl = pd.read_csv(a.cluster, sep="\t", header=None, names=["rep", "member"])
    cl["acc"] = cl["member"].str.split("|").str[0]
    cl["cds"] = cl["member"].str.split("|").str[1]
    size = cl.groupby("rep").size().sort_values(ascending=False)
    order = list(size.index)
    cid = {rep: f"R{i+1:02d}" for i, rep in enumerate(order)}
    cl["cluster"] = cl["rep"].map(cid)
    csize = {cid[r]: n for r, n in size.items()}
    cols = [cid[r] for r in order]

    # ---- genome metadata
    cand = pd.read_csv(a.cand, sep="," if a.cand.endswith(".csv") else "\t")
    meta = cand.set_index("acc")

    def label(acc):
        if acc in meta.index:
            r = meta.loc[acc]
            nm = r["name"] if isinstance(r["name"], str) and r["name"] != "nan" else acc
            return f"{nm}  ({acc}, {r['length']/1000:.0f} kb)"
        return acc

    def tax(acc):
        return str(meta.loc[acc, "taxonomy"]) if acc in meta.index else "?"

    def life(acc):
        if acc in meta.index:
            return str(meta.loc[acc, "lifestyle"]).split(" ")[0]
        return "?"

    # ---- matrix
    mat = cl.pivot_table(index="acc", columns="cluster", values="cds", aggfunc="count", fill_value=0)
    mat = mat.reindex(columns=cols, fill_value=0)
    if len(mat) > 2:
        rows = leaves_list(linkage((mat.values > 0).astype(float), "average", metric="jaccard"))
        mat = mat.iloc[rows]

    # ---- colours
    multi = [c for c in cols if csize[c] > 1]
    pal = plt.get_cmap("tab10")
    ccol = {c: pal(i % 10) for i, c in enumerate(multi)}
    for c in cols:
        ccol.setdefault(c, (0.7, 0.7, 0.7, 1))
    life_col = {"temperate": "#2a9d8f", "virulent": "#e76f51"}

    def tax_col(t):
        return "#264653" if "Latrobe" in t else "#d9d9d9"

    # ---- Fig 1: heatmap
    fig, ax = plt.subplots(figsize=(0.42 * len(cols) + 7.5, 0.38 * len(mat) + 2.6))
    ax.imshow(mat.values, aspect="auto", cmap="Blues", vmin=0, vmax=max(2, mat.values.max()))
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels([f"{c}\n(n={csize[c]})" for c in cols], fontsize=7)
    ax.set_yticks(range(len(mat)))
    ax.set_yticklabels([label(x) for x in mat.index], fontsize=8)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            v = mat.values[i, j]
            if v:
                ax.text(j, i, int(v), ha="center", va="center", fontsize=7,
                        color="white" if v >= 2 else "black")
    # side bars: lifestyle and ICTV-covered
    for i, acc in enumerate(mat.index):
        ax.add_patch(plt.Rectangle((-1.15, i - 0.5), 0.5, 1, color=life_col.get(life(acc), "#999"),
                                   clip_on=False))
        ax.add_patch(plt.Rectangle((-0.6, i - 0.5), 0.5, 1, color=tax_col(tax(acc)), clip_on=False))
    ax.set_xlim(-0.5, len(cols) - 0.5)
    for j, c in enumerate(cols):
        ax.add_patch(plt.Rectangle((j - 0.5, -0.9), 1, 0.35, color=ccol[c], clip_on=False))
    ax.set_title(f"Tier A tail-fibre/RBP proteins: sequence clusters (mmseqs2, {a.id*100:.0f}% id, "
                 f"{a.cov*100:.0f}% cov) per genome", fontsize=10, pad=26)
    ax.legend(handles=[Patch(color=life_col["temperate"], label="temperate (BACPHLIP)"),
                       Patch(color=life_col["virulent"], label="virulent (BACPHLIP)"),
                       Patch(color="#264653", label="ICTV genus assigned (Latrobevirus)"),
                       Patch(color="#d9d9d9", label="no ICTV relative in taxMyPhage DB")],
              loc="upper left", bbox_to_anchor=(1.01, 1), fontsize=7, frameon=False)
    fig.text(0.01, 0.005, "Cell = number of tier A proteins of that genome in the cluster. "
             "Top colour bar: shared clusters coloured, singletons grey. Rows ordered by Jaccard similarity.",
             fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(a.outdir, "rbp_cluster_heatmap.png"), dpi=200)
    plt.close(fig)

    # ---- Fig 2: gene arrays
    rbp = pd.read_csv(a.rbp, sep="\t")
    rbp = rbp.rename(columns=str.lower)
    gcol = "genome" if "genome" in rbp.columns else rbp.columns[0]
    A = rbp[rbp["tier"] == "A"].copy()
    A["key"] = A[gcol].astype(str) + "|" + A["cds_id"].astype(str)
    cl["key"] = cl["acc"] + "|" + cl["cds"]
    A = A.merge(cl[["key", "cluster"]], on="key", how="left")
    accs = list(mat.index)
    lens = {acc: (float(meta.loc[acc, "length"]) / 1000 if acc in meta.index
                  else A[A[gcol] == acc]["end"].max() / 1000) for acc in accs}
    xmax = math.ceil(max(lens.values()) / 5) * 5       # was a fixed 185 (longest known phage 180 kb)
    fig, axes = plt.subplots(len(accs), 1, figsize=(11, 0.55 * len(accs) + 1.5), sharex=False)
    axes = np.atleast_1d(axes)
    for ax, acc in zip(axes, accs):
        L = lens[acc]
        ax.plot([0, L], [0, 0], color="#555", lw=1)
        for _, r in A[A[gcol] == acc].iterrows():
            s, e = r["start"] / 1000, r["end"] / 1000
            fwd = r["strand"] in ("+", 1, "1")
            x0, x1 = (s, e) if fwd else (e, s)
            c = ccol.get(r["cluster"], (0.7, 0.7, 0.7, 1))
            ax.add_patch(FancyArrow(x0, 0, x1 - x0, 0, width=0.5, head_width=0.9,
                                    head_length=min(1.0, abs(x1 - x0) * 0.4),
                                    length_includes_head=True, color=c, lw=0))
            ax.text((s + e) / 2, 0.75, str(r["cluster"])[1:], fontsize=6, ha="center")
        ax.set_xlim(0, xmax)
        ax.set_ylim(-1, 1.4)
        ax.set_yticks([])
        for sp in ("top", "right", "left", "bottom"):
            ax.spines[sp].set_visible(False)
        ax.set_ylabel(label(acc), rotation=0, ha="right", va="center", fontsize=7)
        if ax is not axes[-1]:
            ax.set_xticks([])
        else:
            ax.spines["bottom"].set_visible(True)
    axes[-1].set_xlabel("position (kb)")
    axes[0].set_title("Tier A RBP genes along each genome (colour = sequence cluster, number = cluster id; "
                      "grey = singleton)", fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(a.outdir, "rbp_cluster_arrays.png"), dpi=200)
    plt.close(fig)

    # ---- table
    t = (cl.groupby("cluster")["member"].apply(lambda s: "; ".join(sorted(s))).reset_index())
    t["size"] = t["cluster"].map(csize)
    t["n_genomes"] = t["cluster"].map(cl.groupby("cluster")["acc"].nunique())
    t.sort_values("cluster").to_csv(os.path.join(a.outdir, "rbp_cluster_table.tsv"), sep="\t", index=False)
    print("clusters:", len(cols), "| multi-member:", len(multi), "| singletons:", len(cols) - len(multi))


if __name__ == "__main__":
    main()
