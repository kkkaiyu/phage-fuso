#!/usr/bin/env python3
"""Gene maps of representative prophages from one skani group.

A group made by single linkage at ANI>=95 can be diverse (e.g. C001: min pairwise ANI 92%), so the
group is first split into tighter subgroups (--ani, default 97, AF>=85, connected components). One
representative per subgroup (the member with the highest mean ANI to the others) is drawn, largest
subgroups first. Maps are mirrored when needed so the large terminase (terL) reads left to right;
they are NOT aligned to each other, so compare gene order and content, not absolute positions.

Shares colours and arrows with the other figures (plots/style.py) and the function groups with the summaries.

Outputs (in --out-dir): cluster_maps_<tag>_{light,dark}.png and cluster_maps_<tag>.tsv
"""
import argparse
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from ..annotate.cds import GROUPS, group_of, read_cds, short_label  # noqa: E402
from .style import KB, THEMES, arrow  # noqa: E402


def components(ids, e, thr):
    p = {i: i for i in ids}

    def f(x):
        while p[x] != x:
            p[x] = p[p[x]]
            x = p[x]
        return x

    s = e[(e.ani >= thr) & (e.af >= 85) & e.a.isin(ids) & e.b.isin(ids)]
    for a, b in zip(s.a, s.b):
        p[f(a)] = f(b)
    g = {}
    for i in ids:
        g.setdefault(f(i), []).append(i)
    return sorted(g.values(), key=len, reverse=True)


def medoid(members, e):
    if len(members) == 1:
        return members[0]
    s = e[e.a.isin(members) & e.b.isin(members)]
    score = {m: 0.0 for m in members}
    for a, b, v in zip(s.a, s.b, s.ani):
        score[a] += v
        score[b] += v
    return max(members, key=lambda m: (score[m], m))


def ani_between(e, x, y):
    s = e[((e.a == x) & (e.b == y)) | ((e.a == y) & (e.b == x))]
    return float(s.ani.iloc[0]) if len(s) else float("nan")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--scope", help="fills --clusters/--edges/--out-dir from results/scopes/<scope>/")
    ap.add_argument("--clusters")
    ap.add_argument("--edges")
    ap.add_argument("--phold-dir", default="work/global/annotation/prophages/phold")
    ap.add_argument("--cluster", required=True, help="e.g. C001")
    ap.add_argument("--ani", type=float, default=97.0)
    ap.add_argument("--max-tracks", type=int, default=5)
    ap.add_argument("--include", nargs="*", default=[], help="extra prophage ids to draw as tracks")
    ap.add_argument("--tag", default=None)
    ap.add_argument("--out-dir")
    a = ap.parse_args(argv)
    if a.scope:
        base = f"results/scopes/{a.scope}"
        a.clusters = a.clusters or f"{base}/clusters.tsv"
        a.edges = a.edges or f"{base}/skani_edges.tsv"
        a.out_dir = a.out_dir or f"{base}/figures"
    if not (a.clusters and a.edges and a.out_dir):
        ap.error("give --scope, or --clusters --edges --out-dir")
    tag = a.tag or a.cluster

    c = pd.read_csv(a.clusters, sep="\t")
    e = pd.read_csv(a.edges, sep="\t")
    nm = lambda x: os.path.basename(str(x)).replace(".fna", "")
    e["a"], e["b"] = e["a"].map(nm), e["b"].map(nm)
    e["af"] = e[["af_a", "af_b"]].min(axis=1)

    g = c[(c.cluster == a.cluster) & (c.taxon != "known phage")]
    ids = g.id.tolist()
    if not ids:
        sys.exit(f"no prophages in {a.cluster}")
    comps = components(ids, e, a.ani)
    reps = [(medoid(m, e), len(m)) for m in comps[: a.max_tracks]]
    for x in a.include:
        if x not in [r for r, _ in reps]:
            reps.append((x, next((len(m) for m in comps if x in m), 1)))
    info = c.set_index("id")
    top = reps[0][0]

    tracks, rows = [], []
    for pid, n_sub in reps:
        cds, plen = read_cds(a.phold_dir, pid)
        terl = cds[cds["product"].str.contains("terminase large", case=False, na=False)]
        if len(terl) and int(terl.iloc[0]["strand"]) < 0:  # mirror so terL reads forward
            s, t = cds["start"].copy(), cds["end"].copy()
            cds["start"], cds["end"] = plen - t + 1, plen - s + 1
            cds["strand"] = -cds["strand"]
            flipped = True
        else:
            flipped = False
        cds["group"] = cds["function"].map(group_of)
        cds["label"] = cds["product"].map(short_label)
        r = info.loc[pid]
        tracks.append(dict(id=pid, cds=cds, plen=plen, n_sub=n_sub, flipped=flipped,
                           taxon=r["taxon"], strain=r.get("strain", ""), ani_top=ani_between(e, top, pid)))
        rows.append(dict(cluster=a.cluster, id=pid, subgroup_size=n_sub, taxon=r["taxon"],
                         length=plen, mirrored=flipped, ani_to_first=tracks[-1]["ani_top"]))
    os.makedirs(a.out_dir, exist_ok=True)
    pd.DataFrame(rows).to_csv(os.path.join(a.out_dir, f"cluster_maps_{tag}.tsv"), sep="\t", index=False)

    maxlen = max(t["plen"] for t in tracks)
    scale = max(1.0, maxlen / 42000.0)  # label/arrow sizes are calibrated for ~40 kb tracks
    for theme, col in THEMES.items():
        cols = col["hues"] + [col["neutral"]]
        n = len(tracks)
        fig, axes = plt.subplots(n, 1, figsize=(13, 1.95 * n + 1.1), sharex=True)
        fig.patch.set_facecolor(col["surface"])
        axes = [axes] if n == 1 else list(axes)
        for ax, t in zip(axes, tracks):
            ax.set_facecolor(col["surface"])
            for sp in ("top", "right", "left"):
                ax.spines[sp].set_visible(False)
            ax.spines["bottom"].set_color(col["grid"])
            ax.tick_params(axis="x", colors=col["muted"], labelsize=9)
            ax.set_yticks([])
            ax.set_xlim(-600, maxlen + 600)
            ax.set_ylim(-0.9, 2.6)
            ax.plot([0, t["plen"]], [0, 0], color=col["grid"], lw=1, zorder=0)
            last = [-1e9] * 4
            for _, gx in t["cds"].sort_values("start").iterrows():
                arrow(ax, gx["start"], gx["end"], gx["strand"], cols[gx["group"]], col["surface"], head=450 * scale)
                if not gx["label"]:
                    continue
                mid = (gx["start"] + gx["end"]) / 2
                w = scale * (205 * len(gx["label"]) + 350)
                for lv in range(4):
                    if mid - w / 2 > last[lv] + 100 * scale:
                        y = 0.75 + 0.40 * lv
                        ax.plot([mid, mid], [0.5, y], color=col["muted"], lw=0.6)
                        ax.text(mid, y + 0.04, gx["label"], ha="center", va="bottom", fontsize=8, color=col["ink"])
                        last[lv] = mid + w / 2
                        break
            rel = "" if t["id"] == top else (
                f"  ·  ANI to first map {t['ani_top']:.1f}%" if pd.notna(t["ani_top"]) else "  ·  no skani match to first map")
            title = (f"{t['id']}  ·  {t['taxon']}  ·  {t['plen'] / 1000:.1f} kb  ·  subgroup of {t['n_sub']} at ANI ≥{a.ani:g}%"
                     + rel + ("  ·  mirrored" if t["flipped"] else ""))
            ax.set_title(title, loc="left", fontsize=10, color=col["ink"], pad=4)
        axes[-1].xaxis.set_major_formatter(KB)
        axes[-1].set_xlabel("position within the prophage (kb); maps are not aligned to each other",
                            color=col["muted"], fontsize=9)
        fig.text(0.012, 0.985, f"{a.cluster}: representatives of the largest subgroups (terL oriented left to right)",
                 fontsize=12.5, fontweight="bold", color=col["ink"], va="top")
        handles = [Patch(fc=cols[i], ec="none", label=GROUPS[i][0]) for i in range(len(GROUPS))]
        leg = fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, fontsize=9,
                         bbox_to_anchor=(0.5, 0.0))
        for tx in leg.get_texts():
            tx.set_color(col["ink"])
        fig.tight_layout(rect=(0, 0.06, 1, 0.95), h_pad=1.1)
        out = os.path.join(a.out_dir, f"cluster_maps_{tag}_{theme}.png")
        fig.savefig(out, dpi=170, facecolor=col["surface"])
        plt.close(fig)
        print("wrote", out)

