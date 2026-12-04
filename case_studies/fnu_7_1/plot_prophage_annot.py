#!/usr/bin/env python3
"""Annotated gene maps of the prophages cut out by extract_prophages.py (Pharokka + Phold).

One track per prophage on a shared kb scale. CDS arrows are coloured by function group
(three hues + neutral grey), key genes are named, and the genome of the experimentally induced
phage (aligned with analyze_two_strains.py) is marked under the track, so the extra host-side
sequence in geNomad's prophage boundaries is visible.

Outputs (in --out-dir):
  prophage_annot_<tag>_{light,dark}.png
  prophage_annot_<tag>_cds.tsv       every CDS (table view of the figure)

Usage:
    python scripts/plot_prophage_annot.py \
        --prophages results/two_strains/prophages/Fnu7_1_prophages.tsv \
        --phold-dir out/prophage_annot/phold \
        --known-hits results/two_strains/known_hits.tsv \
        --genome-table input/fuso_genomes/genome_table.tsv \
        --tag Fnu7_1 --out-dir results/figures
"""
import argparse
import os
import re
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from Bio import SeqIO
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Polygon

THEMES = {
    "light": dict(surface="#ffffff", ink="#1a1a1a", muted="#5c6068", grid="#e3e5e8",
                  hues=["#257de0", "#f47230", "#00b894"], neutral="#aeb3ba"),
    "dark": dict(surface="#191919", ink="#ececec", muted="#a0a4ab", grid="#2e3033",
                 hues=["#338ced", "#e76624", "#00a888"], neutral="#5d626a"),
}

GROUPS = [  # (label, PHROG categories)
    ("Virion structure & packaging", ("head and packaging", "tail", "connector")),
    ("Replication, regulation, lysis, integration",
     ("dna, rna and nucleotide metabolism", "integration and excision", "lysis",
      "transcription regulation")),
    ("Host takeover / auxiliary", ("moron, auxiliary metabolic gene and host takeover",)),
    ("Other / unknown function", ()),
]

KEY = [  # (regex on product text, short label)
    (r"integrase", "integrase"),
    (r"uvsx|recombinase", "recombinase"),
    (r"terminase.*large|large terminase", "terL"),
    (r"terminase.*small|small terminase", "terS"),
    (r"portal", "portal"),
    (r"major head|major capsid|capsid", "capsid"),
    (r"baseplate", "baseplate"),
    (r"tape measure", "tape measure"),
    (r"tail fib|tail spike|receptor.binding", "tail fibre"),
    (r"holin", "holin"),
    (r"endolysin|lysozyme|\blysin\b|amidase", "lysin"),
    (r"repressor|\bcI\b", "repressor"),
    (r"lexa", "LexA"),
    (r"transposase", "transposase"),
    (r"adp-ribos", "ADPRT"),
    (r"yop", "YopX"),
    (r"methyltransferase|methylase", "MTase"),
]

NAMES = {"KR131710.1": "φFunu1", "KR131711.1": "φFunu2"}
KB = matplotlib.ticker.FuncFormatter(lambda x, _: f"{x / 1000:g}")


def group_of(function):
    f = (function or "").strip().lower()
    for i, (_, cats) in enumerate(GROUPS[:-1]):
        if f in cats:
            return i
    return len(GROUPS) - 1


def short_label(product):
    p = (product or "").lower()
    for rx, lab in KEY:
        if re.search(rx, p):
            return lab
    return ""


def read_cds(phold_dir, pid):
    gb = os.path.join(phold_dir, pid, "phold.gbk")
    if not os.path.exists(gb):
        sys.exit(f"ERROR: missing {gb}")
    rec = next(SeqIO.parse(gb, "genbank"))
    rows = []
    for f in rec.features:
        if f.type != "CDS":
            continue
        q = f.qualifiers
        rows.append({
            "id": pid, "locus": q.get("locus_tag", [""])[0],
            "start": int(f.location.start) + 1, "end": int(f.location.end),
            "strand": int(f.location.strand or 1),
            "function": q.get("function", [""])[0], "product": q.get("product", [""])[0],
            "phrog": q.get("phrog", [""])[0],
        })
    df = pd.DataFrame(rows)
    tsv = os.path.join(phold_dir, pid, "phold_per_cds_predictions.tsv")
    if os.path.exists(tsv) and len(df) and (df["function"] == "").all():
        t = pd.read_csv(tsv, sep="\t")
        if {"cds_id", "function", "product"} <= set(t.columns):
            m = t.set_index("cds_id")
            df["function"] = df["locus"].map(m["function"]).fillna("")
            df["product"] = df["locus"].map(m["product"]).fillna(df["product"])
    return df, len(rec.seq)


def arrow(ax, s, e, strand, color, edge, y0=0.0, h=0.9, head=450):
    L = e - s
    hl = min(head, L * 0.5)
    hh = h / 2
    if strand >= 0:
        pts = [(s, y0 - hh * .62), (e - hl, y0 - hh * .62), (e - hl, y0 - hh), (e, y0),
               (e - hl, y0 + hh), (e - hl, y0 + hh * .62), (s, y0 + hh * .62)]
    else:
        pts = [(e, y0 - hh * .62), (s + hl, y0 - hh * .62), (s + hl, y0 - hh), (s, y0),
               (s + hl, y0 + hh), (s + hl, y0 + hh * .62), (e, y0 + hh * .62)]
    ax.add_patch(Polygon(pts, closed=True, fc=color, ec=edge, lw=0.6, joinstyle="round"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prophages", required=True)
    ap.add_argument("--phold-dir", required=True)
    ap.add_argument("--known-hits", default=None)
    ap.add_argument("--genome-table", default=None)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()

    pp = pd.read_csv(a.prophages, sep="\t")
    kh = pd.read_csv(a.known_hits, sep="\t") if a.known_hits and os.path.exists(a.known_hits) else pd.DataFrame()
    organism, acc = "", str(pp["accession"].iloc[0])
    if a.genome_table:
        gt = pd.read_csv(a.genome_table, sep="\t").set_index("accession")
        organism = str(gt.loc[acc, "organism"]) if acc in gt.index else ""

    owner = {}  # known-hit row -> prophage id with the largest overlap
    if len(kh):
        for xi, x in kh.iterrows():
            best, bo = None, 0
            for _, r in pp.iterrows():
                if r["accession"] != x["accession"] or r["contig"] != x["contig"]:
                    continue
                ov = max(0, min(r["end"], x["t_end"]) - max(r["start"], x["t_start"]) + 1)
                if ov > bo:
                    best, bo = r["id"], ov
            if best is not None and bo >= 0.5 * x["region_len"]:
                owner[xi] = best

    tracks, allcds = [], []
    for _, r in pp.iterrows():
        cds, plen = read_cds(a.phold_dir, r["id"])
        cds["group"] = cds["function"].map(group_of)
        cds["group_name"] = cds["group"].map(lambda i: GROUPS[i][0])
        cds["label"] = cds["product"].map(short_label)
        allcds.append(cds)
        name = ""
        ext = []
        if len(kh):
            for xi, x in kh.iterrows():
                if owner.get(xi) == r["id"] and x["phage"] in NAMES:
                    ext.append((x["t_start"] - r["start"] + 1, x["t_end"] - r["start"] + 1,
                                NAMES[x["phage"]], x["phage"]))
                    name = NAMES[x["phage"]]
        if not name:
            m = re.search(r"phiFunu(\d)", str(r.get("primers_inside", "")))
            name = f"φFunu{m.group(1)}" if m else ""
        tracks.append((r, cds, plen, ext, name))

    table = pd.concat(allcds, ignore_index=True)
    os.makedirs(a.out_dir, exist_ok=True)
    table.to_csv(os.path.join(a.out_dir, f"prophage_annot_{a.tag}_cds.tsv"), sep="\t", index=False)
    print(table.groupby(["id", "group_name"]).size().unstack(fill_value=0).to_string())
    print("function values:", sorted(table["function"].unique())[:15])

    maxlen = max(t[2] for t in tracks)
    for theme, c in THEMES.items():
        cols = c["hues"] + [c["neutral"]]
        n = len(tracks)
        fig, axes = plt.subplots(n, 1, figsize=(13, 2.35 * n + 1.0), sharex=True)
        fig.patch.set_facecolor(c["surface"])
        axes = [axes] if n == 1 else list(axes)
        for ax, (r, cds, plen, ext, name) in zip(axes, tracks):
            ax.set_facecolor(c["surface"])
            for sp in ("top", "right", "left"):
                ax.spines[sp].set_visible(False)
            ax.spines["bottom"].set_color(c["grid"])
            ax.tick_params(axis="x", colors=c["muted"], labelsize=9)
            ax.set_yticks([])
            ax.set_xlim(-600, maxlen + 600)
            ax.set_ylim(-1.75, 2.6)
            ax.plot([0, plen], [0, 0], color=c["grid"], lw=1, zorder=0)
            last = [-1e9] * 4  # right edge of the last label on each level
            for _, g in cds.sort_values("start").iterrows():
                arrow(ax, g["start"], g["end"], g["strand"], cols[g["group"]], c["surface"])
                if not g["label"]:
                    continue
                mid = (g["start"] + g["end"]) / 2
                w = 205 * len(g["label"]) + 350  # approx. text width in bp at this scale
                for lv in range(4):
                    if mid - w / 2 > last[lv] + 100:
                        y = 0.75 + 0.40 * lv
                        ax.plot([mid, mid], [0.5, y], color=c["muted"], lw=0.6)
                        ax.text(mid, y + 0.04, g["label"], ha="center", va="bottom", fontsize=8,
                                color=c["ink"])
                        last[lv] = mid + w / 2
                        break
            for s, e, nm, accn in ext:  # experimentally induced phage genome
                sd, ed = max(s, 1), min(e, plen)  # draw only inside the track
                ax.plot([sd, ed], [-1.0, -1.0], color=c["ink"], lw=2.2, solid_capstyle="butt")
                lh, rh = s - 1, plen - e  # >0: extra sequence, <0: phage continues beyond this end
                for xx, cut in ((sd, s < 1), (ed, e > plen)):
                    ax.plot([xx, xx], [-0.8, -1.2], color=c["ink"], lw=1.2 if not cut else 0.0)
                ax.text((sd + ed) / 2, -1.28, f"{nm} genome ({accn}, aligned)", ha="center", va="top",
                        fontsize=8.5, color=c["ink"])
                if lh > 300:
                    ax.text(lh / 2, -1.28, f"+{lh / 1000:.1f} kb", ha="center", va="top",
                            fontsize=8.5, color=c["muted"])
                    ax.plot([0, sd], [-1.0, -1.0], color=c["muted"], lw=1, ls=(0, (3, 2)))
                elif lh < -50:
                    ax.text(0, -1.28, f"◄ phage continues {abs(lh) / 1000:.2f} kb beyond this end", ha="left",
                            va="top", fontsize=8.5, color=c["ink"])
                if rh > 300:
                    ax.text(e + rh / 2, -1.28, f"+{rh / 1000:.1f} kb", ha="center", va="top",
                            fontsize=8.5, color=c["muted"])
                    ax.plot([e, plen], [-1.0, -1.0], color=c["muted"], lw=1, ls=(0, (3, 2)))
                elif rh < -50:
                    ax.text(plen, -1.28, f"phage continues {abs(rh) / 1000:.2f} kb beyond this end ►", ha="right",
                            va="top", fontsize=8.5, color=c["ink"])
            if not ext:
                ax.text(plen / 2, -1.0, "no sequenced phage genome available for comparison",
                        ha="center", va="center", fontsize=8.5, color=c["muted"], style="italic")
            title = (f"{r['id']}" + (f"  ·  {name}" if name else "") +
                     f"  ·  {r['contig']}:{r['start']:,}-{r['end']:,}  ·  {r['length'] / 1000:.1f} kb"
                     f"  ·  geNomad score {r['virus_score']:.2f}, {int(r['n_hallmarks'])} hallmarks")
            ax.set_title(title, loc="left", fontsize=10.5, color=c["ink"], pad=6)
        axes[-1].xaxis.set_major_formatter(KB)
        axes[-1].set_xlabel("position within the prophage (kb)", color=c["muted"], fontsize=9)
        heading = "Prophages" + (f" of {organism}" if organism else "")
        fig.text(0.012, 0.985, f"{heading} ({acc})", fontsize=13, fontweight="bold",
                 color=c["ink"], va="top")
        handles = [Patch(fc=cols[i], ec="none", label=GROUPS[i][0]) for i in range(len(GROUPS))]
        handles.append(Line2D([0], [0], color=c["ink"], lw=2.2,
                              label="induced phage genome, aligned to the assembly"))
        leg = fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False, fontsize=9,
                         bbox_to_anchor=(0.5, 0.0))
        for t in leg.get_texts():
            t.set_color(c["ink"])
        fig.tight_layout(rect=(0, 0.07, 1, 0.955), h_pad=1.2)
        out = os.path.join(a.out_dir, f"prophage_annot_{a.tag}_{theme}.png")
        fig.savefig(out, dpi=170, facecolor=c["surface"])
        plt.close(fig)
        print("wrote", out)


if __name__ == "__main__":
    main()
