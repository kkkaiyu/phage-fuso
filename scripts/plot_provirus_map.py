#!/usr/bin/env python3
"""Linear provirus map: one track per genome, one box per geNomad provirus.

Only single-sequence genomes (default: n_seqs == 1) of the chosen assembly
levels are drawn, because provirus coordinates are per contig; on a draft
assembly they cannot be placed on a genome-wide axis. Genomes with zero
proviruses are drawn as empty tracks so absence is visible.

Box colour = virus_score (one blue ramp; dark theme flips the direction so
higher scores are brighter on the dark surface).

Usage:
    python scripts/plot_provirus_map.py \
        --virus results/genomad_virus_summary.tsv \
        --genome-table input/fuso_genomes/genome_table.tsv \
        --species "Fusobacterium nucleatum" \
        --out-dir results/figures [--max-tracks 25] [--html]
Outputs: provirus_map_<species>_<page>_{light,dark}.png (+ _light.html with --html)
         provirus_map_<species>.tsv  (the plotted proviruses; table view)
"""
import argparse
import os
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.colors as mcolors  # noqa: E402
import pandas as pd  # noqa: E402
from pygenomeviz import GenomeViz  # noqa: E402

# Sequential blue ramp steps 250 -> 700 (validated reference palette)
BLUE = ["#84b9f3", "#6aabf1", "#519ced", "#338ced", "#257de0",
        "#2370cd", "#1b64be", "#1757ac", "#0f4a96", "#0e3d7e"]
RAMPS = {"light": BLUE, "dark": list(reversed(BLUE[:8]))}  # dark: high score = bright
SURFACE = {"light": "#ffffff", "dark": "#191919"}
INK = {"light": "#191919", "dark": "#efefef"}
INK2 = {"light": "#666666", "dark": "#9c9c9c"}
SCORE_MIN, SCORE_MAX = 0.70, 1.00  # geNomad default min-score .. max


def slug(s):
    return re.sub(r"[^A-Za-z0-9]+", "_", s).strip("_")


def track_label(row, n_prov):
    tail = row.get("strain")
    if not isinstance(tail, str) or not tail:
        org = str(row.get("organism", ""))
        tail = " ".join(org.split()[2:])
    return f"{row['accession']}  {tail}".strip() + f"   ({n_prov} provirus{'es' if n_prov != 1 else ''})"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--virus", required=True)
    ap.add_argument("--genome-table", required=True)
    ap.add_argument("--species", required=True)
    ap.add_argument("--levels", default="Complete Genome,Chromosome")
    ap.add_argument("--max-seqs", type=int, default=1, help="keep genomes with <= this many sequences")
    ap.add_argument("--max-tracks", type=int, default=25, help="genomes per figure")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--html", action="store_true", help="also write an interactive HTML viewer")
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)

    gt = pd.read_csv(a.genome_table, sep="\t", low_memory=False)
    v = pd.read_csv(a.virus, sep="\t", low_memory=False)
    levels = [x.strip() for x in a.levels.split(",")]

    sp = gt[(gt["species"] == a.species)]
    sel = sp[sp["assembly_level"].isin(levels) & (sp["n_seqs"] <= a.max_seqs)].copy()
    print(f"{a.species}: {len(sp)} genomes in table; {len(sel)} with level in {levels} "
          f"and <= {a.max_seqs} sequence(s)")
    if sel.empty:
        raise SystemExit("nothing to plot")

    vv = v[v["accession"].isin(sel["accession"])]
    prov = vv[vv["topology"] == "Provirus"].copy()
    other = len(vv) - len(prov)
    if other:
        print(f"note: {other} non-provirus virus call(s) on these genomes are not drawn")
    se = prov["coordinates"].str.extract(r"(\d+)-(\d+)").astype(int)
    prov["start"], prov["end"] = se[0], se[1]
    prov.to_csv(os.path.join(a.out_dir, f"provirus_map_{slug(a.species)}.tsv"), sep="\t", index=False)

    n_prov = prov.groupby("accession").size()
    sel["n_prov"] = sel["accession"].map(n_prov).fillna(0).astype(int)
    sel = sel.sort_values(["n_prov", "accession"], ascending=[False, True]).reset_index(drop=True)

    pages = [sel.iloc[i:i + a.max_tracks] for i in range(0, len(sel), a.max_tracks)]
    for pi, page in enumerate(pages, 1):
        for theme in ("light", "dark"):
            cmap = mcolors.LinearSegmentedColormap.from_list("r", RAMPS[theme])
            gv = GenomeViz(fig_width=14, fig_track_height=0.55, feature_track_ratio=0.5,
                           track_align_type="left", theme=theme)
            gv.set_scale_xticks(ymargin=0.4, labelsize=10)
            for _, g in page.iterrows():
                track = gv.add_feature_track(track_label(g, g["n_prov"]), int(g["total_len"]))
                for _, r in prov[prov["accession"] == g["accession"]].iterrows():
                    frac = (r["virus_score"] - SCORE_MIN) / (SCORE_MAX - SCORE_MIN)
                    col = mcolors.to_hex(cmap(min(max(frac, 0), 1)))
                    tip = {"coordinates": f"{r['start']:,}-{r['end']:,}", "length": f"{int(r['length']):,} bp",
                           "virus_score": f"{r['virus_score']:.3f}", "hallmarks": str(r["n_hallmarks"]),
                           "taxon": str(r.get("tax_lowest", ""))}
                    track.add_feature(int(r["start"]), int(r["end"]), 1, plotstyle="box",
                                      fc=col, ec=SURFACE[theme], lw=0.4, extra_tooltip=tip)
            fig = gv.plotfig()
            title = f"Proviruses in {a.species} genomes ({', '.join(levels)})"
            sub = (f"page {pi}/{len(pages)}; {len(page)} genomes, sorted by number of proviruses; "
                   "empty tracks = none predicted; box colour = virus_score")
            # absolute (inch) offsets above the top of the figure, so short pages do not collide
            H = fig.get_size_inches()[1]
            fig.text(0.01, 1 + 0.40 / H, title, ha="left", va="bottom", fontsize=12, color=INK[theme])
            fig.text(0.01, 1 + 0.16 / H, sub, ha="left", va="bottom", fontsize=8.5, color=INK2[theme])
            # colour bar (own axes: exact 0.70-1.00 labels, theme-aware), ticks on top
            cax = fig.add_axes([0.80, 1 + 0.10 / H, 0.16, 0.09 / H])
            cax.imshow([list(range(256))], aspect="auto", cmap=cmap, extent=[SCORE_MIN, SCORE_MAX, 0, 1])
            cax.set_yticks([])
            cax.set_xticks([0.70, 0.85, 1.00])
            cax.xaxis.tick_top()
            cax.tick_params(colors=INK2[theme], labelsize=8, length=2, pad=1)
            for sp_ in cax.spines.values():
                sp_.set_visible(False)
            fig.text(0.795, 1 + 0.145 / H, "virus_score", ha="right", va="center", fontsize=8,
                     color=INK2[theme])
            out = os.path.join(a.out_dir, f"provirus_map_{slug(a.species)}_p{pi}_{theme}.png")
            fig.savefig(out, dpi=170, bbox_inches="tight", facecolor=SURFACE[theme])
            if a.html and theme == "light":
                gv.savefig_html(os.path.join(a.out_dir, f"provirus_map_{slug(a.species)}_p{pi}_light.html"))
            print("wrote", out)


if __name__ == "__main__":
    main()
