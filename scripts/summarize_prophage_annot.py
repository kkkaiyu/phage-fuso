#!/usr/bin/env python3
"""Per-prophage summary of Pharokka/Phold annotations for many prophages.

Reads the selection table of select_prophages.py and the Phold output of every prophage, and writes
  <out-dir>/<label>_annot_summary.tsv   one row per prophage: host, assembly, length, CDS counts per
                                        function group, % unknown function, presence of key genes
  <out-dir>/<label>_cds.tsv             every CDS of every prophage
and prints summaries by taxon and by assembly level.

'structural_core' is a rough heuristic, NOT a completeness measure: the prophage has a gene named
as terminase large subunit, portal and capsid by keyword match on Phold product names.

Usage:
    python scripts/summarize_prophage_annot.py --label Fnu_wide \
        --prophages results/prophages_wide/Fnu_wide_prophages.tsv \
        --phold-dir out/prophage_annot_wide/phold --out-dir results/prophages_wide
"""
import argparse
import os
import re
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_prophage_annot import GROUPS, group_of, read_cds, short_label  # noqa: E402

FLAGS = {"integrase": ("integrase",), "terL": ("terL",), "portal": ("portal",), "capsid": ("capsid",),
         "tail": ("tail fibre", "tape measure", "baseplate"), "lysis": ("holin", "lysin")}


def taxon(org):
    org = str(org)
    sp = " ".join(org.split()[:2])
    m = re.search(r"subsp\.\s+(\w+)", org)
    return f"{sp} subsp. {m.group(1)}" if m else sp


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--label", required=True)
    ap.add_argument("--prophages", required=True)
    ap.add_argument("--phold-dir", required=True)
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()

    pp = pd.read_csv(a.prophages, sep="\t")
    rows, allcds, bad = [], [], []
    for _, r in pp.iterrows():
        pid = r["id"]
        try:
            c, _ = read_cds(a.phold_dir, pid)
        except SystemExit:
            bad.append(pid)
            continue
        if c.empty:
            bad.append(pid)
            continue
        c["group_name"] = c["function"].map(group_of).map(lambda i: GROUPS[i][0])
        c["label"] = c["product"].map(short_label)
        allcds.append(c)
        labs = set(c["label"])
        row = {k: r[k] for k in ("id", "accession", "organism", "strain", "assembly_level", "contig", "start",
                                 "end", "length", "virus_score", "n_hallmarks", "touches_contig_end")}
        row["taxon"] = taxon(r["organism"])
        row["n_cds"] = len(c)
        for gname, _cats in GROUPS:
            row["n_" + re.sub(r"\W+", "_", gname.split(",")[0].split("&")[0].strip().lower())] = int((c["group_name"] == gname).sum())
        row["pct_unknown_function"] = round(100 * (c["function"] == "unknown function").mean(), 1)
        for f, labs_needed in FLAGS.items():
            row["has_" + f] = bool(labs & set(labs_needed))
        row["structural_core"] = bool(row["has_terL"] and row["has_portal"] and row["has_capsid"])
        rows.append(row)

    s = pd.DataFrame(rows)
    os.makedirs(a.out_dir, exist_ok=True)
    s.to_csv(os.path.join(a.out_dir, f"{a.label}_annot_summary.tsv"), sep="\t", index=False)
    pd.concat(allcds, ignore_index=True).to_csv(os.path.join(a.out_dir, f"{a.label}_cds.tsv"), sep="\t", index=False)

    pd.set_option("display.width", 200, "display.max_rows", 100)
    print(f"annotated: {len(s)} / {len(pp)} prophages" + (f"   missing/empty: {bad}" if bad else ""))
    print("\nCDS per prophage:", s["n_cds"].describe().round(1)[["min", "50%", "max"]].to_dict())
    print(f"percent unknown function, median: {s['pct_unknown_function'].median():.1f}")

    def tab(by):
        t = s.groupby(by).agg(prophages=("id", "size"), median_kb=("length", lambda x: round(x.median() / 1e3, 1)),
                              integrase=("has_integrase", "sum"), structural_core=("structural_core", "sum"),
                              lysis=("has_lysis", "sum"), median_unknown_pct=("pct_unknown_function", "median"))
        t["core_%"] = (100 * t["structural_core"] / t["prophages"]).round(0)
        return t

    print("\n== by taxon");           print(tab("taxon").to_string())
    print("\n== by assembly level");  print(tab("assembly_level").to_string())
    print("\n== touching a contig end vs structural_core")
    print(pd.crosstab(s["touches_contig_end"], s["structural_core"]).to_string())
    short = s[s["length"] < 15000]
    print(f"\n{len(short)} prophages shorter than 15 kb; structural_core among them: {int(short['structural_core'].sum())}")
    print("\nwritten to", a.out_dir)


if __name__ == "__main__":
    main()
