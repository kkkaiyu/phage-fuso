"""Per-prophage summary of Pharokka/Phold annotations.

Reads a prophage table (column `id`) and the Phold output of every prophage; writes
  <out-dir>/annotation_summary.tsv   one row per prophage: host, assembly, length, CDS counts per
                                     function group, % unknown function, presence of key genes
  <out-dir>/cds.tsv                  every CDS of every prophage
and prints summaries by taxon and by assembly level.

'structural_core' is a rough heuristic, NOT a completeness measure: the prophage has genes named
as terminase large subunit, portal and capsid by keyword match on Phold product names.
"""
import os
import re

import pandas as pd

from .cds import GROUPS, group_of, read_cds, short_label

FLAGS = {"integrase": ("integrase",), "terL": ("terL",), "portal": ("portal",), "capsid": ("capsid",),
         "tail": ("tail fibre", "tape measure", "baseplate"), "lysis": ("holin", "lysin")}
META = ("id", "accession", "organism", "strain", "assembly_level", "contig", "start", "end",
        "length", "virus_score", "n_hallmarks", "touches_contig_end")


def taxon(org):
    org = str(org)
    sp = " ".join(org.split()[:2])
    m = re.search(r"subsp\.\s+(\w+)", org)
    return f"{sp} subsp. {m.group(1)}" if m else sp


def summarize(prophages, phold_dir, out_dir):
    pp = pd.read_csv(prophages, sep="\t")
    meta = [c for c in META if c in pp.columns]
    rows, allcds, bad = [], [], []
    for _, r in pp.iterrows():
        pid = r["id"]
        try:
            c, _ = read_cds(phold_dir, pid)
        except FileNotFoundError:
            bad.append(pid)
            continue
        if c.empty:
            bad.append(pid)
            continue
        c["group_name"] = c["function"].map(group_of).map(lambda i: GROUPS[i][0])
        c["label"] = c["product"].map(short_label)
        allcds.append(c)
        labs = set(c["label"])
        row = {k: r[k] for k in meta}
        if "organism" in r:
            row["taxon"] = taxon(r["organism"])
        row["n_cds"] = len(c)
        for gname, _cats in GROUPS:
            row["n_" + re.sub(r"\W+", "_", gname.split(",")[0].split("&")[0].strip().lower())] = \
                int((c["group_name"] == gname).sum())
        row["pct_unknown_function"] = round(100 * (c["function"] == "unknown function").mean(), 1)
        for f, labs_needed in FLAGS.items():
            row["has_" + f] = bool(labs & set(labs_needed))
        row["structural_core"] = bool(row["has_terL"] and row["has_portal"] and row["has_capsid"])
        rows.append(row)
    if not rows:
        raise SystemExit(f"ERROR: no annotated prophages found under {phold_dir}")

    s = pd.DataFrame(rows)
    os.makedirs(out_dir, exist_ok=True)
    s.to_csv(os.path.join(out_dir, "annotation_summary.tsv"), sep="\t", index=False)
    pd.concat(allcds, ignore_index=True).to_csv(os.path.join(out_dir, "cds.tsv"), sep="\t", index=False)

    pd.set_option("display.width", 200, "display.max_rows", 100)
    print(f"annotated: {len(s)} / {len(pp)} prophages" + (f"   missing/empty: {bad}" if bad else ""))
    print("\nCDS per prophage:", s["n_cds"].describe().round(1)[["min", "50%", "max"]].to_dict())
    print(f"percent unknown function, median: {s['pct_unknown_function'].median():.1f}")

    def tab(by):
        t = s.groupby(by).agg(prophages=("id", "size"),
                              median_kb=("length", lambda x: round(x.median() / 1e3, 1)),
                              integrase=("has_integrase", "sum"), structural_core=("structural_core", "sum"),
                              lysis=("has_lysis", "sum"), median_unknown_pct=("pct_unknown_function", "median"))
        t["core_%"] = (100 * t["structural_core"] / t["prophages"]).round(0)
        return t

    for by, label in (("taxon", "taxon"), ("assembly_level", "assembly level")):
        if by in s.columns:
            print(f"\n== by {label}")
            print(tab(by).to_string())
    if "touches_contig_end" in s.columns:
        print("\n== touching a contig end vs structural_core")
        print(pd.crosstab(s["touches_contig_end"], s["structural_core"]).to_string())
    short = s[s["length"] < 15000]
    print(f"\n{len(short)} prophages shorter than 15 kb; structural_core among them: "
          f"{int(short['structural_core'].sum())}")
    print("\nwritten to", out_dir)
