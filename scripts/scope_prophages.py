#!/usr/bin/env python3
"""Scope a taxon before running the prophage workflow on it (reads existing tables only).

Prints and writes (to --out-dir):
  1. genomes per taxon (species + subspecies parsed from the NCBI organism name) by assembly level
  2. geNomad 'Provirus' calls per taxon, and how many genomes have >= 1
  3. a filter funnel using geNomad's documented conservative thresholds
     (virus_score >= 0.8, n_hallmarks >= 1, marker_enrichment >= 1.5)
  4. a non-redundant genome set: one assembly per strain, best assembly level first
  scope_genomes.tsv / scope_prophages.tsv  the genomes and prophage calls that were counted

Whole-contig 'virus' calls (topology other than Provirus) are counted separately and are NOT
treated as prophages here: they are whole sequences predicted to be viral, which in draft
assemblies often means a contig that is only partly or not at all viral.

Usage:
    python scripts/scope_prophages.py --virus results/genomad_virus_summary.tsv \
        --genome-table input/fuso_genomes/genome_table.tsv --regex nucleatum \
        --out-dir results/scope_nucleatum
"""
import argparse
import os
import re

import pandas as pd

LEVEL_RANK = {"Complete Genome": 0, "Chromosome": 1, "Scaffold": 2, "Contig": 3}


def taxon(org):
    org = str(org)
    sp = " ".join(org.split()[:2])
    m = re.search(r"subsp\.\s+(\w+)", org)
    return f"{sp} subsp. {m.group(1)}" if m else sp


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--virus", required=True)
    ap.add_argument("--genome-table", required=True)
    ap.add_argument("--regex", default="nucleatum", help="case-insensitive, matched on the organism name")
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()

    g = pd.read_csv(a.genome_table, sep="\t")
    g = g[g["organism"].astype(str).str.contains(a.regex, case=False, regex=True)].copy()
    g["taxon"] = g["organism"].map(taxon)
    g["rank"] = g["assembly_level"].map(LEVEL_RANK).fillna(9)
    v = pd.read_csv(a.virus, sep="\t")
    v = v[v["accession"].isin(g["accession"])].copy()
    pv = v[v["topology"] == "Provirus"].copy()
    wc = v[v["topology"] != "Provirus"]
    pd.set_option("display.width", 200, "display.max_rows", 200)

    print(f"genomes matching /{a.regex}/: {len(g)}   prophage (Provirus) calls: {len(pv)}   "
          f"whole-contig virus calls (not counted): {len(wc)}\n")

    print("== genomes per taxon x assembly level")
    t1 = pd.crosstab(g["taxon"], g["assembly_level"], margins=True)
    print(t1.to_string())

    n_pp = pv.groupby("accession").size()
    g["n_prophage"] = g["accession"].map(n_pp).fillna(0).astype(int)
    print("\n== prophage calls per taxon (genomes with >= 1 in the last column)")
    t2 = g.groupby("taxon").agg(genomes=("accession", "size"), prophages=("n_prophage", "sum"),
                                genomes_with_ge1=("n_prophage", lambda s: int((s > 0).sum())),
                                median_per_genome=("n_prophage", "median"),
                                max_per_genome=("n_prophage", "max"))
    print(t2.to_string())

    print("\n== prophage length (kb) quartiles")
    print((pv["length"] / 1000).describe().round(1).to_string())

    print("\n== filter funnel (geNomad conservative thresholds, applied one after another)")
    f1 = pv[pv["virus_score"] >= 0.8]
    f2 = f1[f1["n_hallmarks"] >= 1]
    f3 = f2[f2["marker_enrichment"] >= 1.5]
    for lab, d in (("all Provirus calls", pv), ("+ virus_score >= 0.8", f1),
                   ("+ n_hallmarks >= 1", f2), ("+ marker_enrichment >= 1.5", f3)):
        print(f"  {lab:32s} {len(d):5d} prophages in {d['accession'].nunique():4d} genomes")

    print("\n== non-redundant set: one assembly per strain (best level, then fewest sequences)")
    g["strain_key"] = g["strain"].fillna("").astype(str).str.strip().str.upper()
    g.loc[g["strain_key"].isin(["", "NAN"]), "strain_key"] = g["accession"]
    g["key"] = g["taxon"] + "|" + g["strain_key"]
    nr = g.sort_values(["key", "rank", "n_seqs", "accession"]).drop_duplicates("key")
    pv_nr = pv[pv["accession"].isin(nr["accession"])]
    print(f"  strains: {len(nr)}   (from {len(g)} assemblies)")
    print(f"  prophages in the non-redundant set: {len(pv_nr)} in {pv_nr['accession'].nunique()} genomes")
    print(f"  of which in Complete Genome / Chromosome assemblies: "
          f"{int(pv_nr['assembly_level'].isin(['Complete Genome', 'Chromosome']).sum())}")
    print("  non-redundant set by level:", nr["assembly_level"].value_counts().to_dict())

    os.makedirs(a.out_dir, exist_ok=True)
    g.drop(columns=["rank"]).assign(non_redundant=g["accession"].isin(nr["accession"])).to_csv(
        os.path.join(a.out_dir, "scope_genomes.tsv"), sep="\t", index=False)
    pv.to_csv(os.path.join(a.out_dir, "scope_prophages.tsv"), sep="\t", index=False)
    print("\nwritten to", a.out_dir)


if __name__ == "__main__":
    main()
