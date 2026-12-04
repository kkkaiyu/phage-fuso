#!/usr/bin/env python3
"""Deduplicate NCBI metadata.tsv (one row per assembly), merge with seqkit
fna_stats.tsv, print QC summaries and write a slim table.

dataformat expands repeated BioSample fields into several rows per assembly,
so metadata.tsv has many more rows than assemblies. This script keeps one
row per 'Assembly Accession'.

Usage:
    python scripts/summarize_fuso_metadata.py [DIR]
    DIR defaults to input/fuso_genomes (must contain metadata.tsv, fna_stats.tsv)
Output: DIR/genome_table.tsv
"""
import os
import sys

import pandas as pd

KEEP = {
    "Assembly Accession": "accession",
    "Organism Name": "organism",
    "Organism Infraspecific Names Strain": "strain",
    "Assembly Level": "assembly_level",
    "Assembly Stats Total Sequence Length": "ncbi_total_len",
    "Assembly Stats Number of Contigs": "ncbi_n_contigs",
    "Assembly Stats Contig N50": "contig_n50",
    "Assembly BioSample Accession": "biosample",
    "Assembly Refseq Category": "refseq_category",
    "Assembly Paired Assembly Accession": "paired_accession",
    "CheckM completeness": "checkm_completeness",
    "CheckM contamination": "checkm_contamination",
    "Source Database": "source_db",
}
MIN_LEN, MAX_LEN = 1_000_000, 4_000_000  # sanity window only, not a filter


def main() -> None:
    d = sys.argv[1] if len(sys.argv) > 1 else "input/fuso_genomes"
    meta_path = os.path.join(d, "metadata.tsv")
    stats_path = os.path.join(d, "fna_stats.tsv")

    meta = pd.read_csv(
        meta_path, sep="\t", low_memory=False,
        usecols=lambda c: c in KEEP,
    )
    missing = [c for c in KEEP if c not in meta.columns]
    if missing:
        print("note: columns not in metadata.tsv:", missing)
    n_rows = len(meta)
    meta = meta.drop_duplicates("Assembly Accession").rename(columns=KEEP)
    print(f"metadata rows: {n_rows} -> unique assemblies: {len(meta)}")

    st = pd.read_csv(stats_path, sep="\t")
    st["accession"] = st["file"].map(lambda p: os.path.basename(p)[: -len(".fna")])
    st = st[["accession", "num_seqs", "sum_len", "N50"]].rename(
        columns={"num_seqs": "n_seqs", "sum_len": "total_len", "N50": "fna_n50"}
    ) if "N50" in st.columns else st[["accession", "num_seqs", "sum_len"]].rename(
        columns={"num_seqs": "n_seqs", "sum_len": "total_len"}
    )

    t = meta.merge(st, on="accession", how="outer", indicator=True)
    print("\nmerge check (both = ok):")
    print(t["_merge"].value_counts().to_string())
    t = t.drop(columns="_merge")

    t["species"] = (
        t["organism"].fillna("NA").str.split().str[:2].str.join(" ")
    )
    t["size_outlier"] = (t["total_len"] < MIN_LEN) | (t["total_len"] > MAX_LEN)

    print("\nspecies (top 20):")
    print(t["species"].value_counts().head(20).to_string())
    print("\nassembly level:")
    print(t["assembly_level"].value_counts(dropna=False).to_string())
    print(f"\nsize outliers (<{MIN_LEN:,} or >{MAX_LEN:,} bp): {int(t['size_outlier'].sum())}")
    if "checkm_completeness" in t:
        print("CheckM available for:", int(t["checkm_completeness"].notna().sum()), "assemblies")
    if "biosample" in t:
        dup = t["biosample"].notna() & t["biosample"].duplicated(keep=False)
        print("assemblies sharing a BioSample with another:", int(dup.sum()))
    print("\ntotal_len (bp) describe:")
    print(t["total_len"].describe().round(0).to_string())

    out = os.path.join(d, "genome_table.tsv")
    t.sort_values("accession").to_csv(out, sep="\t", index=False)
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
