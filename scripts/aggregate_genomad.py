#!/usr/bin/env python3
"""Aggregate geNomad batch results into per-virus and per-genome tables.

Reads  <genomad-dir>/batch_*/batch_*_summary/batch_*_{virus,plasmid}_summary.tsv
Joins  the genome table from summarize_fuso_metadata.py
Writes <out-dir>/genomad_virus_summary.tsv   one row per predicted virus sequence
       <out-dir>/genomad_per_genome.tsv      one row per genome (all 1375, incl. zero hits)
       <genomad-dir>/all_virus.fna           all predicted virus sequences (large; keep in out/)

Sequence names look like  <accession>__<contig>  or  <accession>__<contig>|provirus_<start>_<end>.

Usage:
    python scripts/aggregate_genomad.py \
        --genomad-dir out/genomad \
        --genome-table input/fuso_genomes/genome_table.tsv \
        --out-dir results
"""
import argparse
import glob
import os
import sys

import pandas as pd


def split_name(name: str):
    acc, rest = name.split("__", 1)
    contig = rest.split("|", 1)[0]
    return acc, contig


def read_batches(genomad_dir: str, kind: str) -> pd.DataFrame:
    frames = []
    for path in sorted(glob.glob(os.path.join(genomad_dir, "batch_*", "batch_*_summary",
                                              f"batch_*_{kind}_summary.tsv"))):
        df = pd.read_csv(path, sep="\t")
        if df.empty:  # header-only file: its columns are typed 'object' and would
            continue  # turn numeric columns into text after concat
        df["batch"] = "_".join(os.path.basename(path).split("_")[:2])
        frames.append(df)
    if not frames:
        return pd.DataFrame()
    return pd.concat(frames, ignore_index=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--genomad-dir", required=True)
    ap.add_argument("--genome-table", required=True)
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()

    # every batch must have a virus summary; otherwise results are incomplete
    batches = sorted(glob.glob(os.path.join(a.genomad_dir, "batch_*")))
    batches = [b for b in batches if os.path.isdir(b)]
    missing = [os.path.basename(b) for b in batches
               if not glob.glob(os.path.join(b, "batch_*_summary", "batch_*_virus_summary.tsv"))]
    if missing:
        sys.exit(f"ERROR: batches without virus summary: {missing}")
    print(f"batches found: {len(batches)}")

    virus = read_batches(a.genomad_dir, "virus")
    plasmid = read_batches(a.genomad_dir, "plasmid")
    genomes = pd.read_csv(a.genome_table, sep="\t")

    if not virus.empty:
        parts = virus["seq_name"].map(split_name)
        virus["accession"] = parts.str[0]
        virus["contig"] = parts.str[1]
        virus["tax_lowest"] = virus["taxonomy"].fillna("").map(
            lambda s: next((x for x in reversed(s.split(";")) if x), "")
        )
        unknown = set(virus["accession"]) - set(genomes["accession"])
        if unknown:
            sys.exit(f"ERROR: accessions not in genome table: {sorted(unknown)[:5]} ...")
        keep_g = ["accession", "species", "assembly_level", "n_seqs", "total_len",
                  "checkm_completeness", "size_outlier"]
        keep_g = [c for c in keep_g if c in genomes.columns]
        vt = virus.merge(genomes[keep_g], on="accession", how="left")
        front = ["accession", "contig", "seq_name", "length", "topology", "coordinates",
                 "n_genes", "virus_score", "fdr", "n_hallmarks", "marker_enrichment",
                 "taxonomy", "tax_lowest", "species", "assembly_level", "n_seqs",
                 "total_len", "checkm_completeness", "size_outlier", "batch"]
        vt = vt[[c for c in front if c in vt.columns]]
    else:
        vt = pd.DataFrame()

    os.makedirs(a.out_dir, exist_ok=True)
    vt.to_csv(os.path.join(a.out_dir, "genomad_virus_summary.tsv"), sep="\t", index=False)

    # per genome
    pg = genomes.copy()
    if not virus.empty:
        g = virus.groupby("accession")
        agg = pd.DataFrame({
            "n_virus_seqs": g.size(),
            "n_provirus": g["topology"].apply(lambda s: int((s == "Provirus").sum())),
            "virus_total_bp": g["length"].sum(),
            "max_virus_score": g["virus_score"].max(),
        })
        pg = pg.merge(agg, left_on="accession", right_index=True, how="left")
    else:
        for c in ("n_virus_seqs", "n_provirus", "virus_total_bp", "max_virus_score"):
            pg[c] = pd.NA
    if not plasmid.empty:
        plasmid["accession"] = plasmid["seq_name"].map(lambda n: split_name(n)[0])
        pg = pg.merge(plasmid.groupby("accession").size().rename("n_plasmid_seqs"),
                      left_on="accession", right_index=True, how="left")
    else:
        pg["n_plasmid_seqs"] = 0
    for c in ("n_virus_seqs", "n_provirus", "virus_total_bp", "n_plasmid_seqs"):
        pg[c] = pg[c].fillna(0).astype(int)
    pg.to_csv(os.path.join(a.out_dir, "genomad_per_genome.tsv"), sep="\t", index=False)

    # combined virus FASTA (large; stays in genomad-dir, which is git-ignored)
    fa_out = os.path.join(a.genomad_dir, "all_virus.fna")
    n_fa = 0
    with open(fa_out, "w") as out:
        for p in sorted(glob.glob(os.path.join(a.genomad_dir, "batch_*", "batch_*_summary",
                                               "batch_*_virus.fna"))):
            with open(p) as fh:
                for line in fh:
                    n_fa += line.startswith(">")
                    out.write(line)

    # report
    n_gen = len(pg)
    n_hit = int((pg["n_virus_seqs"] > 0).sum())
    print(f"\ngenomes: {n_gen}; with >=1 virus sequence: {n_hit} ({100 * n_hit / n_gen:.1f}%)")
    print(f"virus sequences: {len(vt)} (fasta records: {n_fa}); "
          f"provirus: {int((vt['topology'] == 'Provirus').sum()) if len(vt) else 0}")
    if len(vt) != n_fa:
        print("WARNING: table rows != FASTA records", file=sys.stderr)
    print(f"genomes with >=1 plasmid sequence: {int((pg['n_plasmid_seqs'] > 0).sum())}")
    if len(vt):
        print("\nvirus sequences per genome (all genomes):")
        print(pg["n_virus_seqs"].describe().round(2).to_string())
        print("\nvirus_score:")
        print(vt["virus_score"].describe().round(3).to_string())
        print("\nlowest taxon (top 10):")
        print(vt["tax_lowest"].replace("", "unclassified").value_counts().head(10).to_string())
        print("\nfraction of genomes with >=1 virus, by species (species n>=20):")
        s = pg.groupby("species").agg(n=("accession", "size"),
                                      with_virus=("n_virus_seqs", lambda x: int((x > 0).sum())))
        s["pct"] = (100 * s["with_virus"] / s["n"]).round(1)
        print(s[s["n"] >= 20].sort_values("n", ascending=False).to_string())
        print("\nfraction of genomes with >=1 virus, by assembly level:")
        s = pg.groupby("assembly_level").agg(n=("accession", "size"),
                                             with_virus=("n_virus_seqs", lambda x: int((x > 0).sum())))
        s["pct"] = (100 * s["with_virus"] / s["n"]).round(1)
        print(s.to_string())
    print(f"\nwrote {a.out_dir}/genomad_virus_summary.tsv, genomad_per_genome.tsv, {fa_out}")


if __name__ == "__main__":
    main()
