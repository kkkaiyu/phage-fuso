#!/usr/bin/env python3
"""Concatenate many genome FASTAs into batch FASTAs for geNomad.

geNomad pays a large fixed cost per run (loading/searching the marker DB), so
running many genomes in one FASTA is much cheaper than one run per genome.
Every contig is renamed '<accession>__<contig>' so results can be split back
per genome. '__' is used because geNomad itself uses '|' in provirus names.

Usage:
    python scripts/make_genomad_batches.py \
        --genomes-dir input/fuso_genomes/fna \
        --out-dir out/genomad_batches \
        --batch-size 50 [--limit N]
Writes: <out-dir>/batch_001.fna ... and <out-dir>/manifest.tsv
"""
import argparse
import os
import re

BAD = re.compile(r"[^A-Za-z0-9._-]")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--genomes-dir", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--batch-size", type=int, default=50)
    ap.add_argument("--limit", type=int, default=0, help="only first N genomes (for timing tests)")
    a = ap.parse_args()

    files = sorted(f for f in os.listdir(a.genomes_dir) if f.endswith(".fna"))
    if a.limit:
        files = files[: a.limit]
    os.makedirs(a.out_dir, exist_ok=True)

    manifest = open(os.path.join(a.out_dir, "manifest.tsv"), "w")
    manifest.write("batch\taccession\tn_contigs\ttotal_len\n")
    out = None
    n_batches = 0
    for i, fn in enumerate(files):
        if i % a.batch_size == 0:
            if out:
                out.close()
            n_batches += 1
            out = open(os.path.join(a.out_dir, f"batch_{n_batches:03d}.fna"), "w")
        acc = fn[: -len(".fna")]
        n_contigs = total = 0
        seen = set()
        with open(os.path.join(a.genomes_dir, fn)) as fh:
            for line in fh:
                if line.startswith(">"):
                    name = BAD.sub("_", line[1:].split()[0])
                    if name in seen:  # sanitising must not create duplicates
                        raise SystemExit(f"duplicate contig name in {acc}: {name}")
                    seen.add(name)
                    n_contigs += 1
                    out.write(f">{acc}__{name}\n")
                else:
                    total += len(line.strip())
                    out.write(line if line.endswith("\n") else line + "\n")
        manifest.write(f"batch_{n_batches:03d}\t{acc}\t{n_contigs}\t{total}\n")
    if out:
        out.close()
    manifest.close()
    print(f"{len(files)} genomes -> {n_batches} batch file(s) in {a.out_dir}")


if __name__ == "__main__":
    main()
