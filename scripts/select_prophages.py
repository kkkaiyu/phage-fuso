#!/usr/bin/env python3
"""Select geNomad prophages of a taxon across many assemblies and cut them out as FASTA.

Selection (all steps reported):
  1. genomes whose NCBI organism name matches --regex
  2. optionally one assembly per strain (best assembly level first, then fewest sequences)
  3. geNomad topology 'Provirus' only (whole-contig virus calls are not prophages)
  4. virus_score >= --min-score and n_hallmarks >= --min-hallmarks
     (defaults: geNomad's conservative values 0.8 and 1)
Prophages are numbered per assembly in genome order: <accession>_pp1, <accession>_pp2, ...

Writes to --out-dir:
  <id>.fna                  one FASTA per prophage (header '<id> <contig>_<start>-<end>', no ':' for Phold)
  <label>_prophages.fna     all sequences
  <label>_prophages.tsv     the selected prophages with host, assembly, scores, GC, and whether the
                            prophage touches the end of its contig (possibly truncated)
  <label>_excluded.tsv      calls that were left out and why

Usage:
    python scripts/select_prophages.py --label Fnu_all \
        --virus results/genomad_virus_summary.tsv --genome-table input/fuso_genomes/genome_table.tsv \
        --fna-dir input/fuso_genomes/fna --regex nucleatum \
        --out-dir results/prophages_nucleatum
"""
import argparse
import os
import re

import pandas as pd

BAD = re.compile(r"[^A-Za-z0-9._-]")
LEVEL_RANK = {"Complete Genome": 0, "Chromosome": 1, "Scaffold": 2, "Contig": 3}


def read_fasta(path):
    name, parts = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts)
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    if name is not None:
        yield name, "".join(parts)


def wrap(s, n=70):
    return "\n".join(s[i:i + n] for i in range(0, len(s), n))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--label", required=True)
    ap.add_argument("--virus", required=True)
    ap.add_argument("--genome-table", required=True)
    ap.add_argument("--fna-dir", required=True)
    ap.add_argument("--regex", default="nucleatum")
    ap.add_argument("--min-score", type=float, default=0.8)
    ap.add_argument("--min-hallmarks", type=int, default=1)
    ap.add_argument("--keep-redundant", action="store_true", help="do not collapse assemblies of one strain")
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()

    g = pd.read_csv(a.genome_table, sep="\t")
    g = g[g["organism"].astype(str).str.contains(a.regex, case=False, regex=True)].copy()
    g["rank"] = g["assembly_level"].map(LEVEL_RANK).fillna(9)
    g["strain_key"] = g["strain"].fillna("").astype(str).str.strip().str.upper()
    g.loc[g["strain_key"].isin(["", "NAN"]), "strain_key"] = g["accession"]
    g["key"] = g["organism"].astype(str).str.split().str[:2].str.join(" ") + "|" + g["strain_key"]
    nr = g.sort_values(["key", "rank", "n_seqs", "accession"]).drop_duplicates("key")
    keep = set(g["accession"] if a.keep_redundant else nr["accession"])

    v = pd.read_csv(a.virus, sep="\t")
    v = v[v["accession"].isin(g["accession"])].copy()
    v["reason"] = ""
    v.loc[~v["accession"].isin(keep), "reason"] = "redundant assembly of the same strain"
    v.loc[(v["reason"] == "") & (v["topology"] != "Provirus"), "reason"] = "whole-contig virus call, not a prophage"
    v.loc[(v["reason"] == "") & (v["virus_score"] < a.min_score), "reason"] = f"virus_score < {a.min_score}"
    v.loc[(v["reason"] == "") & (v["n_hallmarks"] < a.min_hallmarks), "reason"] = f"n_hallmarks < {a.min_hallmarks}"
    sel = v[v["reason"] == ""].copy()
    pos = sel["seq_name"].str.extract(r"\|provirus_(\d+)_(\d+)$").astype(int)
    sel["start"], sel["end"] = pos[0], pos[1]
    sel = sel.sort_values(["accession", "contig", "start"])
    sel["n"] = sel.groupby("accession").cumcount() + 1
    sel["id"] = sel["accession"] + "_pp" + sel["n"].astype(str)

    print(f"genomes matching /{a.regex}/: {len(g)}  ->  {len(keep)} after redundancy step")
    print(v["reason"].replace("", "KEPT").value_counts().to_string())
    os.makedirs(a.out_dir, exist_ok=True)

    info = g.set_index("accession")
    rows, allfa = [], []
    for acc, grp in sel.groupby("accession"):
        contigs = {BAD.sub("_", n): s.upper() for n, s in read_fasta(os.path.join(a.fna_dir, f"{acc}.fna"))}
        for _, r in grp.iterrows():
            c = contigs[r["contig"]]
            seq = c[r["start"] - 1:r["end"]]
            assert len(seq) == r["end"] - r["start"] + 1, (r["id"], len(seq))
            fa = f">{r['id']} {r['contig']}_{r['start']}-{r['end']}\n{wrap(seq)}\n"
            with open(os.path.join(a.out_dir, f"{r['id']}.fna"), "w") as fh:
                fh.write(fa)
            allfa.append(fa)
            rows.append({
                "id": r["id"], "accession": acc, "organism": info.loc[acc, "organism"],
                "strain": info.loc[acc, "strain"], "assembly_level": info.loc[acc, "assembly_level"],
                "contig": r["contig"], "start": r["start"], "end": r["end"], "length": len(seq),
                "virus_score": r["virus_score"], "n_hallmarks": r["n_hallmarks"],
                "marker_enrichment": r.get("marker_enrichment", ""), "taxonomy": r.get("taxonomy", ""),
                "gc": round((seq.count("G") + seq.count("C")) / len(seq), 4),
                "contig_len": len(c), "touches_contig_end": bool(r["start"] <= 1 or r["end"] >= len(c)),
            })
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(a.out_dir, f"{a.label}_prophages.tsv"), sep="\t", index=False)
    with open(os.path.join(a.out_dir, f"{a.label}_prophages.fna"), "w") as fh:
        fh.write("".join(allfa))
    v[v["reason"] != ""].to_csv(os.path.join(a.out_dir, f"{a.label}_excluded.tsv"), sep="\t", index=False)

    print(f"\nselected {len(out)} prophages in {out['accession'].nunique()} genomes")
    print("by assembly level:", out["assembly_level"].value_counts().to_dict())
    print("touching a contig end (possibly truncated):", int(out["touches_contig_end"].sum()))
    print("length kb  min/median/max: %.1f / %.1f / %.1f" % (out["length"].min() / 1e3,
                                                             out["length"].median() / 1e3,
                                                             out["length"].max() / 1e3))
    print("written to", a.out_dir)


if __name__ == "__main__":
    main()
