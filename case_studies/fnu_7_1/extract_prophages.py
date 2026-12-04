#!/usr/bin/env python3
"""Extract geNomad prophages of one assembly to FASTA and sanity-check them.

  * cuts every geNomad 'Provirus' call of --accession out of the assembly (optionally with flanks)
  * labels each with the known phage it matches (from known_hits.tsv of analyze_two_strains.py)
  * searches the published qPCR primers of phiFunu1/2/3 (Wilde & Allen-Vercoe 2023, Table 1)
    in the whole assembly and reports which extracted prophage each primer lands in; this tells
    you which prophage is phiFunu3, which has no GenBank sequence to align against

Outputs (in --out-dir):
  <label>_pp<N>.fna      one FASTA per prophage (header: <label>_pp<N> <contig>_<start>-<end>)
  <label>_prophages.fna  all of them
  <label>_prophages.tsv  coordinates, score, hallmarks, GC, matched known phage, primers inside

Usage:
    python scripts/extract_prophages.py \
        --virus results/genomad_virus_summary.tsv --fna-dir input/fuso_genomes/fna \
        --accession GCA_000158275.2 --label Fnu7_1 \
        --known-hits results/two_strains/known_hits.tsv --out-dir results/two_strains/prophages
"""
import argparse
import os
import re
import sys

import pandas as pd

BAD = re.compile(r"[^A-Za-z0-9._-]")

# qPCR primers, Wilde & Allen-Vercoe 2023 (Anaerobe 80:102718), Table 1 (7-1 targets)
PRIMERS = {
    "F1P1": ("phiFunu1", "TGGCTACTTGGAAATCATCG", "TTGTATGGTGGGTCAGTTAC"),
    "F1P3": ("phiFunu1", "TTTGGCTACTTGGAAATCATCG", "CATTGTATGGTGGGTCAGTTAC"),
    "F2P1": ("phiFunu2", "GTTCCACTACCAGCACAAG", "TCCAACGCAAAAGCCAATAG"),
    "F2P3": ("phiFunu2", "CAGTTGTTGTGATGGTAGATG", "GGCTTGGGGTGTAGAAAC"),
    "F3P3": ("phiFunu3", "GATGGCAGATGGACATACAC", "CAGGCTATTAAAGTTGGTCTTC"),
    "F3P4": ("phiFunu3", "TGGGCAATTAAGCAATTAGG", "TTTCCTCTCTCTGTGTATCTG"),
}
COMP = str.maketrans("ACGTacgt", "TGCAtgca")


def revcomp(s):
    return s.translate(COMP)[::-1]


def read_fasta(path):
    name, parts = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts).upper()
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    if name is not None:
        yield name, "".join(parts).upper()


def find_all(seq, pat):
    out, i = [], seq.find(pat)
    while i != -1:
        out.append(i)
        i = seq.find(pat, i + 1)
    return out


def wrap(s, n=70):
    return "\n".join(s[i:i + n] for i in range(0, len(s), n))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--virus", required=True)
    ap.add_argument("--fna-dir", required=True)
    ap.add_argument("--accession", required=True)
    ap.add_argument("--label", required=True)
    ap.add_argument("--known-hits", default=None)
    ap.add_argument("--flank", type=int, default=0, help="extra bp each side (default 0)")
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()

    v = pd.read_csv(a.virus, sep="\t")
    v = v[(v["accession"] == a.accession) & (v["topology"] == "Provirus")].copy()
    if v.empty:
        sys.exit(f"no prophage calls for {a.accession}")
    pos = v["seq_name"].str.extract(r"\|provirus_(\d+)_(\d+)$").astype(int)
    v["start"], v["end"] = pos[0], pos[1]

    contigs = {BAD.sub("_", n): s for n, s in read_fasta(os.path.join(a.fna_dir, f"{a.accession}.fna"))}
    known = pd.read_csv(a.known_hits, sep="\t") if a.known_hits else pd.DataFrame()
    if len(known):
        known = known[known["accession"] == a.accession]

    # primers in the whole assembly
    primer_hits = []  # (primer, phage, contig, start, end)
    for pid, (ph, fw, rv) in PRIMERS.items():
        for cn, s in contigs.items():
            fpos = [(p, "+") for p in find_all(s, fw)] + [(p, "-") for p in find_all(s, revcomp(fw))]
            rpos = [(p, "+") for p in find_all(s, rv)] + [(p, "-") for p in find_all(s, revcomp(rv))]
            for fp, fs in fpos:
                for rp, rs in rpos:
                    if fs != rs:
                        lo, hi = min(fp, rp), max(fp + len(fw), rp + len(rv))
                        if hi - lo < 3000:
                            primer_hits.append((pid, ph, cn, lo + 1, hi))
    os.makedirs(a.out_dir, exist_ok=True)

    rows, allfa = [], []
    v = v.sort_values(["contig", "start"]).reset_index(drop=True)
    for i, r in v.iterrows():
        n = i + 1
        pid = f"{a.label}_pp{n}"
        s0 = max(1, r["start"] - a.flank)
        e0 = min(len(contigs[r["contig"]]), r["end"] + a.flank)
        seq = contigs[r["contig"]][s0 - 1:e0]
        hdr = f">{pid} {r['contig']}_{s0}-{e0}"  # no ':' (phold rejects it)
        fa = f"{hdr}\n{wrap(seq)}\n"
        with open(os.path.join(a.out_dir, f"{pid}.fna"), "w") as fh:
            fh.write(fa)
        allfa.append(fa)

        kn = []
        if len(known):
            for _, k in known[known["contig"] == r["contig"]].iterrows():
                ov = max(0, min(e0, k["t_end"]) - max(s0, k["t_start"]) + 1)
                if ov >= 0.5 * k["region_len"]:
                    kn.append(k["phage"])
        pr = sorted({f"{p}({ph})" for p, ph, c, lo, hi in primer_hits
                     if c == r["contig"] and lo >= s0 and hi <= e0})
        rows.append({
            "id": pid, "accession": a.accession, "contig": r["contig"], "start": s0, "end": e0,
            "length": len(seq), "virus_score": r["virus_score"], "n_hallmarks": r["n_hallmarks"],
            "gc": round((seq.count("G") + seq.count("C")) / len(seq), 4),
            "known_phage": ";".join(sorted(set(kn))) or "-",
            "primers_inside": ";".join(pr) or "-",
        })
    with open(os.path.join(a.out_dir, f"{a.label}_prophages.fna"), "w") as fh:
        fh.write("".join(allfa))
    t = pd.DataFrame(rows)
    t.to_csv(os.path.join(a.out_dir, f"{a.label}_prophages.tsv"), sep="\t", index=False)

    pd.set_option("display.width", 200)
    print(t.to_string(index=False))
    print("\nprimer pairs found in the assembly (amplicon span):")
    if primer_hits:
        for p, ph, c, lo, hi in primer_hits:
            print(f"  {p} ({ph})  {c}:{lo}-{hi}  ({hi - lo + 1} bp)")
    else:
        print("  none (exact match only; the assembly may differ from the 7-1 sequence used for design)")
    print(f"\nwritten to {a.out_dir}/")


if __name__ == "__main__":
    main()
