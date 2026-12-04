#!/usr/bin/env python3
"""Pull geNomad calls for selected assemblies and compare them with known phages.

For each selected assembly:
  1. list every geNomad virus call (prophage = geNomad topology 'Provirus', plus whole-contig calls)
  2. align the known phage genomes (e.g. input/phages.fa) to the assembly with minimap2
  3. merge alignments into hit regions and report how much of each region is covered by a
     geNomad call, so you can see which known phages geNomad found, partly found, or missed

Outputs (in --out-dir):
  calls.tsv         geNomad calls of the selected assemblies (with start/end on the contig)
  known_hits.tsv    known-phage hit regions + overlap with geNomad calls
  per_assembly.tsv  per-assembly counts

Usage (from the repo root):
    python scripts/analyze_two_strains.py \
        --virus results/genomad_virus_summary.tsv \
        --genome-table input/fuso_genomes/genome_table.tsv \
        --fna-dir input/fuso_genomes/fna \
        --phages input/phages.fa \
        --accessions GCA_000158275.2,GCA_000273625.1,GCA_000178895.1,GCA_003019785.1,GCA_050233995.1 \
        --out-dir results/two_strains
"""
import argparse
import os
import re
import shutil
import subprocess
import sys
import tempfile

import pandas as pd

BAD = re.compile(r"[^A-Za-z0-9._-]")  # same rule as make_genomad_batches.py
MIN_ALN = 500        # ignore alignments shorter than this (bp)
MIN_IDENT = 0.70     # matches / alignment length
MERGE_GAP = 5000     # merge alignments of one phage on one contig closer than this (bp)
MIN_REGION = 2000    # report regions with at least this many aligned bp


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


def contig_lengths(fna):
    """sanitised contig name -> (original name, length)"""
    out = {}
    for name, seq in read_fasta(fna):
        out[BAD.sub("_", name)] = (name, len(seq))
    return out


def parse_paf(lines):
    """-> list of (qname, qlen, qs, qe, tname, ts, te, mlen, blen)"""
    hits = []
    for ln in lines:
        f = ln.rstrip("\n").split("\t")
        if len(f) < 12:
            continue
        hits.append((f[0], int(f[1]), int(f[2]), int(f[3]), f[5], int(f[7]), int(f[8]),
                     int(f[9]), int(f[10])))
    return hits


def align(phages, target):
    """Align phage genomes (query) to the assembly (target)."""
    if shutil.which("minimap2"):
        r = subprocess.run(["minimap2", "-x", "asm20", "-N", "50", "-t", "4", target, phages],
                           capture_output=True, text=True)
        if r.returncode != 0:
            sys.exit(f"minimap2 failed:\n{r.stderr}")
        return parse_paf(r.stdout.splitlines())
    try:
        import mappy
    except ImportError:
        sys.exit("ERROR: need minimap2 on PATH (or the python package mappy)")
    al = mappy.Aligner(target, preset="asm20", best_n=50)
    hits = []
    for name, seq in read_fasta(phages):
        for h in al.map(seq):
            hits.append((name, len(seq), h.q_st, h.q_en, h.ctg, h.r_st, h.r_en, h.mlen, h.blen))
    return hits


def union_len(ivs):
    tot, cur_s, cur_e = 0, None, None
    for s, e in sorted(ivs):
        if cur_e is None or s > cur_e:
            if cur_e is not None:
                tot += cur_e - cur_s
            cur_s, cur_e = s, e
        else:
            cur_e = max(cur_e, e)
    if cur_e is not None:
        tot += cur_e - cur_s
    return tot


def merge_regions(hits):
    """hits of ONE phage on ONE contig -> merged regions"""
    hits = sorted(hits, key=lambda h: h[5])
    groups, cur = [], [hits[0]]
    for h in hits[1:]:
        if h[5] - max(x[6] for x in cur) <= MERGE_GAP:
            cur.append(h)
        else:
            groups.append(cur)
            cur = [h]
    groups.append(cur)
    return groups


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--virus", required=True)
    ap.add_argument("--genome-table", required=True)
    ap.add_argument("--fna-dir", required=True)
    ap.add_argument("--phages", required=True, help="FASTA of known phage genomes")
    ap.add_argument("--accessions", required=True, help="comma-separated assembly accessions")
    ap.add_argument("--focus", default=r"KR13171",
                    help="regex on phage names to flag as focus phages (default: phiFunu1/2)")
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()

    accs = [x.strip() for x in a.accessions.split(",") if x.strip()]
    gt = pd.read_csv(a.genome_table, sep="\t").set_index("accession")
    miss = [x for x in accs if x not in gt.index]
    if miss:
        sys.exit(f"ERROR: not in genome table: {miss}")

    # ---- geNomad calls ----
    v = pd.read_csv(a.virus, sep="\t")
    v = v[v["accession"].isin(accs)].copy()

    def span(r):
        m = re.search(r"\|provirus_(\d+)_(\d+)$", r["seq_name"])
        if m:
            return int(m.group(1)), int(m.group(2))
        return 1, int(r["length"])  # whole-contig call

    if len(v):
        v[["start", "end"]] = v.apply(lambda r: pd.Series(span(r)), axis=1)
        v["prophage"] = v["topology"].eq("Provirus")  # raw geNomad term, shown as prophage
    for c in ("strain", "assembly_level", "n_seqs"):
        v[c] = v["accession"].map(gt[c]) if len(v) else []
    cols = ["accession", "strain", "assembly_level", "contig", "topology", "start", "end", "length",
            "virus_score", "n_hallmarks", "marker_enrichment", "n_genes", "taxonomy"]
    cols = [c for c in cols if c in v.columns]
    os.makedirs(a.out_dir, exist_ok=True)
    v = v.sort_values(["accession", "contig", "start"])
    v[cols].to_csv(os.path.join(a.out_dir, "calls.tsv"), sep="\t", index=False)

    # ---- known phage alignments ----
    focus = re.compile(a.focus)
    rows = []
    for acc in accs:
        fna = os.path.join(a.fna_dir, f"{acc}.fna")
        if not os.path.exists(fna):
            sys.exit(f"ERROR: missing {fna}")
        clen = contig_lengths(fna)
        orig2san = {o: s for s, (o, _) in clen.items()}
        hits = [h for h in align(a.phages, fna)
                if h[8] >= MIN_ALN and h[7] / max(h[8], 1) >= MIN_IDENT]
        calls = v[v["accession"] == acc]
        by_key = {}
        for h in hits:
            by_key.setdefault((h[0], h[4]), []).append(h)
        for (ph, tname), hs in by_key.items():
            san = orig2san.get(tname, BAD.sub("_", tname))
            cc = calls[calls["contig"] == san]
            for g in merge_regions(hs):
                ts, te = min(x[5] for x in g), max(x[6] for x in g)
                aln = sum(x[8] for x in g)
                if aln < MIN_REGION:
                    continue
                qlen = g[0][1]
                qcov = union_len([(x[2], x[3]) for x in g]) / qlen
                ident = sum(x[7] for x in g) / aln
                best, best_ov = None, 0
                for _, c in cc.iterrows():
                    ov = max(0, min(te, c["end"]) - max(ts, c["start"] - 1))
                    if ov > best_ov:
                        best, best_ov = c, ov
                reg_len = te - ts
                rows.append({
                    "accession": acc, "strain": gt.loc[acc, "strain"],
                    "assembly_level": gt.loc[acc, "assembly_level"],
                    "phage": ph, "focus": bool(focus.search(ph)), "phage_len": qlen,
                    "contig": san, "t_start": ts + 1, "t_end": te, "region_len": reg_len,
                    "phage_cov": round(qcov, 3), "identity": round(ident, 3),
                    "overlap_bp": best_ov,
                    "region_covered": round(best_ov / reg_len, 3) if reg_len else 0,
                    "call_topology": best["topology"] if best is not None else "",
                    "call_start": int(best["start"]) if best is not None else "",
                    "call_end": int(best["end"]) if best is not None else "",
                    "call_score": best["virus_score"] if best is not None else "",
                    "call_hallmarks": best["n_hallmarks"] if best is not None else "",
                })
    kh = pd.DataFrame(rows)
    if len(kh):
        kh = kh.sort_values(["accession", "contig", "t_start"])
    kh.to_csv(os.path.join(a.out_dir, "known_hits.tsv"), sep="\t", index=False)

    # ---- per-assembly summary ----
    per = []
    for acc in accs:
        c = v[v["accession"] == acc]
        p = c[c["topology"] == "Provirus"]
        h = kh[kh["accession"] == acc] if len(kh) else kh
        per.append({
            "accession": acc, "strain": gt.loc[acc, "strain"],
            "level": gt.loc[acc, "assembly_level"], "n_seqs": gt.loc[acc, "n_seqs"],
            "total_len": gt.loc[acc, "total_len"],
            "n_calls": len(c), "n_prophage": len(p),
            "prophage_bp": int(p["length"].sum()) if len(p) else 0,
            "n_whole_contig": len(c) - len(p),
            "known_regions": len(h),
            "known_regions_covered>=0.9": int((h["region_covered"] >= 0.9).sum()) if len(h) else 0,
        })
    per = pd.DataFrame(per)
    per.to_csv(os.path.join(a.out_dir, "per_assembly.tsv"), sep="\t", index=False)

    pd.set_option("display.width", 220)
    pd.set_option("display.max_columns", 30)
    print("\n== per assembly ==")
    print(per.to_string(index=False))
    print("\n== geNomad calls ==")
    print(v[cols].drop(columns=["taxonomy"], errors="ignore").to_string(index=False)
          if len(v) else "(none)")
    print("\n== known-phage hit regions (focus phages first) ==")
    if len(kh):
        show = kh.sort_values(["focus"], ascending=False)[
            ["accession", "phage", "contig", "t_start", "t_end", "phage_cov", "identity",
             "region_covered", "call_topology", "call_start", "call_end", "call_score",
             "call_hallmarks"]]
        print(show.to_string(index=False))
    else:
        print("(no hit regions)")
    print(f"\nwritten to {a.out_dir}/")


if __name__ == "__main__":
    main()
