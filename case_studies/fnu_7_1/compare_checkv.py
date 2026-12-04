#!/usr/bin/env python3
"""Compare the geNomad prophages before and after CheckV trimming.

Reads the CheckV end_to_end output (quality_summary.tsv, proviruses.fna, viruses.fna) and, for each
prophage, finds the CheckV sequence inside the original prophage by exact string search (so it does
not depend on CheckV's coordinate convention). Writes

  <out-dir>/checkv_before_after.tsv   one row per prophage: coordinates, length, CheckV quality,
                                      completeness, contamination, and for phiFunu1/2 how far each
                                      edge is from the sequenced phage before and after trimming
  <out-dir>/<label>_ppN.fna           the trimmed ('after') sequences, header '<id> <contig>_<s>-<e>'
  <out-dir>/<label>_prophages.fna     all of them
  <out-dir>/<label>_prophages.tsv     same columns as extract_prophages.py, so the annotation, plot and
                                      report scripts can be re-run on the trimmed set

Usage:
    python scripts/compare_checkv.py --label Fnu7_1 \
        --prophages results/two_strains/prophages/Fnu7_1_prophages.tsv \
        --fasta-dir results/two_strains/prophages \
        --checkv-dir out/checkv/Fnu7_1 \
        --known-hits results/two_strains/known_hits.tsv \
        --fna-dir input/fuso_genomes/fna \
        --out-dir results/two_strains/prophages_checkv
"""
import argparse
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from extract_prophages import BAD, PRIMERS, find_all, read_fasta, revcomp, wrap  # noqa: E402

NAMES = {"KR131710.1": "φFunu1", "KR131711.1": "φFunu2"}


def read_ids(path):
    out = {}
    if os.path.exists(path):
        for n, s in read_fasta(path):
            out[n] = s
    return out


def main():
    ap = argparse.ArgumentParser()
    for k in ("label", "prophages", "fasta_dir", "checkv_dir", "fna_dir", "out_dir"):
        ap.add_argument("--" + k.replace("_", "-"), required=True)
    ap.add_argument("--known-hits", default=None)
    a = ap.parse_args()

    pp = pd.read_csv(a.prophages, sep="\t")
    q = pd.read_csv(os.path.join(a.checkv_dir, "quality_summary.tsv"), sep="\t").set_index("contig_id")
    prov = read_ids(os.path.join(a.checkv_dir, "proviruses.fna"))
    vir = read_ids(os.path.join(a.checkv_dir, "viruses.fna"))
    kh = pd.read_csv(a.known_hits, sep="\t") if a.known_hits and os.path.exists(a.known_hits) else pd.DataFrame()
    acc = str(pp["accession"].iloc[0])
    contigs = {BAD.sub("_", n): s for n, s in read_fasta(os.path.join(a.fna_dir, f"{acc}.fna"))}
    os.makedirs(a.out_dir, exist_ok=True)

    rows, new_rows, allfa = [], [], []
    for _, r in pp.iterrows():
        pid = r["id"]
        orig = "".join(s for _, s in read_fasta(os.path.join(a.fasta_dir, f"{pid}.fna"))).upper()
        pieces = [(n, s.upper()) for n, s in prov.items() if n.split()[0].rsplit("_", 1)[0] == pid or n.split()[0] == pid]
        how = "no change (CheckV kept the whole sequence)"
        new = orig
        if pieces:
            n, new = max(pieces, key=lambda t: len(t[1]))
            how = "trimmed by CheckV (provirus)"
        elif pid in vir:
            new = vir[pid].upper()
            how = "kept as a whole virus"
        off = orig.find(new)
        if off < 0:
            rc = revcomp(new)
            off = orig.find(rc)
            if off >= 0:
                new = rc
        if off < 0:
            print(f"WARNING: {pid}: CheckV sequence not found inside the prophage; keeping the original")
            new, off, how = orig, 0, how + " [sequence not locatable, original kept]"
        s0, e0 = int(r["start"]) + off, int(r["start"]) + off + len(new) - 1
        qr = q.loc[pid] if pid in q.index else None

        # known phage edges
        ph, ps, pe = "", None, None
        if len(kh):
            for _, x in kh.iterrows():
                if x["accession"] == r["accession"] and x["contig"] == r["contig"] and x["phage"] in NAMES:
                    ov = max(0, min(r["end"], x["t_end"]) - max(r["start"], x["t_start"]) + 1)
                    if ov >= 0.5 * x["region_len"]:
                        ph, ps, pe = x["phage"], int(x["t_start"]), int(x["t_end"])
        row = {
            "id": pid, "known_phage": ph or "-",
            "before_start": int(r["start"]), "before_end": int(r["end"]), "before_length": len(orig),
            "after_start": s0, "after_end": e0, "after_length": len(new),
            "trimmed_left_bp": s0 - int(r["start"]), "trimmed_right_bp": int(r["end"]) - e0,
            "checkv_action": how,
        }
        if qr is not None:
            for c in ("provirus", "gene_count", "viral_genes", "host_genes", "checkv_quality",
                      "miuvig_quality", "completeness", "completeness_method", "contamination", "warnings"):
                if c in qr.index:
                    row["checkv_" + c if not c.startswith("checkv") else c] = qr[c]
        if ps is not None:
            row.update({
                "phage_start": ps, "phage_end": pe,
                "left_extra_before": ps - int(r["start"]), "right_extra_before": int(r["end"]) - pe,
                "left_extra_after": ps - s0, "right_extra_after": e0 - pe,
                "phage_fully_inside_after": bool(s0 <= ps and e0 >= pe),
                "phage_bp_lost": max(0, s0 - ps) + max(0, pe - e0),
            })
        rows.append(row)

        # outputs for re-running the downstream scripts
        c = contigs[r["contig"]]
        seq = c[s0 - 1:e0]
        pr = []
        for pidn, (pph, fw, rv) in PRIMERS.items():
            f = [(p, "+") for p in find_all(c, fw)] + [(p, "-") for p in find_all(c, revcomp(fw))]
            rr = [(p, "+") for p in find_all(c, rv)] + [(p, "-") for p in find_all(c, revcomp(rv))]
            for fp, fs in f:
                for rp, rs in rr:
                    if fs != rs:
                        lo, hi = min(fp, rp) + 1, max(fp + len(fw), rp + len(rv))
                        if hi - lo < 3000 and lo >= s0 and hi <= e0:
                            pr.append(f"{pidn}({pph})")
        hdr = f">{pid} {r['contig']}_{s0}-{e0}"
        with open(os.path.join(a.out_dir, f"{pid}.fna"), "w") as fh:
            fh.write(f"{hdr}\n{wrap(seq)}\n")
        allfa.append(f"{hdr}\n{wrap(seq)}\n")
        nr = r.to_dict()
        nr.update({"start": s0, "end": e0, "length": len(seq),
                   "gc": round((seq.count("G") + seq.count("C")) / len(seq), 4),
                   "primers_inside": ";".join(sorted(set(pr))) or "-"})
        new_rows.append(nr)

    with open(os.path.join(a.out_dir, f"{a.label}_prophages.fna"), "w") as fh:
        fh.write("".join(allfa))
    pd.DataFrame(new_rows).to_csv(os.path.join(a.out_dir, f"{a.label}_prophages.tsv"), sep="\t", index=False)
    res = pd.DataFrame(rows)
    res.to_csv(os.path.join(a.out_dir, "checkv_before_after.tsv"), sep="\t", index=False)
    pd.set_option("display.width", 220, "display.max_columns", 50, "display.max_colwidth", 60)
    print(res.set_index("id").T.to_string())
    print("\nwritten to", a.out_dir)


if __name__ == "__main__":
    main()
