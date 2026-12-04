#!/usr/bin/env python3
"""Pack the 'before CheckV' and 'after CheckV' prophage reports into one zip.

Layout of the zip:
  README.txt                  what is in the package and how the two sets differ
  before_checkv/              report folder made with --stage before (raw geNomad boundaries)
  after_checkv/               report folder made with --stage after  (CheckV-trimmed boundaries)
  checkv_before_after.tsv     coordinates, quality and edge distances, before vs after
  checkv_raw/                 CheckV's own output tables and FASTA files
  SHA256SUMS.txt

Usage:
    python scripts/bundle_before_after.py --label Fnu7_1 \
        --before-dir results/two_strains/prophage_report \
        --after-dir results/two_strains/prophage_report_checkv \
        --checkv-table results/two_strains/prophages_checkv/checkv_before_after.tsv \
        --checkv-dir out/checkv/Fnu7_1 --out results/two_strains/Fnu7_1_prophages_before_after_checkv.zip
"""
import argparse
import hashlib
import os
import zipfile

import pandas as pd


def main():
    ap = argparse.ArgumentParser()
    for k in ("label", "before_dir", "after_dir", "checkv_table", "checkv_dir", "out"):
        ap.add_argument("--" + k.replace("_", "-"), required=True)
    a = ap.parse_args()
    t = pd.read_csv(a.checkv_table, sep="\t")

    lines = [f"{a.label}: prophages of Fusobacterium animalis 7_1, before and after CheckV", "",
             "before_checkv/  raw geNomad boundaries (as predicted)",
             "after_checkv/   boundaries after CheckV end_to_end trimming",
             "Each folder has an .xlsx report (Summary, CDS, Primers, Notes), FASTA and annotated GenBank files.",
             "", "Per prophage (coordinates on the assembly contig; 1-based):"]
    for _, r in t.iterrows():
        l = (f"- {r['id']}: before {int(r['before_start']):,}-{int(r['before_end']):,} ({int(r['before_length']):,} bp); "
             f"after {int(r['after_start']):,}-{int(r['after_end']):,} ({int(r['after_length']):,} bp); "
             f"CheckV: {r.get('checkv_checkv_quality', r.get('checkv_quality', '?'))}, "
             f"completeness {r.get('checkv_completeness', '?')} ({r.get('checkv_completeness_method', '?')}), "
             f"{r['checkv_action']}.")
        lines.append(l)
        if pd.notna(r.get("phage_start")):
            lines.append(f"    vs sequenced phage {r['known_phage']}: left {int(r['left_extra_before']):+d} -> "
                         f"{int(r['left_extra_after']):+d} bp, right {int(r['right_extra_before']):+d} -> "
                         f"{int(r['right_extra_after']):+d} bp (positive = extra sequence, negative = phage missing); "
                         f"sequenced-phage bp lost after trimming: {int(r['phage_bp_lost'])}.")
    lines += ["", "Neither set is the exact phage genome. Use the sequenced phage (KR131710.1, KR131711.1) where exact "
              "boundaries matter; phiFunu3 has no sequenced reference.",
              "Check integrity with SHA256SUMS.txt."]

    files = []  # (path on disk, name in zip)
    for sub, d in (("before_checkv", a.before_dir), ("after_checkv", a.after_dir)):
        for f in sorted(os.listdir(d)):
            if f.endswith(".zip") or f == "SHA256SUMS.txt":
                continue
            files.append((os.path.join(d, f), f"{sub}/{f}"))
    files.append((a.checkv_table, "checkv_before_after.tsv"))
    for f in ("quality_summary.tsv", "completeness.tsv", "contamination.tsv", "proviruses.fna", "viruses.fna"):
        p = os.path.join(a.checkv_dir, f)
        if os.path.exists(p):
            files.append((p, f"checkv_raw/{f}"))

    sums = []
    for p, n in files:
        h = hashlib.sha256(open(p, "rb").read()).hexdigest()
        sums.append(f"{h}  {n}")
    with zipfile.ZipFile(a.out, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("README.txt", "\n".join(lines) + "\n")
        for p, n in files:
            z.write(p, n)
        z.writestr("SHA256SUMS.txt", "\n".join(sums) + "\n")
    print("\n".join(lines))
    print(f"\nwritten {a.out} ({os.path.getsize(a.out) / 1024:.0f} kB, {len(files) + 2} files)")


if __name__ == "__main__":
    main()
