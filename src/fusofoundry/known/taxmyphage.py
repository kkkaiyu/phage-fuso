"""taxMyPhage on the complete known phages (partial sequences are excluded).

Database: taxmyphage install -db db/taxmyphage_db --db_version current  (downloaded 2026-11-27).
Writes <out>/<acc>/Summary_taxonomy.tsv per phage and <results>/taxmyphage_summary.tsv.
"""
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd

from . import common


def run(phages_dir, meta, db, out, threads=8):
    if shutil.which("taxmyphage") is None:
        sys.exit("ERROR: taxmyphage not found in PATH (it is in the phage-annot2 env)")
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    todo = common.complete_accessions(phages_dir, meta)
    print(f"{len(todo)} complete phages")
    failed = []
    for acc in todo:
        if (out / acc / "Summary_taxonomy.tsv").exists() and (out / acc / "Summary_taxonomy.tsv").stat().st_size:
            print("skip", acc)
            continue
        fa = common.split_fa(phages_dir, acc)
        print("taxmyphage", acc, flush=True)
        with open(out / f"{acc}.log", "w") as log:
            r = subprocess.run(["taxmyphage", "run", "-i", str(fa), "-t", str(threads), "-db", str(db),
                                "-o", str(out / acc), "-p", acc, "-f"], stdout=log, stderr=subprocess.STDOUT)
        if r.returncode:
            print("FAILED", acc)
            failed.append(acc)
    if failed:
        sys.exit(f"failed: {failed}")


def summarize(work, results):
    fs = sorted(Path(work).glob("*/Summary_taxonomy.tsv"))
    if not fs:
        sys.exit(f"ERROR: no Summary_taxonomy.tsv under {work}")
    d = pd.concat([pd.read_csv(f, sep="\t", index_col=0) for f in fs], ignore_index=True)
    Path(results).mkdir(parents=True, exist_ok=True)
    out = Path(results) / "taxmyphage_summary.tsv"
    d[["Genome", "Class", "Genus", "Species", "Message"]].to_csv(out, sep="\t", index=False)
    print(len(d), "genomes")
    print(d["Genus"].value_counts())
    print("wrote", out)
    return out
