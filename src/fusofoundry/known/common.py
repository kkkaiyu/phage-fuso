"""Shared helpers for the known-phage stage."""
import sys
from pathlib import Path

import pandas as pd


def accessions(phages_dir):
    f = Path(phages_dir) / "accessions.txt"
    if not f.exists():
        sys.exit(f"ERROR: {f} missing; run `fuso acquire phages` first")
    return [x.strip() for x in f.read_text().split() if x.strip()]


def meta_table(path):
    m = pd.read_csv(path, sep="\t")
    return m.drop_duplicates("Accession").set_index("Accession")


def complete_accessions(phages_dir, meta):
    """Accessions of the list whose NCBI Virus completeness is COMPLETE."""
    m = meta_table(meta)
    return [a for a in accessions(phages_dir) if a in m.index and m.loc[a, "Completeness"] == "COMPLETE"]


def split_fa(phages_dir, acc):
    p = Path(phages_dir) / "split" / f"{acc}.fa"
    if not (p.exists() and p.stat().st_size):
        sys.exit(f"ERROR: missing {p}")
    return p
