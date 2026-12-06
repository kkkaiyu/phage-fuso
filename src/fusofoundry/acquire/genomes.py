"""Download all genome assemblies of a taxon from NCBI and build the genome table.

Merged from download_fuso_genomes.sh and summarize_fuso_metadata.py. Idempotent: every step is
skipped when its output exists, and `datasets rehydrate` resumes.

Layout of <dir>:
  metadata.jsonl  metadata.tsv   NCBI metadata (dataformat expands BioSample fields into several
                                 rows per assembly, so metadata.tsv has more rows than assemblies)
  pkg/                           dehydrated + rehydrated NCBI package
  fna/<accession>.fna            one FASTA per assembly
  fna_stats.tsv                  seqkit stats
  genome_table.tsv               one row per assembly: metadata + seqkit stats (used by every stage)

Needs: datasets, dataformat (conda-forge ncbi-datasets-cli), seqkit; internet access (login node
if compute nodes are offline). NCBI_API_KEY in the environment raises the rate limit.
"""
import os
import shutil
import subprocess
import sys
import zipfile
from pathlib import Path

import pandas as pd

from .. import paths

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


def _run(cmd, dryrun, stdout_path=None):
    """Run cmd; stdout goes to stdout_path (opened only when really running)."""
    print("+", " ".join(map(str, cmd)) + (f" > {stdout_path}" if stdout_path else ""), flush=True)
    if dryrun:
        return
    if stdout_path:
        tmp = f"{stdout_path}.part"          # never leave a truncated file behind on failure
        with open(tmp, "w") as fh:
            subprocess.run(cmd, check=True, stdout=fh)
        os.replace(tmp, stdout_path)
    else:
        subprocess.run(cmd, check=True)


def download(out, taxon="Fusobacterium", workers=5, dryrun=False):
    out = Path(out)
    if not dryrun:
        for tool in ("datasets", "dataformat", "seqkit"):
            if shutil.which(tool) is None:
                sys.exit(f"ERROR: '{tool}' not found in PATH")
    out.mkdir(parents=True, exist_ok=True)
    Path(paths.TMP_ROOT).mkdir(parents=True, exist_ok=True)
    os.environ["TMPDIR"] = paths.TMP_ROOT
    here = os.getcwd()
    os.chdir(out)
    try:
        _download_in_cwd(out, taxon, workers, dryrun)
    finally:
        os.chdir(here)


def _download_in_cwd(out, taxon, workers, dryrun):
    print(f"taxon={taxon} out={out}")

    # 1. metadata first: how many assemblies, what quality
    meta_jsonl = Path("metadata.jsonl")
    if not (meta_jsonl.exists() and meta_jsonl.stat().st_size > 0):
        _run(["datasets", "summary", "genome", "taxon", taxon, "--assembly-source", "GenBank",
              "--exclude-atypical", "--as-json-lines"], dryrun, "metadata.jsonl")
    n_meta = sum(1 for _ in open("metadata.jsonl")) if Path("metadata.jsonl").exists() else 0
    print(f"assemblies listed by NCBI: {n_meta}")
    _run(["dataformat", "tsv", "genome", "--inputfile", "metadata.jsonl"], dryrun, "metadata.tsv")

    # 2. dehydrated package (small zip), then rehydrate (resumable). Skipped when every FASTA is
    #    already in fna/ (pkg/ is only a scratch package and may have been deleted to save space).
    have = len(list(Path("fna").glob("*.fna"))) if Path("fna").is_dir() else 0
    complete = n_meta > 0 and have >= n_meta
    if complete:
        print(f"fna/ already holds {have} FASTA files for {n_meta} assemblies: skipping download")
    if not complete and not Path("pkg/ncbi_dataset").is_dir():
        _run(["datasets", "download", "genome", "taxon", taxon, "--assembly-source", "GenBank",
              "--exclude-atypical", "--include", "genome", "--dehydrated",
              "--filename", "fuso_dehydrated.zip"], dryrun)
        if not dryrun:
            Path("pkg").mkdir(exist_ok=True)
            with zipfile.ZipFile("fuso_dehydrated.zip") as z:
                z.extractall("pkg")
    if not complete:
        _run(["datasets", "rehydrate", "--directory", "pkg", "--max-workers", str(workers)], dryrun)

    # 3. one FASTA per assembly: fna/<accession>.fna
    Path("fna").mkdir(exist_ok=True)
    for f in sorted(Path("pkg/ncbi_dataset/data").glob("*/*_genomic.fna")) if not complete else []:
        dst = Path("fna") / f"{f.parent.name}.fna"
        if not (dst.exists() and dst.stat().st_size):
            shutil.copy(f, dst)
    fna = sorted(Path("fna").glob("*.fna"))
    print(f"fna files: {len(fna)} (listed: {n_meta})")
    if len(fna) != n_meta:
        print("WARNING: fna count != metadata count, check before running geNomad", file=sys.stderr)

    # 4. basic stats for QC and for choosing --splits / resources later
    _run(["seqkit", "stats", "-a", "-T", *map(str, fna)], dryrun, "fna_stats.tsv")


def build_table(d):
    """Deduplicate metadata.tsv (one row per assembly), merge with seqkit stats, write genome_table.tsv."""
    d = Path(d)
    meta = pd.read_csv(d / "metadata.tsv", sep="\t", low_memory=False, usecols=lambda c: c in KEEP)
    missing = [c for c in KEEP if c not in meta.columns]
    if missing:
        print("note: columns not in metadata.tsv:", missing)
    n_rows = len(meta)
    meta = meta.drop_duplicates("Assembly Accession").rename(columns=KEEP)
    print(f"metadata rows: {n_rows} -> unique assemblies: {len(meta)}")

    st = pd.read_csv(d / "fna_stats.tsv", sep="\t")
    st["accession"] = st["file"].map(lambda p: os.path.basename(p)[: -len(".fna")])
    st = st[["accession", "num_seqs", "sum_len", "N50"]].rename(
        columns={"num_seqs": "n_seqs", "sum_len": "total_len", "N50": "fna_n50"}
    ) if "N50" in st.columns else st[["accession", "num_seqs", "sum_len"]].rename(
        columns={"num_seqs": "n_seqs", "sum_len": "total_len"})

    t = meta.merge(st, on="accession", how="outer", indicator=True)
    print("\nmerge check (both = ok):")
    print(t["_merge"].value_counts().to_string())
    t = t.drop(columns="_merge")

    t["species"] = t["organism"].fillna("NA").str.split().str[:2].str.join(" ")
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

    out = d / "genome_table.tsv"
    t.sort_values("accession").to_csv(out, sep="\t", index=False)
    print(f"\nwrote {out}")
    return out
