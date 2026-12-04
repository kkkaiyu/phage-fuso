"""geNomad stage: batch genomes -> submit PBS lanes -> aggregate results.

Merged from make_genomad_batches.py, submit_genomad.sh and aggregate_genomad.py.
Contigs are renamed '<accession>__<contig>' so results split back per genome
('__' because geNomad itself uses '|' in provirus names).
"""
import glob
import os
import subprocess
import sys
from pathlib import Path

import pandas as pd

from .. import paths
from ..io import BAD_NAME


# ---------------------------------------------------------------- batch
def make_batches(genomes_dir, out_dir, batch_size=50, limit=0):
    files = sorted(f for f in os.listdir(genomes_dir) if f.endswith(".fna"))
    if limit:
        files = files[:limit]
    os.makedirs(out_dir, exist_ok=True)
    manifest = open(os.path.join(out_dir, "manifest.tsv"), "w")
    manifest.write("batch\taccession\tn_contigs\ttotal_len\n")
    out, n_batches = None, 0
    for i, fn in enumerate(files):
        if i % batch_size == 0:
            if out:
                out.close()
            n_batches += 1
            out = open(os.path.join(out_dir, f"batch_{n_batches:03d}.fna"), "w")
        acc = fn[: -len(".fna")]
        n_contigs = total = 0
        seen = set()
        with open(os.path.join(genomes_dir, fn)) as fh:
            for line in fh:
                if line.startswith(">"):
                    name = BAD_NAME.sub("_", line[1:].split()[0])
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
    print(f"{len(files)} genomes -> {n_batches} batch file(s) in {out_dir}")


# ---------------------------------------------------------------- submit
def submit(batch_dir, out_dir, nlanes=4, dryrun=False, repo=None):
    repo = Path(repo) if repo else paths.repo_root()
    pbs = repo / paths.PBS_TEMPLATES / "run_genomad_lane.pbs"
    if not pbs.exists():
        raise SystemExit(f"ERROR: missing PBS template {pbs}")
    batch_dir, out_dir = Path(batch_dir).resolve(), Path(out_dir).resolve()
    n = len(glob.glob(str(batch_dir / "batch_*.fna")))
    if n == 0:
        raise SystemExit(f"ERROR: no batch_*.fna in {batch_dir}")
    if nlanes > n:
        print(f"note: only {n} batches, using {n} lane(s)")
        nlanes = n
    (repo / "logs").mkdir(exist_ok=True)
    print(f"batches={n} lanes={nlanes} batch_dir={batch_dir} out_dir={out_dir}")
    for lane in range(nlanes):
        cmd = ["qsub", "-N", f"genomad_lane{lane}", "-v",
               f"LANE={lane},NLANES={nlanes},BATCH_DIR={batch_dir},OUT_DIR={out_dir}", str(pbs)]
        if dryrun:
            print(" ".join(cmd))
        else:
            subprocess.run(cmd, check=True, cwd=repo)


# ---------------------------------------------------------------- aggregate
def _split_name(name):
    acc, rest = name.split("__", 1)
    return acc, rest.split("|", 1)[0]


def _read_batches(genomad_dir, kind):
    frames = []
    for path in sorted(glob.glob(os.path.join(genomad_dir, "batch_*", "batch_*_summary",
                                              f"batch_*_{kind}_summary.tsv"))):
        df = pd.read_csv(path, sep="\t")
        if df.empty:  # header-only file: columns typed 'object' would turn numerics to text
            continue
        df["batch"] = "_".join(os.path.basename(path).split("_")[:2])
        frames.append(df)
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def aggregate(genomad_dir, genome_table, out_dir):
    batches = [b for b in sorted(glob.glob(os.path.join(genomad_dir, "batch_*"))) if os.path.isdir(b)]
    missing = [os.path.basename(b) for b in batches
               if not glob.glob(os.path.join(b, "batch_*_summary", "batch_*_virus_summary.tsv"))]
    if missing:
        sys.exit(f"ERROR: batches without virus summary: {missing}")
    print(f"batches found: {len(batches)}")

    virus = _read_batches(genomad_dir, "virus")
    plasmid = _read_batches(genomad_dir, "plasmid")
    genomes = pd.read_csv(genome_table, sep="\t")

    if not virus.empty:
        parts = virus["seq_name"].map(_split_name)
        virus["accession"] = parts.str[0]
        virus["contig"] = parts.str[1]
        virus["tax_lowest"] = virus["taxonomy"].fillna("").map(
            lambda s: next((x for x in reversed(s.split(";")) if x), ""))
        unknown = set(virus["accession"]) - set(genomes["accession"])
        if unknown:
            sys.exit(f"ERROR: accessions not in genome table: {sorted(unknown)[:5]} ...")
        keep_g = [c for c in ["accession", "species", "assembly_level", "n_seqs", "total_len",
                              "checkm_completeness", "size_outlier"] if c in genomes.columns]
        vt = virus.merge(genomes[keep_g], on="accession", how="left")
        front = ["accession", "contig", "seq_name", "length", "topology", "coordinates",
                 "n_genes", "virus_score", "fdr", "n_hallmarks", "marker_enrichment",
                 "taxonomy", "tax_lowest", "species", "assembly_level", "n_seqs",
                 "total_len", "checkm_completeness", "size_outlier", "batch"]
        vt = vt[[c for c in front if c in vt.columns]]
    else:
        vt = pd.DataFrame()

    os.makedirs(out_dir, exist_ok=True)
    vt.to_csv(os.path.join(out_dir, "virus_summary.tsv"), sep="\t", index=False)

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
        plasmid["accession"] = plasmid["seq_name"].map(lambda n: _split_name(n)[0])
        pg = pg.merge(plasmid.groupby("accession").size().rename("n_plasmid_seqs"),
                      left_on="accession", right_index=True, how="left")
    else:
        pg["n_plasmid_seqs"] = 0
    for c in ("n_virus_seqs", "n_provirus", "virus_total_bp", "n_plasmid_seqs"):
        pg[c] = pg[c].fillna(0).astype(int)
    pg.to_csv(os.path.join(out_dir, "per_genome.tsv"), sep="\t", index=False)

    # combined virus FASTA is large: stays next to the geNomad output, not in results/
    fa_out = os.path.join(genomad_dir, "all_virus.fna")
    n_fa = 0
    with open(fa_out, "w") as out:
        for p in sorted(glob.glob(os.path.join(genomad_dir, "batch_*", "batch_*_summary",
                                               "batch_*_virus.fna"))):
            with open(p) as fh:
                for line in fh:
                    n_fa += line.startswith(">")
                    out.write(line)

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
        for col, label, minn in (("species", "species (n>=20)", 20), ("assembly_level", "assembly level", 0)):
            print(f"\nfraction of genomes with >=1 virus, by {label}:")
            s = pg.groupby(col).agg(n=("accession", "size"),
                                    with_virus=("n_virus_seqs", lambda x: int((x > 0).sum())))
            s["pct"] = (100 * s["with_virus"] / s["n"]).round(1)
            print(s[s["n"] >= minn].sort_values("n", ascending=False).to_string())
    print(f"\nwrote {out_dir}/virus_summary.tsv, per_genome.tsv, {fa_out}")
