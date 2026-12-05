"""Annotation stage: Pharokka -> Phold on every FASTA in a directory (any sequence set).

Merged from run_annot_prophages.pbs, submit_annot_prophages.sh, run_pharokka_all.sh and
run_phold.pbs. One FASTA per sequence, named <id>.<ext>; results go to
<out>/pharokka/<id>/ and <out>/phold/<id>/. Lane i handles every NLANES-th file. Resumable.
Never change --lanes for the same --out while lanes are running or unfinished.

Results are keyed by id only, so before submitting every id is checked against the sequence that was
annotated under that id: a marker <out>/inputs/<id>.md5 (sequence md5) is written on first use; ids that
were annotated before the markers existed are checked against the sequence inside their Pharokka GenBank.
An id that now stands for a different sequence stops the submission (that would silently reuse the wrong
annotation, e.g. a prophage numbered differently under id_mode filtered and stable).
"""
import glob
import hashlib
import subprocess
from pathlib import Path

from .. import paths
from ..io import read_fasta


def _md5(seq):
    return hashlib.md5(seq.upper().encode()).hexdigest()


def _fasta_md5(path):
    return _md5("".join(read_fasta(path).values()))


def _gbk_md5(path):
    from Bio import SeqIO
    return _md5("".join(str(r.seq) for r in SeqIO.parse(str(path), "genbank")))


def check_ids(files, out, strip="", dryrun=False):
    """Compare every input sequence with what is already annotated under its id; write markers."""
    out = Path(out)
    conflicts, legacy, new = [], 0, 0
    for f in files:
        f = Path(f)
        name = f.name[:-len(f.suffix)] if f.suffix else f.name
        sid = name[len(strip):] if strip and name.startswith(strip) else name
        m = _fasta_md5(f)
        marker = out / "inputs" / f"{sid}.md5"
        if marker.exists():
            old = marker.read_text().split()[0]
            if old != m:
                conflicts.append(sid)
            continue
        gbk = out / "pharokka" / sid / f"{sid}.gbk"
        if gbk.exists():                       # annotated before the markers existed: verify, then adopt
            if _gbk_md5(gbk) != m:
                conflicts.append(sid)
                continue
            legacy += 1
        else:
            new += 1
        if not dryrun:
            marker.parent.mkdir(parents=True, exist_ok=True)
            marker.write_text(m + "\n")
    if conflicts:
        raise SystemExit(
            f"ERROR: {len(conflicts)} id(s) already annotated for a DIFFERENT sequence, e.g. {conflicts[:5]}.\n"
            f"       Do not reuse these ids in {out}: use another --out, or move the old results away.")
    print(f"id check: {new} new, {legacy} existing verified against their annotated sequence, "
          f"{len(files) - new - legacy} already marked")


def submit(fasta_dir, out, lanes=4, pattern="*.fna", strip="", cuda="2", only="",
           dryrun=False, repo=None, register_only=False):
    repo = Path(repo) if repo else paths.repo_root()
    pbs = repo / paths.PBS_TEMPLATES / "run_annotate.pbs"
    if not pbs.exists():
        raise SystemExit(f"ERROR: missing PBS template {pbs}")
    fasta_dir = Path(fasta_dir).resolve()
    files = sorted(glob.glob(str(fasta_dir / pattern)))
    n = len(files)
    if n == 0:
        raise SystemExit(f"ERROR: no files matching {pattern} in {fasta_dir}")
    lanes = max(1, min(lanes, n))
    out = Path(out)
    out = out if out.is_absolute() else repo / out
    check_ids(files, out, strip, dryrun and not register_only)
    if register_only:
        return
    (repo / "logs").mkdir(exist_ok=True)
    print(f"{n} sequences, {lanes} lanes -> {out}")
    for i in range(lanes):
        env = (f"LANE={i},NLANES={lanes},FA_DIR={fasta_dir},OUT={out},PATTERN={pattern},"
               f"STRIP={strip},CUDA_DEV={cuda},ONLY={only}")
        cmd = ["qsub", "-N", f"annot_lane{i}", "-o", str(repo / "logs" / f"annot_lane{i}.log"),
               "-v", env, str(pbs)]
        if dryrun:
            print(" ".join(cmd))
        else:
            subprocess.run(cmd, check=True, cwd=repo)
