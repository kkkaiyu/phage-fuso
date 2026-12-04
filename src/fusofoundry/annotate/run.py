"""Annotation stage: Pharokka -> Phold on every FASTA in a directory (any sequence set).

Merged from run_annot_prophages.pbs, submit_annot_prophages.sh, run_pharokka_all.sh and
run_phold.pbs. One FASTA per sequence, named <id>.<ext>; results go to
<out>/pharokka/<id>/ and <out>/phold/<id>/. Lane i handles every NLANES-th file. Resumable.
Never change --lanes for the same --out while lanes are running or unfinished.
"""
import glob
import subprocess
from pathlib import Path

from .. import paths


def submit(fasta_dir, out, lanes=4, pattern="*.fna", strip="", cuda="2", only="",
           dryrun=False, repo=None):
    repo = Path(repo) if repo else paths.repo_root()
    pbs = repo / paths.PBS_TEMPLATES / "run_annotate.pbs"
    if not pbs.exists():
        raise SystemExit(f"ERROR: missing PBS template {pbs}")
    fasta_dir = Path(fasta_dir).resolve()
    n = len(glob.glob(str(fasta_dir / pattern)))
    if n == 0:
        raise SystemExit(f"ERROR: no files matching {pattern} in {fasta_dir}")
    lanes = max(1, min(lanes, n))
    out = Path(out)
    out = out if out.is_absolute() else repo / out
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
