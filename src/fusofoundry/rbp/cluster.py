"""Sequence-level clustering of the Tier A RBP proteins (mmseqs2 easy-cluster).

Input  : rbp_candidates.faa from `fuso rbp extract` (headers genome|cds|tier<T>|product).
Outputs: <out-dir>/rbpA_cluster.tsv         mmseqs representative <tab> member
         <out-dir>/rbp_tierA_cluster_reps.faa  one sequence per cluster
Needs seqkit and mmseqs on PATH. Scratch files go to $FUSO_TMP (default /data1/Kai/tmp), never /tmp.
The thresholds are exploratory, not derived from the literature.
"""
import argparse
import os
import shutil
import subprocess
import sys

from fusofoundry import paths


def run(cmd, **kw):
    r = subprocess.run(cmd, **kw)
    if r.returncode:
        sys.exit(f"ERROR: {' '.join(cmd[:2])} failed (exit {r.returncode})")
    return r


def main(argv=None):
    ap = argparse.ArgumentParser(prog="fuso rbp cluster")
    ap.add_argument("--faa", default="results/known/rbp_candidates.faa")
    ap.add_argument("--out-dir", default="results/known/rbp")
    from fusofoundry.paths import pipeline_config
    cfg = pipeline_config().get("rbp", {}).get("cluster", {})
    ap.add_argument("--id", type=float, default=cfg.get("id", 0.5), help="mmseqs --min-seq-id")
    ap.add_argument("--cov", type=float, default=cfg.get("cov", 0.8), help="mmseqs -c (coverage of both sequences)")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--tier", default="A", help="tier to cluster (A, A2, B, C)")
    a = ap.parse_args(argv)
    for tool in ("seqkit", "mmseqs"):
        if not shutil.which(tool):
            sys.exit(f"ERROR: {tool} not on PATH")
    scratch = os.path.join(paths.TMP_ROOT, "fuso_rbp")
    shutil.rmtree(scratch, ignore_errors=True)       # our own scratch dir only
    os.makedirs(scratch)
    os.makedirs(a.out_dir, exist_ok=True)
    tier_faa = os.path.join(scratch, f"tier{a.tier}.faa")
    with open(tier_faa, "w") as fh:
        run(["seqkit", "grep", "-n", "-r", "-p", rf"\|tier{a.tier}\|", a.faa], stdout=fh)
    n = sum(1 for l in open(tier_faa) if l.startswith(">"))
    print(f"tier {a.tier} proteins: {n}")
    if n == 0:
        sys.exit("ERROR: no sequences of that tier")
    pre = os.path.join(scratch, "rbp")
    run(["mmseqs", "easy-cluster", tier_faa, pre, os.path.join(scratch, "work"),
         "--min-seq-id", str(a.id), "-c", str(a.cov), "--threads", str(a.threads), "-v", "1"])
    cl = os.path.join(a.out_dir, "rbpA_cluster.tsv")
    shutil.copy(pre + "_cluster.tsv", cl)
    reps = sorted({l.split("\t")[0] for l in open(cl)})
    print(f"clusters: {len(reps)}")
    rep_list = os.path.join(scratch, "reps.txt")
    open(rep_list, "w").write("\n".join(reps) + "\n")
    with open(os.path.join(a.out_dir, "rbp_tierA_cluster_reps.faa"), "w") as fh:
        run(["seqkit", "grep", "-f", rep_list, tier_faa], stdout=fh)
    print("wrote", cl, "and rbp_tierA_cluster_reps.faa")


if __name__ == "__main__":
    main()
