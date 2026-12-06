"""BACPHLIP lifestyle prediction (virulent vs temperate) for every known phage.

BACPHLIP lives in its own conda env (default `bacphlip`); the sequence is copied next to its
output because BACPHLIP writes <input>.bacphlip, <input>.6frame and <input>.hmmsearch beside the
input. The call is fixed in advance: probability >= 0.5 is the prediction; `low_conf` when the
higher probability is < 0.8. Treat it as a hint: partial genomes can lack the marker genes.
"""
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd

from . import common


def _cmd(env, fa):
    if shutil.which("bacphlip"):
        return ["bacphlip", "-i", str(fa), "-f"]
    if shutil.which("conda") is None:
        sys.exit("ERROR: neither bacphlip nor conda is in PATH")
    return ["conda", "run", "-n", env, "--no-capture-output", "bacphlip", "-i", str(fa), "-f"]


def run(phages_dir, out, env="bacphlip"):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    failed = []
    for acc in common.accessions(phages_dir):
        fa = out / f"{acc}.fa"
        res = Path(f"{fa}.bacphlip")
        if res.exists() and res.stat().st_size:
            print("skip", acc)
            continue
        shutil.copy(common.split_fa(phages_dir, acc), fa)
        print("bacphlip", acc, flush=True)
        with open(out / f"{acc}.log", "w") as log:
            r = subprocess.run(_cmd(env, fa), stdout=log, stderr=subprocess.STDOUT)
        if r.returncode or not res.exists():
            print("FAILED", acc)
            failed.append(acc)
    if failed:
        sys.exit(f"failed: {failed}")


def summarize(work, results, phages_dir=None):
    """Summary of the phages in the accession list (stale files in `work` are ignored)."""
    keep = set(common.accessions(phages_dir)) if phages_dir else None
    rows = []
    for f in sorted(Path(work).glob("*.fa.bacphlip")):
        acc = f.name[: -len(".fa.bacphlip")]
        if keep is not None and acc not in keep:
            continue
        d = pd.read_csv(f, sep="\t", index_col=0)
        assert {"Virulent", "Temperate"} <= set(d.columns), f"unexpected columns in {f}: {list(d.columns)}"
        rows.append(dict(acc=acc, p_virulent=round(float(d["Virulent"].iloc[0]), 3),
                         p_temperate=round(float(d["Temperate"].iloc[0]), 3)))
    b = pd.DataFrame(rows)
    b["bacphlip_call"] = b.apply(lambda r: "virulent" if r.p_virulent >= 0.5 else "temperate", axis=1)
    b["low_conf"] = b[["p_virulent", "p_temperate"]].max(axis=1) < 0.8
    Path(results).mkdir(parents=True, exist_ok=True)
    out = Path(results) / "bacphlip.tsv"
    b.to_csv(out, sep="\t", index=False)
    print(b["bacphlip_call"].value_counts().to_string(), "\nlow confidence:", int(b["low_conf"].sum()))
    print("wrote", out)
    return out
