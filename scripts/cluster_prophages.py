#!/usr/bin/env python3
"""Cluster prophages (and optionally the known phages) by genome similarity with skani.

Two prophages are linked when skani ANI >= --ani and the alignment fraction of BOTH sequences
>= --af (defaults 95 / 85, the usual species-level phage criterion). Clusters are connected
components of that graph (single linkage, so a chain of near-neighbours can merge distant ends:
check the 'max pairwise' column in the cluster summary). skani is unreliable below ~80% ANI,
so no genus-level grouping is attempted here.

Writes to --out-dir:
  <label>_skani_edges.tsv      all skani pairs reported (ANI >= 80)
  <label>_clusters.tsv         one row per sequence: cluster, representative flag, taxon, level, ...
  <label>_cluster_summary.tsv  one row per cluster
and prints the cluster-size distribution, a threshold sensitivity table, clusters shared between
taxa and clusters that contain a known phage.

Usage (skani is in its own conda env, so give its path):
    python scripts/cluster_prophages.py --label Fnu_wide \
        --fna-dir results/prophages_wide --summary results/prophages_wide/Fnu_wide_annot_summary.tsv \
        --known input/phages.fa --skani /home/Kai/.conda/envs/skani/bin/skani \
        --work-dir /data1/Kai/tmp/skani_wide --out-dir results/prophages_wide
  first try:  add --limit 20  to test the skani call on 20 sequences only.
"""
import argparse
import glob
import os
import subprocess
import sys

import pandas as pd

LEVEL_RANK = {"Complete Genome": 0, "Chromosome": 1, "Scaffold": 2, "Contig": 3}


def read_fasta(path):
    name, parts = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts)
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    if name is not None:
        yield name, "".join(parts)


def run_skani(skani, files, work, threads):
    lst = os.path.join(work, "genomes.txt")
    with open(lst, "w") as fh:
        fh.write("\n".join(files) + "\n")
    out = os.path.join(work, "skani_triangle.tsv")
    cmd = [skani, "triangle", "-l", lst, "-E", "--small-genomes", "-t", str(threads), "-o", out]
    print("running:", " ".join(cmd), flush=True)
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        sys.exit(f"skani failed (exit {r.returncode}):\n{r.stderr[-2000:]}")
    return out


def read_skani(path):
    d = pd.read_csv(path, sep="\t")
    col = {c.lower(): c for c in d.columns}

    def pick(*keys):
        for k, c in col.items():
            if all(x in k for x in keys):
                return c
        sys.exit(f"skani table: no column matching {keys}; columns are {list(d.columns)}")
    rf, qf = pick("ref", "file"), pick("query", "file")
    ani = pick("ani")
    afr, afq = pick("align", "ref"), pick("align", "query")
    e = pd.DataFrame({
        "a": d[rf].map(lambda p: os.path.basename(str(p)).rsplit(".", 1)[0]),
        "b": d[qf].map(lambda p: os.path.basename(str(p)).rsplit(".", 1)[0]),
        "ani": d[ani].astype(float), "af_a": d[afr].astype(float), "af_b": d[afq].astype(float)})
    return e[e["a"] != e["b"]]


def components(nodes, links):
    parent = {n: n for n in nodes}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for a, b in links:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb
    return {n: find(n) for n in nodes}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--label", required=True)
    ap.add_argument("--fna-dir", required=True)
    ap.add_argument("--summary", required=True, help="Fnu_wide_annot_summary.tsv")
    ap.add_argument("--genome-table", default=None,
                    help="optional; BioSample is used as isolate id when a genome has no strain name")
    ap.add_argument("--known", default=None, help="FASTA of known phages to include")
    ap.add_argument("--known-min-len", type=int, default=5000)
    ap.add_argument("--skani", default="skani")
    ap.add_argument("--skani-table", default=None, help="use an existing skani sparse table, skip running skani")
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--ani", type=float, default=95.0)
    ap.add_argument("--af", type=float, default=85.0)
    ap.add_argument("--threads", type=int, default=16)
    ap.add_argument("--limit", type=int, default=0, help="only the first N sequences (trial run)")
    a = ap.parse_args()

    meta = pd.read_csv(a.summary, sep="\t").set_index("id")
    biosample = {}
    if a.genome_table:
        gtab = pd.read_csv(a.genome_table, sep="\t")
        biosample = dict(zip(gtab["accession"], gtab["biosample"]))
    files = {os.path.basename(f)[:-4]: f for f in sorted(glob.glob(os.path.join(a.fna_dir, "*_pp[0-9]*.fna")))}
    files = {k: v for k, v in files.items() if k in meta.index}
    os.makedirs(a.work_dir, exist_ok=True)
    known = {}
    if a.known:
        kd = os.path.join(a.work_dir, "known")
        os.makedirs(kd, exist_ok=True)
        for n, s in read_fasta(a.known):
            if len(s) >= a.known_min_len:
                p = os.path.join(kd, f"{n}.fna")
                with open(p, "w") as fh:
                    fh.write(f">{n}\n{s}\n")
                files[n], known[n] = p, len(s)
    ids = list(files)
    if a.limit:
        ids = ids[:a.limit]
    print(f"{len(ids)} sequences ({len(known)} known phages among all)")

    tab = a.skani_table or run_skani(a.skani, [files[i] for i in ids], a.work_dir, a.threads)
    e = read_skani(tab)
    e = e[e["a"].isin(ids) & e["b"].isin(ids)]
    e.to_csv(os.path.join(a.out_dir, f"{a.label}_skani_edges.tsv"), sep="\t", index=False)

    e["af_min"] = e[["af_a", "af_b"]].min(axis=1)
    print("\n== threshold sensitivity: number of clusters (single linkage)")
    print(f"{'ANI >=':>8s}" + "".join(f"  AF>={x:<3d}" for x in (50, 70, 85)))
    for ani in (90, 95, 98):
        row = f"{ani:>8d}"
        for af in (50, 70, 85):
            ln = e[(e["ani"] >= ani) & (e["af_min"] >= af)]
            row += f"  {len(set(components(ids, zip(ln['a'], ln['b'])).values())):>7d}"
        print(row)

    link = e[(e["ani"] >= a.ani) & (e["af_min"] >= a.af)]
    comp = components(ids, zip(link["a"], link["b"]))

    rows = []
    for i in ids:
        if i in known:
            rows.append({"id": i, "source": "known phage", "taxon": "known phage", "strain": "", "isolate": "", "accession": "", "assembly_level": "",
                         "length": known[i], "structural_core": True, "touches_contig_end": False})
        else:
            m = meta.loc[i]
            acc = m["accession"] if "accession" in m.index else i.rsplit("_pp", 1)[0]
            iso = m["strain"] if pd.notna(m["strain"]) and str(m["strain"]).strip() else biosample.get(acc, acc)
            rows.append({"id": i, "source": "prophage", "taxon": m["taxon"], "strain": m["strain"],
                         "isolate": iso, "accession": acc,
                         "assembly_level": m["assembly_level"], "length": int(m["length"]),
                         "structural_core": bool(m["structural_core"]),
                         "touches_contig_end": bool(m["touches_contig_end"])})
    c = pd.DataFrame(rows)
    c["component"] = c["id"].map(comp)
    c["_lv"] = c["assembly_level"].map(LEVEL_RANK).fillna(0)
    size = c.groupby("component")["id"].transform("size")
    order = (c.assign(size=size).drop_duplicates("component").sort_values(["size", "component"], ascending=[False, True])
             ["component"].tolist())
    cid = {comp_: f"C{k + 1:03d}" for k, comp_ in enumerate(order)}
    c["cluster"] = c["component"].map(cid)
    c = c.sort_values(["cluster", "source", "structural_core", "touches_contig_end", "_lv", "length"],
                      ascending=[True, False, False, True, True, False])
    c["is_rep"] = ~c.duplicated("cluster")
    c = c.drop(columns=["component", "_lv"])
    c.to_csv(os.path.join(a.out_dir, f"{a.label}_clusters.tsv"), sep="\t", index=False)

    pair = {}
    for _, r in e.iterrows():
        pair[(r["a"], r["b"])] = pair[(r["b"], r["a"])] = r["ani"]
    srows = []
    for cl, g in c.groupby("cluster"):
        mem = g["id"].tolist()
        anis = [pair[(x, y)] for x in mem for y in mem if x < y and (x, y) in pair]
        pr = g[g["source"] == "prophage"]
        srows.append({
            "cluster": cl, "n": len(g), "n_genomes": pr["accession"].nunique(), "n_isolates": pr["isolate"].nunique(), "representative": g["id"].iloc[0],
            "length_kb_min": round(g["length"].min() / 1e3, 1), "length_kb_max": round(g["length"].max() / 1e3, 1),
            "taxa": "; ".join(f"{k} x{v}" for k, v in pr["taxon"].value_counts().items()) or "-",
            "known_phages": "; ".join(g[g["source"] == "known phage"]["id"]) or "-",
            "min_pairwise_ani": round(min(anis), 2) if anis else "", "pairs_missing": (len(mem) * (len(mem) - 1) // 2) - len(anis)})
    s = pd.DataFrame(srows).sort_values("cluster")
    s.to_csv(os.path.join(a.out_dir, f"{a.label}_cluster_summary.tsv"), sep="\t", index=False)

    pd.set_option("display.width", 220, "display.max_colwidth", 70, "display.max_rows", 60)
    print(f"\n== clusters at ANI >= {a.ani:g} and AF >= {a.af:g}: {len(s)} clusters from {len(c)} sequences")
    print("size distribution:", s["n"].value_counts().sort_index().to_dict())
    print(f"singletons: {(s['n'] == 1).sum()}")
    multi = s[s["taxa"].str.count(";") >= 1]
    print(f"clusters spanning more than one taxon: {len(multi)}")
    print("\n== 15 largest clusters")
    print(s.sort_values("n", ascending=False).head(15)[["cluster", "n", "n_genomes", "n_isolates", "length_kb_min", "length_kb_max",
                                                       "min_pairwise_ani", "taxa"]].to_string(index=False))
    kn = s[s["known_phages"] != "-"]
    print(f"\n== clusters containing a known phage: {len(kn)}")
    print(kn[["cluster", "n", "known_phages", "taxa"]].to_string(index=False))
    print("\nwritten to", a.out_dir)


if __name__ == "__main__":
    main()
