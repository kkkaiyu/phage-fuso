"""Cluster prophages (and optionally the known phages) by genome similarity with skani.

Two sequences are linked when skani ANI >= `ani` and the alignment fraction of BOTH >= `af`
(defaults 95 / 85, the usual species-level phage criterion). Clusters are connected components of
that graph (single linkage, so a chain of near-neighbours can merge distant ends: check the
'min_pairwise_ani' column in the cluster summary). skani is unreliable below ~80% ANI, so no
genus-level grouping is attempted.

Writes to out_dir:
  skani_edges.tsv      all skani pairs reported (ANI >= 80)
  clusters.tsv         one row per sequence: cluster, representative flag, taxon, level, ...
  cluster_summary.tsv  one row per cluster
and prints the cluster-size distribution, a threshold sensitivity table, clusters shared between
taxa and clusters that contain a known phage.
"""
import glob
import os
import shutil
import subprocess
import sys

import pandas as pd

from ..io import read_fasta

LEVEL_RANK = {"Complete Genome": 0, "Chromosome": 1, "Scaffold": 2, "Contig": 3}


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


def cluster(fna_dir, summary, work_dir, out_dir, genome_table=None, known_fa=None,
            known_min_len=5000, skani="skani", skani_table=None, ani=95.0, af=85.0,
            threads=16, limit=0):
    meta = pd.read_csv(summary, sep="\t").set_index("id")
    biosample = {}
    if genome_table:
        gtab = pd.read_csv(genome_table, sep="\t")
        biosample = dict(zip(gtab["accession"], gtab["biosample"]))
    files = {os.path.basename(f)[:-4]: f for f in sorted(glob.glob(os.path.join(fna_dir, "*_pp[0-9]*.fna")))}
    files = {k: v for k, v in files.items() if k in meta.index}
    os.makedirs(work_dir, exist_ok=True)
    known = {}
    if known_fa:
        kd = os.path.join(work_dir, "known")
        os.makedirs(kd, exist_ok=True)
        for n, s in read_fasta(known_fa).items():
            if len(s) >= known_min_len:
                p = os.path.join(kd, f"{n}.fna")
                with open(p, "w") as fh:
                    fh.write(f">{n}\n{s}\n")
                files[n], known[n] = p, len(s)
    ids = list(files)
    if limit:
        ids = ids[:limit]
    print(f"{len(ids)} sequences ({len(known)} known phages among all)")

    if not skani_table and shutil.which(skani) is None and not os.path.exists(skani):
        sys.exit(f"ERROR: skani not found ({skani}); activate the env that has it or pass --skani")
    tab = skani_table or run_skani(skani, [files[i] for i in ids], work_dir, threads)
    os.makedirs(out_dir, exist_ok=True)
    e = read_skani(tab)
    e = e[e["a"].isin(ids) & e["b"].isin(ids)]
    e.sort_values(["a", "b"], kind="mergesort").to_csv(os.path.join(out_dir, "skani_edges.tsv"), sep="\t", index=False)

    e["af_min"] = e[["af_a", "af_b"]].min(axis=1)
    print("\n== threshold sensitivity: number of clusters (single linkage)")
    print(f"{'ANI >=':>8s}" + "".join(f"  AF>={x:<3d}" for x in (50, 70, 85)))
    for t_ani in (90, 95, 98):
        row = f"{t_ani:>8d}"
        for t_af in (50, 70, 85):
            ln = e[(e["ani"] >= t_ani) & (e["af_min"] >= t_af)]
            row += f"  {len(set(components(ids, zip(ln['a'], ln['b'])).values())):>7d}"
        print(row)

    link = e[(e["ani"] >= ani) & (e["af_min"] >= af)]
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
    c.to_csv(os.path.join(out_dir, "clusters.tsv"), sep="\t", index=False)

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
    s.to_csv(os.path.join(out_dir, "cluster_summary.tsv"), sep="\t", index=False)

    pd.set_option("display.width", 220, "display.max_colwidth", 70, "display.max_rows", 60)
    print(f"\n== clusters at ANI >= {ani:g} and AF >= {af:g}: {len(s)} clusters from {len(c)} sequences")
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
    print("\nwritten to", out_dir)
