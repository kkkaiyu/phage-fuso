import pandas as pd

cols = ["q","qlen","qs","qe","strand","t","tlen","ts","te","nm","al","mq"]
rows = [l.rstrip("\n").split("\t")[:12] for l in open("out/imgvr_hits.paf")]
h = pd.DataFrame(rows, columns=cols)
for c in ["qlen","qs","qe","tlen","ts","te","nm","al","mq"]:
    h[c] = h[c].astype(int)
h = h[h.al >= 500]

def union_len(iv):
    iv = sorted(iv); tot = 0; cs, ce = None, None
    for s, e in iv:
        if cs is None: cs, ce = s, e
        elif s <= ce: ce = max(ce, e)
        else: tot += ce - cs; cs, ce = s, e
    if cs is not None: tot += ce - cs
    return tot

ql = pd.read_csv("out/query_lengths.tsv", sep="\t", header=None, names=["acc","len"])
meta = pd.read_csv("out/meta_all.tsv", sep="\t", header=0,
                   names=["acc","completeness","host","mlen","release","name"])
meta["release"] = meta["release"].str[:10]

out = []
for acc, L in zip(ql.acc, ql.len):
    sub = h[h.t == acc]
    cov_any = union_len(list(zip(sub.ts, sub.te))) / L if len(sub) else 0.0
    best = dict(cov=0.0, pid=0.0, contig="", qlen=0)
    for q, g in sub.groupby("q"):
        cov = union_len(list(zip(g.ts, g.te))) / L
        if cov > best["cov"]:
            best = dict(cov=cov, pid=100 * g.nm.sum() / g.al.sum(),
                        contig=q, qlen=int(g.qlen.iloc[0]))
    out.append(dict(acc=acc, tlen=L, n_contigs=sub.q.nunique(),
                    cov_best=round(best["cov"], 3), pid=round(best["pid"], 1),
                    cov_any=round(cov_any, 3), best_contig=best["contig"],
                    best_contig_len=best["qlen"]))
r = pd.DataFrame(out).merge(meta[["acc","completeness","release","name"]], on="acc", how="left")

def cls(x):
    if x.completeness != "COMPLETE": return "partial"
    if x.cov_best >= 0.8 and x.pid >= 95: return "seen"
    if x.cov_any >= 0.3: return "related"
    return "unseen"

r["class"] = r.apply(cls, axis=1)
r["post_evo2"] = r.release > "2025-02-19"
r = r.sort_values(["class", "release"])
r.to_csv("out/result.csv", index=False)
print(r[["acc","tlen","release","post_evo2","cov_best","pid","cov_any","n_contigs","class","name"]]
      .to_string(index=False))
print(r["class"].value_counts())
