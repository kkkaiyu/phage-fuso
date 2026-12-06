"""IMG/VR check of the known phages: were they already represented in a large public phage collection?

Input is a PAF of IMG/VR contigs (query, column 1) aligned onto the known phages (target,
column 6). Classification per known phage (unchanged from the original classify_paf.py):

  partial  NCBI completeness is not COMPLETE (cannot be judged)
  seen     one IMG/VR contig covers >= 80 % of the phage at >= 95 % identity
  related  all alignments together cover >= 30 % of the phage
  unseen   otherwise
post_evo2 = NCBI release date later than 2025-02-19 (Evo 2 preprint), i.e. cannot be in its training data.

Alignments shorter than 500 bp are ignored. "pid" = 100 * matching residues / alignment length,
summed over the alignments of the best contig (so it is a block-level identity, not an ANI).
"""
import pandas as pd

PAF_COLS = ["q", "qlen", "qs", "qe", "strand", "t", "tlen", "ts", "te", "nm", "al", "mq"]
MIN_ALN = 500
SEEN_COV, SEEN_PID, RELATED_COV = 0.8, 95, 0.3
EVO2_DATE = "2025-02-19"


def union_len(iv):
    iv = sorted(iv)
    tot = 0
    cs, ce = None, None
    for s, e in iv:
        if cs is None:
            cs, ce = s, e
        elif s <= ce:
            ce = max(ce, e)
        else:
            tot += ce - cs
            cs, ce = s, e
    if cs is not None:
        tot += ce - cs
    return tot


def classify(paf, query_lengths, meta, out, quiet=False):
    rows = [l.rstrip("\n").split("\t")[:12] for l in open(paf)]
    h = pd.DataFrame(rows, columns=PAF_COLS)
    for c in ["qlen", "qs", "qe", "tlen", "ts", "te", "nm", "al", "mq"]:
        h[c] = h[c].astype(int)
    h = h[h.al >= MIN_ALN]

    ql = pd.read_csv(query_lengths, sep="\t", header=None, names=["acc", "len"])
    # positional on purpose: the manual NCBI Virus download has different header names
    m = pd.read_csv(meta, sep="\t", header=0,
                    names=["acc", "completeness", "host", "mlen", "release", "name"])
    m["release"] = m["release"].str[:10]

    res = []
    for acc, L in zip(ql.acc, ql.len):
        sub = h[h.t == acc]
        cov_any = union_len(list(zip(sub.ts, sub.te))) / L if len(sub) else 0.0
        best = dict(cov=0.0, pid=0.0, contig="", qlen=0)
        for q, g in sub.groupby("q"):
            cov = union_len(list(zip(g.ts, g.te))) / L
            if cov > best["cov"]:
                best = dict(cov=cov, pid=100 * g.nm.sum() / g.al.sum(),
                            contig=q, qlen=int(g.qlen.iloc[0]))
        res.append(dict(acc=acc, tlen=L, n_contigs=sub.q.nunique(),
                        cov_best=round(best["cov"], 3), pid=round(best["pid"], 1),
                        cov_any=round(cov_any, 3), best_contig=best["contig"],
                        best_contig_len=best["qlen"]))
    r = pd.DataFrame(res).merge(m[["acc", "completeness", "release", "name"]], on="acc", how="left")

    def cls(x):
        if x.completeness != "COMPLETE":
            return "partial"
        if x.cov_best >= SEEN_COV and x.pid >= SEEN_PID:
            return "seen"
        if x.cov_any >= RELATED_COV:
            return "related"
        return "unseen"

    r["class"] = r.apply(cls, axis=1)
    r["post_evo2"] = r.release > EVO2_DATE
    r = r.sort_values(["class", "release"])
    r.to_csv(out, index=False)
    if not quiet:
        print(r[["acc", "tlen", "release", "post_evo2", "cov_best", "pid", "cov_any",
                 "n_contigs", "class", "name"]].to_string(index=False))
        print(r["class"].value_counts())
    return r
