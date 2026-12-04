"""Refine a scope: split geNomad prophage calls that contain two terL/portal/capsid sets.

Needs the annotation summary step (<scope>/cds.tsv) of the parent scope. The result is a complete
new scope (<parent>_split by default) in which each split call is replaced by two halves
<id>a and <id>b, so every later stage (annotate, cluster, plots) just takes --scope <new scope>.

Cut point: midpoint between the last structural gene of unit 1 and the first structural gene of
unit 2, then snapped to the largest intergenic gap within +/- WINDOW bp. Boundaries are
approximate (a few kb). Halves inherit virus_score, n_hallmarks, marker_enrichment, taxonomy and
touches_contig_end from the parent (column split_from); GC is recomputed. Coordinates assume the
prophage FASTA is in genome-forward orientation, 1-based inclusive.
"""
import json
import os
import sys
from pathlib import Path

import pandas as pd

from ..io import read_fasta, wrap

STRUCT = "terminase large|portal protein|major head"
WINDOW = 5000


def _seq(path):
    return next(iter(read_fasta(path).values()))


def detect(scope_dir, min_terl=2):
    """Prophages whose annotation contains >= min_terl large-terminase genes (candidates to split)."""
    scope_dir = Path(scope_dir)
    c = pd.read_csv(scope_dir / "cds.tsv", sep="\t")
    p = pd.read_csv(scope_dir / "prophages.tsv", sep="\t").set_index("id")
    prod = c["product"].fillna("")
    c = c.assign(terL=prod.str.contains("terminase large", case=False),
                 portal=prod.str.contains("portal protein", case=False),
                 capsid=prod.str.contains("major head|major capsid", case=False))
    t = c.groupby("id")[["terL", "portal", "capsid"]].sum().astype(int)
    t = t[t["terL"] >= min_terl].join(p[["length", "accession"]])
    return t.sort_values("length", ascending=False)


def refine(scope, ids, out_scope=None, root="results/scopes", manual_cuts=None):
    root = Path(root)
    manual_cuts = manual_cuts or {}
    bad = [i for i in manual_cuts if i not in ids]
    if bad:
        sys.exit(f"ERROR: --cut given for ids not in --ids: {bad}")
    src = root / scope
    out_scope = out_scope or f"{scope}_split"
    dst = root / out_scope
    if dst.exists():
        sys.exit(f"ERROR: {dst} exists; remove it or choose --out-scope")
    cds = pd.read_csv(src / "cds.tsv", sep="\t")
    p = pd.read_csv(src / "prophages.tsv", sep="\t")
    missing = [i for i in ids if i not in set(p["id"])]
    if missing:
        sys.exit(f"ERROR: not in {scope}: {missing}")

    cuts, methods = {}, {}
    for pid in ids:
        d = cds[cds["id"] == pid].sort_values("start").reset_index(drop=True)
        seq = _seq(src / "prophages" / f"{pid}.fna")
        terl = d[d["product"].str.contains("terminase large", case=False, na=False)]
        if len(terl) != 2:
            print(f"{pid}: {len(terl)} terL, skipped", file=sys.stderr)
            continue
        mids = ((terl.start + terl.end) / 2).tolist()
        st = d[d["product"].str.contains(STRUCT, case=False, na=False)].copy()
        st["unit"] = [0 if abs((s + e) / 2 - mids[0]) <= abs((s + e) / 2 - mids[1]) else 1
                      for s, e in zip(st.start, st.end)]
        end1 = st[st.unit == 0].end.max()
        start2 = st[st.unit == 1].start.min()
        mid = (end1 + start2) // 2
        best, best_gap = mid, -1
        for i in range(len(d) - 1):
            g0, g1 = d.end[i], d.start[i + 1]
            gm = (g0 + g1) // 2
            if abs(gm - mid) <= WINDOW and end1 < gm < start2 and g1 - g0 > best_gap:
                best, best_gap = gm, g1 - g0
        cut = int(best)
        method = "auto"
        strands = {u: int(st[st.unit == u]["strand"].mode().iloc[0]) for u in (0, 1)} if "strand" in st else {}
        if pid in manual_cuts:
            cut, method = int(manual_cuts[pid]), "manual"
            if not end1 < cut < start2:
                sys.exit(f"ERROR: {pid}: --cut {cut} is not between the two structural units "
                         f"({int(end1)}..{int(start2)})")
        elif len(set(strands.values())) == 2:
            print(f"WARNING {pid}: the two units lie on opposite strands ({strands[0]:+d} / {strands[1]:+d}); "
                  f"the midpoint/gap rule may be off by kb. Look for the strand switch between "
                  f"{int(end1)} and {int(start2)} and use --cut {pid}=<position>.", file=sys.stderr)
        cuts[pid] = dict(id=pid, length=len(seq), cut=cut, len_a=cut, len_b=len(seq) - cut,
                         end_unit1=int(end1), start_unit2=int(start2),
                         gap_at_cut=int(best_gap) if method == "auto" else -1)
        methods[pid] = method
        print(f"{pid}: cut {cut} (a={cut}, b={len(seq) - cut}), gap {best_gap if method == 'auto' else '-'}, {method}")
    if not cuts:
        sys.exit("ERROR: nothing was split")

    (dst / "prophages").mkdir(parents=True)
    rows, fa = [], []
    for _, r in p.iterrows():
        pid = r["id"]
        srcfa = src / "prophages" / f"{pid}.fna"
        if pid not in cuts:
            r = r.copy()
            r["split_from"] = ""
            seq = _seq(srcfa)
            link = dst / "prophages" / f"{pid}.fna"
            os.symlink(os.path.relpath(srcfa.resolve(), link.parent.resolve()), link)
            parts = [(r, pid, seq)]
        else:
            seq = _seq(srcfa)
            c = cuts[pid]["cut"]
            parts = []
            for tag, s, e, sq in (("a", r["start"], r["start"] + c - 1, seq[:c]),
                                  ("b", r["start"] + c, r["end"], seq[c:])):
                q = r.copy()
                q["id"] = pid + tag
                q["start"], q["end"], q["length"] = s, e, e - s + 1
                q["split_from"] = pid
                (dst / "prophages" / f"{pid}{tag}.fna").write_text(f">{pid}{tag}\n{wrap(sq)}\n")
                parts.append((q, pid + tag, sq))
        for q, qid, sq in parts:
            if len(sq) != int(q["length"]):
                print(f"WARN {qid}: fasta {len(sq)} != table {q['length']}", file=sys.stderr)
            u = sq.upper()
            q["gc"] = round((u.count("G") + u.count("C")) / max(len(sq), 1), 4)
            fa.append(f">{qid}\n{wrap(sq)}\n")
            rows.append(q)

    t = pd.DataFrame(rows)
    t.to_csv(dst / "prophages.tsv", sep="\t", index=False)
    (dst / "prophages.fna").write_text("".join(fa))
    pd.DataFrame(list(cuts.values())).to_csv(dst / "split_table.tsv", sep="\t", index=False)
    (dst / "refine.json").write_text(json.dumps(
        {"parent_scope": scope, "split_ids": list(cuts), "cuts": cuts, "cut_method": methods,
         "window_bp": WINDOW}, indent=2))
    print(f"{len(p)} -> {len(t)} prophages; split {len(cuts)}; wrote {dst}")
    print(f"next: fuso annotate submit --fasta-dir {dst}/prophages   (only the new halves need annotating)")
