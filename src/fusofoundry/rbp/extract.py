#!/usr/bin/env python3
"""Tiered receptor-binding-protein (RBP) candidates from Phold output.

Tier A : annotation names a tail fibre / tail spike / RBP / adhesin / depolymerase-like protein.
Tier A2: tail-collar fibre (kept apart: may not bind the receptor).
Tier B : PHROG category 'tail', generic name (e.g. tail protein, minor tail protein).
Tier C : unknown-function CDS within --window genes of a Tier A/A2 CDS (position-based guess).
Tier S : baseplate structural proteins (spike/hub/wedge); listed in the TSV, not written to the FASTA.

Sequences come from phold.gbk, the table from phold_per_cds_predictions.tsv, both under <phold-dir>/<id>/.
Sequences without a Phold table (e.g. no Foldseek hit) are skipped and counted.

Usage:
  fuso rbp extract --scope nucleatum              # prophages of a scope (global annotation, filtered by id)
  fuso rbp extract                                # known phages (work/known/annotation/phold)
  fuso rbp extract --phold-dir D --out-prefix P   # anything else
Outputs: <prefix>.tsv and <prefix>.faa
"""
import argparse
import glob
import os
import re

import pandas as pd
from Bio import SeqIO

A_RE = re.compile(r"tail ?fib(?:er|re)|tail ?spike|tailspike|receptor[- ]binding|\bRBP\b|host specificity|adhesin|"
                  r"depolymerase|lectin|sialidase|pectate lyase|hyaluronidase|\bfib(?:er|re)\b", re.I)
COLLAR_RE = re.compile(r"collar", re.I)
BASEPLATE_RE = re.compile(r"baseplate|base plate", re.I)
STRUCT_RE = re.compile(r"major tail|tail tube|sheath|tape ?measure|tail length|terminator|tail completion|"
                       r"assembly chaperone|tail assembly", re.I)


def main(argv=None):
    ap = argparse.ArgumentParser(prog="fuso rbp extract")
    ap.add_argument("--scope", help="restrict to the prophages of results/scopes/<scope>/prophages.tsv")
    ap.add_argument("--phold-dir")
    ap.add_argument("--ids", help="TSV with an `id` column; only these sequences are used")
    ap.add_argument("--out-prefix")
    ap.add_argument("--window", type=int, default=3, help="genes on each side of a Tier A CDS for Tier C")
    ap.add_argument("--min-conf", choices=["any", "medium", "high"], default="any",
                    help="keep Tier A/A2/B only at this Phold confidence or better (Tier C is unaffected)")
    from fusofoundry.paths import pipeline_config
    cfg = pipeline_config().get("rbp", {}).get("extract", {})
    ap.add_argument("--min-aa", type=int, default=cfg.get("min_aa", 0),
                    help="minimum protein length for Tier C (default: config/pipeline.yaml)")
    ap.add_argument("--anchor-baseplate", action=argparse.BooleanOptionalAction,
                    default=bool(cfg.get("anchor_baseplate", False)),
                    help="also anchor Tier C on baseplate genes (for genomes with no Tier A)")
    a = ap.parse_args(argv)
    if a.scope:
        a.phold_dir = a.phold_dir or "work/global/annotation/prophages/phold"
        a.ids = a.ids or f"results/scopes/{a.scope}/prophages.tsv"
        a.out_prefix = a.out_prefix or f"results/scopes/{a.scope}/rbp/rbp_candidates"
    else:
        a.phold_dir = a.phold_dir or "work/known/annotation/phold"
        a.out_prefix = a.out_prefix or "results/known/rbp_candidates"
    keep = set(pd.read_csv(a.ids, sep="\t")["id"].astype(str)) if a.ids else None

    rows, seqs, n_struct, skipped = [], {}, 0, []
    for tsv in sorted(glob.glob(os.path.join(a.phold_dir, "*", "phold_per_cds_predictions.tsv"))):
        gid = os.path.basename(os.path.dirname(tsv))
        if keep is not None and gid not in keep:
            continue
        d = pd.read_csv(tsv, sep="\t").sort_values("start").reset_index(drop=True)
        gbk = os.path.join(os.path.dirname(tsv), "phold.gbk")
        if os.path.exists(gbk):
            for rec in SeqIO.parse(gbk, "genbank"):
                for f in rec.features:
                    if f.type == "CDS" and "locus_tag" in f.qualifiers and "translation" in f.qualifiers:
                        seqs[f.qualifiers["locus_tag"][0]] = f.qualifiers["translation"][0]
        prod = d["product"].fillna("").astype(str)
        func = d["function"].fillna("").astype(str)
        is_A2 = prod.str.contains(COLLAR_RE)
        is_A = prod.str.contains(A_RE) & ~is_A2
        is_S = prod.str.contains(BASEPLATE_RE) & ~is_A & ~is_A2
        is_struct = prod.str.contains(STRUCT_RE) & ~is_A & ~is_A2 & ~is_S
        is_B = (func == "tail") & ~is_A & ~is_A2 & ~is_S & ~is_struct
        n_struct += int(((func == "tail") & is_struct).sum())
        is_unk = (func == "unknown function") | prod.str.lower().str.contains("hypothetical")
        rank = {"any": 0, "medium": 1, "high": 2}
        conf_ok = d["annotation_confidence"].map({"none": 0, "low": 0, "medium": 1, "high": 2}).fillna(0) >= rank[a.min_conf]
        anchors = ((is_A | is_A2) & conf_ok) | (is_S if a.anchor_baseplate else False)   # --min-conf also applies to the anchors
        a_idx = list(d.index[anchors])
        tier, near = {}, {}
        for i in d.index:
            if is_A[i] and conf_ok[i]:
                tier[i] = "A"
            elif is_A2[i] and conf_ok[i]:
                tier[i] = "A2"
            elif is_S[i]:
                tier[i] = "S"
            elif is_B[i] and conf_ok[i]:
                tier[i] = "B"
            elif is_unk[i] and a_idx:
                j = min(a_idx, key=lambda k: abs(k - i))
                L = len(seqs.get(d.loc[i, "cds_id"], "")) or (int(d.loc[i, "end"]) - int(d.loc[i, "start"]) + 1) // 3
                if abs(j - i) <= a.window and L >= a.min_aa:
                    tier[i], near[i] = "C", f"{d.loc[j, 'cds_id']} (d={i - j:+d})"
        for i, t in tier.items():
            r = d.loc[i]
            s = seqs.get(r["cds_id"], "")
            rows.append(dict(genome=gid, cds_id=r["cds_id"], tier=t, start=r["start"], end=r["end"], strand=r["strand"],
                             aa_len=len(s) if s else (int(r["end"]) - int(r["start"]) + 1) // 3,
                             product=r["product"], phrog_category=r["function"], method=r["annotation_method"],
                             confidence=r["annotation_confidence"], bitscore=r["bitscore"], fident=r["fident"],
                             prostt5_conf=r.get("prostt5_confidence"), tophit=r["tophit_protein"],
                             near_tierA=near.get(i, ""), has_seq=bool(s)))
    if keep is not None:
        skipped = sorted(k for k in keep if not os.path.exists(os.path.join(a.phold_dir, k, "phold_per_cds_predictions.tsv")))

    out = pd.DataFrame(rows)
    if out.empty:
        raise SystemExit(f"no RBP candidates found under {a.phold_dir}")
    os.makedirs(os.path.dirname(a.out_prefix) or ".", exist_ok=True)
    out.sort_values(["genome", "start"]).to_csv(a.out_prefix + ".tsv", sep="\t", index=False)
    with open(a.out_prefix + ".faa", "w") as fh:
        for _, r in out.iterrows():
            if r["cds_id"] in seqs and r["tier"] != "S":
                fh.write(f'>{r["genome"]}|{r["cds_id"]}|tier{r["tier"]}|{str(r["product"]).replace(" ", "_")}\n{seqs[r["cds_id"]]}\n')
    print(out.groupby(["tier"]).size().to_string())
    print("\nper genome:")
    print(out.pivot_table(index="genome", columns="tier", values="cds_id", aggfunc="count", fill_value=0).to_string())
    print(f"\ntail-category structural proteins left out of Tier B: {n_struct}")
    print(f"candidates without a sequence: {(~out['has_seq']).sum()}")
    if skipped:
        print(f"sequences without a Phold table (not searched): {len(skipped)}")
    print("wrote", a.out_prefix + ".tsv", "and", a.out_prefix + ".faa")


if __name__ == "__main__":
    main()
