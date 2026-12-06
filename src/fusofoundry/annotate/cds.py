"""Shared reading/classification of Phold CDS annotations (used by summaries and plots)."""
import os
import re

import pandas as pd

GROUPS = [  # (label, PHROG categories)
    ("Virion structure & packaging", ("head and packaging", "tail", "connector")),
    ("Replication, regulation, lysis, integration",
     ("dna, rna and nucleotide metabolism", "integration and excision", "lysis",
      "transcription regulation")),
    ("Host takeover / auxiliary", ("moron, auxiliary metabolic gene and host takeover",)),
    ("Other / unknown function", ()),
]

KEY = [  # (regex on product text, short label)
    (r"integrase", "integrase"),
    (r"uvsx|recombinase", "recombinase"),
    (r"terminase.*large|large terminase", "terL"),
    (r"terminase.*small|small terminase", "terS"),
    (r"portal", "portal"),
    (r"major head|major capsid|capsid", "capsid"),
    (r"baseplate", "baseplate"),
    (r"tape measure", "tape measure"),
    (r"tail fib|tail spike|receptor.binding", "tail fibre"),
    (r"holin", "holin"),
    (r"endolysin|lysozyme|\blysin\b|amidase", "lysin"),
    (r"repressor|\bcI\b", "repressor"),
    (r"lexa", "LexA"),
    (r"transposase", "transposase"),
    (r"adp-ribos", "ADPRT"),
    (r"yop", "YopX"),
    (r"methyltransferase|methylase", "MTase"),
]


def group_of(function):
    """Index into GROUPS for a PHROG function category."""
    f = (function or "").strip().lower()
    for i, (_, cats) in enumerate(GROUPS[:-1]):
        if f in cats:
            return i
    return len(GROUPS) - 1


def short_label(product):
    p = (product or "").lower()
    for rx, lab in KEY:
        if re.search(rx, p):
            return lab
    return ""


def read_cds(phold_dir, pid):
    """CDS table of one sequence from <phold_dir>/<pid>/phold.gbk; returns (DataFrame, length)."""
    from Bio import SeqIO
    gb = os.path.join(phold_dir, pid, "phold.gbk")
    if not os.path.exists(gb):
        raise FileNotFoundError(gb)
    rec = next(SeqIO.parse(gb, "genbank"))
    rows = []
    for f in rec.features:
        if f.type != "CDS":
            continue
        q = f.qualifiers
        rows.append({
            "id": pid, "locus": q.get("locus_tag", [""])[0],
            "start": int(f.location.start) + 1, "end": int(f.location.end),
            "strand": int(f.location.strand or 1),
            "function": q.get("function", [""])[0], "product": q.get("product", [""])[0],
            "phrog": q.get("phrog", [""])[0],
        })
    df = pd.DataFrame(rows)
    tsv = os.path.join(phold_dir, pid, "phold_per_cds_predictions.tsv")
    if os.path.exists(tsv) and len(df) and (df["function"] == "").all():
        t = pd.read_csv(tsv, sep="\t")
        if {"cds_id", "function", "product"} <= set(t.columns):
            m = t.set_index("cds_id")
            df["function"] = df["locus"].map(m["function"]).fillna("")
            df["product"] = df["locus"].map(m["product"]).fillna(df["product"])
    return df, len(rec.seq)
