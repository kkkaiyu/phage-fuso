"""One table for the known phages, and the README candidate table built from it.

Merges, per accession in data/phages/accessions.txt:
  NCBI Virus metadata (completeness, release date, length), taxMyPhage, BACPHLIP,
  IMG/VR class (fuso known imgvr-classify) and the share of CDS without a function after Phold.

Output  results/known/known_phages.tsv   (everything, one row per phage)
        README.md between <!-- TABLE:START --> and <!-- TABLE:END -->   (only with --readme)

Names are curated by hand: config/phage_names.tsv, then data/phages/names.tsv (later file wins);
text in parentheses is dropped. Blank when none is recorded.
Partial genomes are never given a taxonomy or a lifestyle call (BACPHLIP is unreliable on fragments).
"""
import os
import re
import sys
from pathlib import Path

import pandas as pd

from fusofoundry.annotate.cds import read_cds
from fusofoundry.known import common

EVO2_RELEASE = pd.Timestamp("2025-02-19")
META_COLS = ["acc", "completeness", "host", "mlen", "release", "name_ncbi"]


def read_names(files):
    names = {}
    for f in files:
        if os.path.exists(f):
            for line in open(f):
                if line.strip():
                    acc, title = line.rstrip("\n").split("\t")[:2]
                    names[acc] = title.split(" (")[0]
    return names


def pct_unknown(phold_dir, acc):
    try:
        c, _ = read_cds(phold_dir, acc)
    except FileNotFoundError:
        return float("nan")
    return round(100 * (c["function"] == "unknown function").mean(), 1) if len(c) else float("nan")


def build(phages_dir, meta, bacphlip, taxmyphage, imgvr, phold_dir, names_files):
    accs = common.accessions(phages_dir)
    m = pd.read_csv(meta, sep="\t", header=0, names=META_COLS).drop_duplicates("acc")
    d = pd.DataFrame({"acc": accs}).merge(m[["acc", "completeness", "mlen", "release"]], on="acc", how="left")
    d["release"] = d["release"].str[:10]
    d = d.rename(columns={"mlen": "length"})
    b = pd.read_csv(bacphlip, sep="\t")
    t = pd.read_csv(taxmyphage, sep="\t").rename(columns={"Genome": "acc", "Genus": "genus", "Species": "species",
                                                         "Message": "taxmyphage_message"})
    i = pd.read_csv(imgvr).rename(columns={"class": "imgvr_class", "cov_best": "imgvr_cov_best",
                                           "pid": "imgvr_pid", "cov_any": "imgvr_cov_any"})
    d = (d.merge(b, on="acc", how="left")
          .merge(t[["acc", "genus", "species", "taxmyphage_message"]], on="acc", how="left")
          .merge(i[["acc", "imgvr_class", "imgvr_cov_best", "imgvr_pid", "imgvr_cov_any"]], on="acc", how="left"))
    d["pct_unknown_function"] = [pct_unknown(phold_dir, a) for a in d["acc"]]

    def tax(r):
        if r["completeness"] != "COMPLETE":
            return "not run (partial)"
        if r["genus"] == "Latrobevirus":
            return "Latrobevirus" + (" (sp. FNU1)" if "FNU1" in str(r["species"]) else " (new species)")
        if "No hits" in str(r["taxmyphage_message"]):
            return "no ICTV relative"
        return "new genus (distant ICTV hit)"

    def life(r):
        if r["completeness"] != "COMPLETE":
            return "not called (partial)"
        p = r["p_virulent"] if r["bacphlip_call"] == "virulent" else r["p_temperate"]
        return f'{r["bacphlip_call"]} ({p:.2f})'

    d["taxonomy"] = d.apply(tax, axis=1)
    d["lifestyle"] = d.apply(life, axis=1)
    nm = read_names(names_files)
    d["name"] = d["acc"].map(nm).fillna("")
    d["after_evo2"] = pd.to_datetime(d["release"], errors="coerce") > EVO2_RELEASE
    d["_order"] = d["completeness"].map({"COMPLETE": 0, "PARTIAL": 1})
    d = d.sort_values(["_order", "bacphlip_call", "length"], ascending=[True, True, False]).reset_index(drop=True)
    return d.drop(columns="_order")


def readme_block(d):
    hdr = ("| # | Accession | Name | Length (kb) | Taxonomy (taxMyPhage) | Lifestyle (BACPHLIP) | "
           "Overlap with Evo 2 training data (IMG/VR) | Released | Unknown function after Phold |\n"
           "|---|---|---|---:|---|---|---|---|---:|\n")
    rows = []
    for i, r in d.iterrows():
        rel = r["release"] if isinstance(r["release"], str) else "n/a"
        if isinstance(r["release"], str):
            rel = pd.to_datetime(r["release"]).strftime("%Y-%m-%d") + (" †" if r["after_evo2"] else "")
        unk = f'{r["pct_unknown_function"]:.0f}%' if pd.notna(r["pct_unknown_function"]) else "n/a"
        rows.append(f'| {i+1} | {r["acc"]} | {r["name"]} | {r["length"]/1000:.1f} | {r["taxonomy"]} | '
                    f'{r["lifestyle"]} | {r["imgvr_class"]} | {rel} | {unk} |')
    comp = d[d["completeness"] == "COMPLETE"]
    summary = (f'**{len(d)} candidates**: {len(comp)} complete, {len(d)-len(comp)} partial. '
               f'Among the complete genomes, BACPHLIP predicts {int((comp["bacphlip_call"]=="virulent").sum())} virulent '
               f'and {int((comp["bacphlip_call"]=="temperate").sum())} temperate. '
               f'IMG/VR overlap: {int((d["imgvr_class"]=="seen").sum())} seen, {int((d["imgvr_class"]=="related").sum())} related, '
               f'{int((d["imgvr_class"]=="unseen").sum())} unseen, {int((d["imgvr_class"]=="partial").sum())} partial (not classified).')
    foot = ("\n\n† Released after Evo 2 (19 Feb 2025), but still `related` to older genomes in IMG/VR, so later release "
            "does not mean a new sequence family. Names come from `config/phage_names.tsv` and `data/phages/names.tsv` "
            "and are blank where none is recorded.")
    return summary + "\n\n" + hdr + "\n".join(rows) + foot


def write_readme(block, readme):
    s = open(readme).read()
    new, n = re.subn(r"(<!-- TABLE:START -->).*?(<!-- TABLE:END -->)",
                     lambda m: m.group(1) + "\n" + block + "\n" + m.group(2), s, flags=re.S)
    if n != 1:
        sys.exit(f"ERROR: TABLE markers not found exactly once in {readme}")
    open(readme, "w").write(new)
