#!/usr/bin/env python3
"""Build the candidate table and write it into README.md between the TABLE markers.
Inputs: results/bacphlip_summary.csv, results/taxmyphage_summary.csv. Outputs: results/candidates.csv, README.md (in place)."""
import re
import pandas as pd

EVO2_RELEASE = pd.Timestamp("2025-02-19")
# Names taken from the original publications; left out when not verified.
NAMES = {
    "MK554696.1": "Fnu1 (FNU1)", "KR131710.1": "Funu1", "MZ503612.1": "FNU_1P", "OQ808964.1": "vB_FnuS_FNU4",
    "ON464759.1": "JD-Fnp1", "ON464760.1": "JD-Fnp2", "ON464761.1": "JD-Fnp3", "ON464764.1": "JD-Fnp4", "ON464762.1": "JD-Fnp5",
    "OR492271.1": "phiFN37", "OR492272.1": "phiRTG5", "OR492273.1": "phiBB", "OR492274.1": "phiPaco",
    "OR492275.1": "phiHugo", "OR492276.1": "phiKSUM",
}
import os
if os.path.exists("input/plot_titles.tsv"):   # names curated by the author; override the built-in list
    for line in open("input/plot_titles.tsv"):
        acc, title = line.rstrip("\n").split("\t")[:2]
        NAMES[acc] = title.split(" (")[0]
b = pd.read_csv("results/bacphlip_summary.csv")
t = pd.read_csv("results/taxmyphage_summary.csv").rename(columns={"Genome": "acc"})
if "HQ014662.1" not in set(b["acc"]):   # fragment excluded from Phold, so absent from the summaries
    b = pd.concat([b, pd.DataFrame([dict(acc="HQ014662.1", length=389, completeness="PARTIAL", imgvr_class="partial")])], ignore_index=True)
d = b.merge(t[["acc", "Genus", "Species", "Message"]], on="acc", how="left")
d["release_dt"] = pd.to_datetime(d["release"], errors="coerce")

def tax(r):
    if r["completeness"] != "COMPLETE": return "not run (partial)"
    if r["Genus"] == "Latrobevirus": return "Latrobevirus" + (" (sp. FNU1)" if "FNU1" in str(r["Species"]) else " (new species)")
    if "No hits" in str(r["Message"]): return "no ICTV relative"
    return "new genus (distant ICTV hit)"
def life(r):
    if r["completeness"] != "COMPLETE": return "not called (partial)"
    p = r["p_virulent"] if r["bacphlip_call"] == "virulent" else r["p_temperate"]
    return f'{r["bacphlip_call"]} ({p:.2f})'
d["taxonomy"] = d.apply(tax, axis=1)
d["lifestyle"] = d.apply(life, axis=1)
d["name"] = d["acc"].map(NAMES).fillna("")
d["after_evo2"] = d["release_dt"] > EVO2_RELEASE
d["order"] = d["completeness"].map({"COMPLETE": 0, "PARTIAL": 1})
d = d.sort_values(["order", "bacphlip_call", "length"], ascending=[True, True, False]).reset_index(drop=True)
d.drop(columns=["order", "release_dt"]).to_csv("results/candidates.csv", index=False)

hdr = "| # | Accession | Name | Length (kb) | Taxonomy (taxMyPhage) | Lifestyle (BACPHLIP) | Overlap with Evo 2 training data (IMG/VR) | Released | Unknown function after Phold |\n|---|---|---|---:|---|---|---|---|---:|\n"
rows = []
for i, r in d.iterrows():
    rel = r["release"] if isinstance(r["release"], str) else "n/a"
    if isinstance(r["release"], str):
        rel = pd.to_datetime(r["release"]).strftime("%Y-%m-%d") + (" †" if r["after_evo2"] else "")
    unk = f'{r["pct_unk_phold"]:.0f}%' if pd.notna(r.get("pct_unk_phold")) else "n/a"
    rows.append(f'| {i+1} | {r["acc"]} | {r["name"]} | {r["length"]/1000:.1f} | {r["taxonomy"]} | {r["lifestyle"]} | {r["imgvr_class"]} | {rel} | {unk} |')
comp = d[d["completeness"] == "COMPLETE"]
summary = (f'**{len(d)} candidates**: {len(comp)} complete, {len(d)-len(comp)} partial. '
           f'Among the complete genomes, BACPHLIP predicts {int((comp["bacphlip_call"]=="virulent").sum())} virulent and {int((comp["bacphlip_call"]=="temperate").sum())} temperate. '
           f'IMG/VR overlap: {int((d["imgvr_class"]=="seen").sum())} seen, {int((d["imgvr_class"]=="related").sum())} related, {int((d["imgvr_class"]=="unseen").sum())} unseen, {int((d["imgvr_class"]=="partial").sum())} partial (not classified).')
foot = "\n\n† Released after Evo 2 (19 Feb 2025), but still `related` to older genomes in IMG/VR, so later release does not mean a new sequence family. Names are taken from `input/plot_titles.tsv` (built-in list as fallback) and are blank where none is recorded."
block = summary + "\n\n" + hdr + "\n".join(rows) + foot
s = open("README.md").read()
new, n = re.subn(r"(<!-- TABLE:START -->).*?(<!-- TABLE:END -->)", lambda m: m.group(1) + "\n" + block + "\n" + m.group(2), s, flags=re.S)
assert n == 1, "TABLE markers not found in README.md"
open("README.md", "w").write(new)
print(block)
