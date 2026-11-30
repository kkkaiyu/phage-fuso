#!/usr/bin/env python3
import glob, os
import pandas as pd

def has(s, pat):
    return s.str.contains(pat, case=False, regex=True, na=False)

rows = []
for d in sorted(glob.glob("out/pharokka/*/")):
    pid = os.path.basename(d.rstrip("/"))
    fm = f"{d}{pid}_cds_final_merged_output.tsv"
    fs = f"{d}{pid}_length_gc_cds_density.tsv"
    ff = f"{d}{pid}_cds_functions.tsv"
    if not (os.path.exists(fm) and os.path.exists(fs) and os.path.exists(ff)):
        print("missing outputs:", pid); continue
    m = pd.read_csv(fm, sep="\t", dtype=str)
    cds = m[m["Region"] == "CDS"].copy()
    annot = cds["annot"].fillna("")
    cat = cds["category"].fillna("")
    st = pd.read_csv(fs, sep="\t")
    fn = pd.read_csv(ff, sep="\t")
    r = dict(acc=pid,
             length=int(st["length"].iloc[0]),
             gc=float(st["gc_perc"].iloc[0]),
             coding_density=float(st["cds_coding_density"].iloc[0]),
             n_cds=len(cds),
             n_trna=int(fn.loc[has(fn["Description"], "trna"), "Count"].sum()))
    r["n_unknown"] = int((cat == "unknown function").sum())
    r["pct_unknown"] = round(100 * r["n_unknown"] / max(r["n_cds"], 1), 1)
    for c, n in cat.value_counts().items():
        r["cat_" + c] = int(n)
    r["n_integrase_excisionase"] = int(has(annot, "integrase|excisionase").sum())
    r["n_repressor"] = int(has(annot, "repressor").sum())
    r["n_lysis_cat"] = int((cat == "lysis").sum())
    r["n_holin"] = int(has(annot, "holin").sum())
    r["n_lysin_like"] = int(has(annot, "endolysin|lysozyme|amidase|lysin").sum())
    r["terminase_large"] = bool(has(annot, "terminase large").any())
    r["n_tail_rbp"] = int(has(annot, "tail fib|tailspike|tail spike|receptor|depolymerase").sum())
    r["n_vfdb"] = int((cds["vfdb_hit"].fillna("None") != "None").sum())
    r["n_card"] = int((cds["CARD_hit"].fillna("None") != "None").sum())
    rows.append(r)

df = pd.DataFrame(rows)
cat_cols = [c for c in df.columns if c.startswith("cat_")]
df[cat_cols] = df[cat_cols].fillna(0).astype(int)

meta = pd.read_csv("input/meta_all.tsv", sep="\t", header=0,
                   names=["acc", "completeness", "host", "mlen", "release", "name"])
meta["release"] = meta["release"].str[:10]
res = pd.read_csv("input/result.csv")[["acc", "class", "cov_best", "pid", "cov_any", "post_evo2"]]
res = res.rename(columns={"class": "imgvr_class", "cov_best": "imgvr_cov_best",
                          "pid": "imgvr_pid", "cov_any": "imgvr_cov_any"})
out = df.merge(meta[["acc", "completeness", "release", "name"]], on="acc", how="left") \
        .merge(res, on="acc", how="left")
os.makedirs("out", exist_ok=True)
out.to_csv("out/annotation_summary.csv", index=False)

show = ["acc", "length", "release", "imgvr_class", "n_cds", "pct_unknown", "n_lysis_cat",
        "n_holin", "n_integrase_excisionase", "terminase_large", "n_vfdb", "n_card"]
print(out[show].to_string(index=False))
