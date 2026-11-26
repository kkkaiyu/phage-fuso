#!/usr/bin/env python3
import glob, os
import pandas as pd

def has(s, pat):
    return s.fillna("").str.contains(pat, case=False, regex=True)

rows = []
for d in sorted(glob.glob("out/phold/*/")):
    pid = os.path.basename(d.rstrip("/"))
    fp = f"{d}phold_per_cds_predictions.tsv"
    fk = f"out/pharokka/{pid}/{pid}_cds_final_merged_output.tsv"
    if not (os.path.exists(fp) and os.path.exists(fk)):
        print("missing:", pid); continue
    ph = pd.read_csv(fp, sep="\t", dtype=str)
    pk = pd.read_csv(fk, sep="\t", dtype=str)
    pk = pk[pk["Region"] == "CDS"][["gene", "category"]].rename(
        columns={"gene": "cds_id", "category": "cat_pharokka"})
    m = ph.merge(pk, on="cds_id", how="left")
    n = len(ph)
    matched = int(m["cat_pharokka"].notna().sum())
    unk_ph = m["function"].fillna("") == "unknown function"
    unk_pk = m["cat_pharokka"].fillna("") == "unknown function"
    ok = m["cat_pharokka"].notna()
    prod = m["product"]
    r = dict(acc=pid, n_cds=n, matched_with_pharokka=matched,
             unk_pharokka=int(unk_pk[ok].sum()), unk_phold=int(unk_ph.sum()),
             gained=int((unk_pk & ~unk_ph & ok).sum()),
             lost=int((~unk_pk & unk_ph & ok).sum()))
    r["pct_unk_pharokka"] = round(100 * r["unk_pharokka"] / max(matched, 1), 1)
    r["pct_unk_phold"] = round(100 * r["unk_phold"] / max(n, 1), 1)
    for k, v in m["annotation_method"].fillna("NA").value_counts().items():
        r["method_" + k] = int(v)
    for k, v in m["annotation_confidence"].fillna("NA").value_counts().items():
        r["conf_" + k] = int(v)
    for k, v in m["function"].fillna("NA").value_counts().items():
        r["cat_" + k] = int(v)
    r["n_integrase_excisionase"] = int(has(prod, "integrase|excisionase").sum())
    r["n_repressor"] = int(has(prod, "repressor").sum())
    r["n_holin"] = int(has(prod, "holin").sum())
    r["n_lysin_like"] = int(has(prod, "endolysin|lysozyme|amidase|lysin").sum())
    r["terminase_large"] = bool(has(prod, "terminase large").any())
    r["n_tail_rbp"] = int(has(prod, "tail fib|tailspike|tail spike|receptor|depolymerase").sum())
    rows.append(r)

df = pd.DataFrame(rows)
for c in [c for c in df.columns if c.startswith(("method_", "conf_", "cat_"))]:
    df[c] = df[c].fillna(0).astype(int)

base = pd.read_csv("out/annotation_summary.csv")[
    ["acc", "length", "completeness", "release", "name", "imgvr_class", "imgvr_pid", "imgvr_cov_any"]]
out = df.merge(base, on="acc", how="left")
out.to_csv("out/phold_summary.csv", index=False)

show = ["acc", "length", "imgvr_class", "n_cds", "matched_with_pharokka", "pct_unk_pharokka",
        "pct_unk_phold", "gained", "lost", "n_integrase_excisionase", "n_holin",
        "n_lysin_like", "terminase_large", "n_tail_rbp"]
print(out[show].to_string(index=False))
