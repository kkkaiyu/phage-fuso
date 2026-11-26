#!/usr/bin/env python3
import glob, os
import pandas as pd

rows = []
for f in sorted(glob.glob("out/bacphlip/*.fa.bacphlip")):
    acc = os.path.basename(f)[: -len(".fa.bacphlip")]
    d = pd.read_csv(f, sep="\t", index_col=0)
    assert {"Virulent", "Temperate"} <= set(d.columns), f"unexpected columns in {f}: {list(d.columns)}"
    rows.append(dict(acc=acc, p_virulent=round(float(d["Virulent"].iloc[0]), 3),
                     p_temperate=round(float(d["Temperate"].iloc[0]), 3)))
b = pd.DataFrame(rows)
# 事先固定的判準：機率 >= 0.5 的一方為預測；較高機率 < 0.8 者標為 low_conf
b["bacphlip_call"] = b.apply(lambda r: "virulent" if r.p_virulent >= 0.5 else "temperate", axis=1)
b["low_conf"] = b[["p_virulent", "p_temperate"]].max(axis=1) < 0.8

base_f = "out/phold_summary.csv" if os.path.exists("out/phold_summary.csv") else "out/annotation_summary.csv"
base = pd.read_csv(base_f)
keep = [c for c in ["acc", "length", "completeness", "release", "imgvr_class", "n_cds", "pct_unk_phold",
                    "pct_unknown", "n_integrase_excisionase", "n_holin", "terminase_large"] if c in base.columns]
out = base[keep].merge(b, on="acc", how="left")
out["integrase_flag"] = out["n_integrase_excisionase"] > 0
out.to_csv("out/bacphlip_summary.csv", index=False)

print("base table:", base_f)
print(out.sort_values(["completeness", "length"]).to_string(index=False))
comp = out[out["completeness"] == "COMPLETE"]
print("\nComplete genomes only: BACPHLIP call vs integrase/excisionase annotation")
print(pd.crosstab(comp["bacphlip_call"], comp["integrase_flag"]))
