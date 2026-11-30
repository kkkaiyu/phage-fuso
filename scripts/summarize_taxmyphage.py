#!/usr/bin/env python3
import glob
import pandas as pd

fs = sorted(glob.glob("out/taxmyphage/*/Summary_taxonomy.tsv"))
d = pd.concat([pd.read_csv(f, sep="\t", index_col=0) for f in fs], ignore_index=True)
d[["Genome", "Class", "Genus", "Species", "Message"]].to_csv("out/taxmyphage_summary.csv", index=False)
print(len(d), "genomes")
print(d["Genus"].value_counts())
