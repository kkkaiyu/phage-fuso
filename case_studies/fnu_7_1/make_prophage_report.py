#!/usr/bin/env python3
"""Bundle the geNomad prophages of one assembly into a shareable report.

Writes to --out-dir:
  <label>_prophage_report.xlsx   sheets: Summary (field x prophage), CDS, Primers, Notes
  <label>_prophages_summary.tsv  the Summary in one-row-per-prophage form (machine readable)
  <label>_prophage_cds.tsv       all CDS
  <label>_prophages.fna          all sequences
  <label>_ppN.fna / .gbk         one FASTA and one annotated GenBank file per prophage
  SHA256SUMS.txt                 checksums of the files above
  <label>_prophage_bundle.zip    everything in one file

Sequences are NOT put in spreadsheet cells (Excel allows ~32,767 characters per cell; these are
35-45 kb), they are in the FASTA / GenBank files; the sheet carries length, GC and a SHA-256 of
the sequence so a recipient can check they have the same one.

Usage:
    python scripts/make_prophage_report.py --label Fnu7_1 \
        --prophages results/two_strains/prophages/Fnu7_1_prophages.tsv \
        --fasta-dir results/two_strains/prophages \
        --virus results/genomad_virus_summary.tsv \
        --known-hits results/two_strains/known_hits.tsv \
        --cds results/figures/prophage_annot_Fnu7_1_cds.tsv \
        --phold-dir out/prophage_annot/phold \
        --genome-table input/fuso_genomes/genome_table.tsv \
        --fna-dir input/fuso_genomes/fna \
        --out-dir results/two_strains/prophage_report
"""
import argparse
import hashlib
import os
import re
import shutil
import sys
import zipfile

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from extract_prophages import BAD, PRIMERS, find_all, read_fasta, revcomp  # noqa: E402

NAMES = {"KR131710.1": "φFunu1", "KR131711.1": "φFunu2"}


def sha256(s):
    return hashlib.sha256(s.encode()).hexdigest()


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser()
    for k in ("label", "prophages", "fasta_dir", "virus", "cds", "phold_dir", "genome_table",
              "fna_dir", "out_dir"):
        ap.add_argument("--" + k.replace("_", "-"), required=True)
    ap.add_argument("--known-hits", default=None)
    ap.add_argument("--checkv-table", default=None, help="checkv_before_after.tsv from compare_checkv.py")
    ap.add_argument("--stage", default="before", choices=["before", "after"],
                    help="'before' = raw geNomad boundaries, 'after' = CheckV-trimmed boundaries")
    a = ap.parse_args()
    ckv = (pd.read_csv(a.checkv_table, sep="\t").set_index("id")
           if a.checkv_table and os.path.exists(a.checkv_table) else pd.DataFrame())

    pp = pd.read_csv(a.prophages, sep="\t")
    vs = pd.read_csv(a.virus, sep="\t")
    cds = pd.read_csv(a.cds, sep="\t")
    gt = pd.read_csv(a.genome_table, sep="\t").set_index("accession")
    kh = pd.read_csv(a.known_hits, sep="\t") if a.known_hits and os.path.exists(a.known_hits) else pd.DataFrame()
    acc = str(pp["accession"].iloc[0])
    os.makedirs(a.out_dir, exist_ok=True)

    # ---- primers: locate in the assembly ----
    contigs = {BAD.sub("_", n): s for n, s in read_fasta(os.path.join(a.fna_dir, f"{acc}.fna"))}
    prim_rows = []
    for pid, (ph, fw, rv) in PRIMERS.items():
        for cn, s in contigs.items():
            fpos = [(p, "+") for p in find_all(s, fw)] + [(p, "-") for p in find_all(s, revcomp(fw))]
            rpos = [(p, "+") for p in find_all(s, rv)] + [(p, "-") for p in find_all(s, revcomp(rv))]
            for fp, fs in fpos:
                for rp, rs in rpos:
                    if fs != rs:
                        lo, hi = min(fp, rp) + 1, max(fp + len(fw), rp + len(rv))
                        if hi - lo < 3000:
                            inside = pp[(pp["contig"] == cn) & (pp["start"] <= lo) & (pp["end"] >= hi)]
                            prim_rows.append({
                                "primer pair": pid, "target (Wilde 2023)": ph, "forward 5'-3'": fw,
                                "reverse 5'-3'": rv, "contig": cn, "amplicon start": lo,
                                "amplicon end": hi, "amplicon size (bp)": hi - lo + 1,
                                "inside prophage": inside["id"].iloc[0] if len(inside) else "-"})
    prim = pd.DataFrame(prim_rows)

    # ---- known-phage match, one owner prophage per alignment region ----
    owner = {}
    for xi, x in kh.iterrows():
        best, bo = None, 0
        for _, r in pp.iterrows():
            if r["accession"] == x["accession"] and r["contig"] == x["contig"]:
                ov = max(0, min(r["end"], x["t_end"]) - max(r["start"], x["t_start"]) + 1)
                if ov > bo:
                    best, bo = r["id"], ov
        if best and bo >= 0.5 * x["region_len"]:
            owner[xi] = best

    rows, files = [], []
    for _, r in pp.iterrows():
        pid = r["id"]
        fa = os.path.join(a.fasta_dir, f"{pid}.fna")
        seq = "".join(s for _, s in read_fasta(fa)).upper()
        cand = vs[(vs["accession"] == r["accession"]) & (vs["contig"] == r["contig"]) &
                  (vs["topology"] == "Provirus")].copy()
        v = None
        if len(cand):
            pos = cand["seq_name"].str.extract(r"\|provirus_(\d+)_(\d+)$").astype(float)
            ov = (pos[1].clip(upper=r["end"]) - pos[0].clip(lower=r["start"]) + 1)
            if ov.max() > 0:
                v = cand.loc[ov.idxmax()]
        c = cds[cds["id"] == pid]
        grp = c["group_name"].value_counts()
        keyg = c[c["label"].notna() & (c["label"] != "")]["label"].value_counts()
        k = kh[[owner.get(i) == pid for i in kh.index]] if len(kh) else kh
        k = k[k["phage"].isin(NAMES)] if len(k) else k
        name, mphage, mcov, mid, left, right = "", "-", "-", "-", "-", "-"
        if len(k):
            x = k.iloc[0]
            name, mphage = NAMES[x["phage"]], x["phage"]
            mcov, mid = x["phage_cov"], x["identity"]
            left, right = int(x["t_start"] - r["start"]), int(r["end"] - x["t_end"])
        pr = prim[prim["inside prophage"] == pid] if len(prim) else prim
        if not name:
            m = re.search(r"phiFunu(\d)", ";".join(pr["target (Wilde 2023)"]) if len(pr) else "")
            name = f"φFunu{m.group(1)}" if m else ""
        evidence = (f"aligns to {mphage} (phage covered {mcov}, identity {mid}); " if mphage != "-" else
                    "no sequenced phage genome to align; ") + \
                   ("qPCR primer pairs " + ", ".join(pr["primer pair"]) + " (Wilde 2023) amplify inside"
                    if len(pr) else "no qPCR primer evidence")
        shutil.copy(fa, os.path.join(a.out_dir, f"{pid}.fna"))
        gbk = os.path.join(a.phold_dir, pid, "phold.gbk")
        if os.path.exists(gbk):
            shutil.copy(gbk, os.path.join(a.out_dir, f"{pid}.gbk"))
        unk = int((c["function"] == "unknown function").sum())
        rows.append({
            "Prophage ID": pid, "Name": name,
            "Boundary set": ("after CheckV trimming" if a.stage == "after" else "before CheckV (raw geNomad boundaries)"),
            "Identity evidence": evidence,
            "Host organism (NCBI)": gt.loc[acc, "organism"], "Strain": gt.loc[acc, "strain"],
            "Assembly": acc, "Assembly level": gt.loc[acc, "assembly_level"],
            "Contig": r["contig"], "Start (1-based)": int(r["start"]), "End": int(r["end"]),
            "Length (bp)": len(seq), "GC (%)": round(100 * (seq.count("G") + seq.count("C")) / len(seq), 2),
            "geNomad topology": v["topology"] if v is not None else "Provirus",
            "geNomad virus score": r["virus_score"], "geNomad hallmarks": int(r["n_hallmarks"]),
            "geNomad marker enrichment": round(float(v["marker_enrichment"]), 2) if v is not None and "marker_enrichment" in v else "",
            "geNomad genes": int(v["n_genes"]) if v is not None and "n_genes" in v else "",
            "geNomad taxonomy": v["taxonomy"] if v is not None and "taxonomy" in v else "",
            "CDS (Pharokka/Phold)": len(c),
            "  virion structure & packaging": int(grp.get("Virion structure & packaging", 0)),
            "  replication, regulation, lysis, integration": int(grp.get("Replication, regulation, lysis, integration", 0)),
            "  host takeover / auxiliary": int(grp.get("Host takeover / auxiliary", 0)),
            "  other / unknown group": int(grp.get("Other / unknown function", 0)),
            "  unknown function (%)": round(100 * unk / max(len(c), 1), 1),
            "Named key genes": "; ".join(f"{n} x{m}" for n, m in keyg.items()) or "-",
            "Matched known phage": mphage,
            "  extra sequence left of the phage (bp)": left, "  extra sequence right of the phage (bp)": right,
            "qPCR primer pairs inside": ", ".join(pr["primer pair"]) if len(pr) else "-",
            **({"CheckV quality": ckv.loc[pid].get("checkv_quality", ""),
                "CheckV completeness (%)": ckv.loc[pid].get("checkv_completeness", ""),
                "CheckV completeness method": ckv.loc[pid].get("checkv_completeness_method", ""),
                "CheckV contamination (%)": ckv.loc[pid].get("checkv_contamination", ""),
                "CheckV action": ckv.loc[pid].get("checkv_action", ""),
                "bp trimmed by CheckV (left / right)": f"{int(ckv.loc[pid]['trimmed_left_bp'])} / {int(ckv.loc[pid]['trimmed_right_bp'])}"}
               if pid in ckv.index else {}),
            "FASTA": f"{pid}.fna", "GenBank (annotated)": f"{pid}.gbk" if os.path.exists(gbk) else "-",
            "Sequence SHA-256": sha256(seq),
        })
    summ = pd.DataFrame(rows)
    summ.to_csv(os.path.join(a.out_dir, f"{a.label}_prophages_summary.tsv"), sep="\t", index=False)
    cdsout = cds.drop(columns=[c for c in ("group",) if c in cds.columns]).copy()
    cdsout["approx. length (aa)"] = (cdsout["end"] - cdsout["start"] + 1) // 3 - 1
    cdsout = cdsout.rename(columns={"id": "prophage", "group_name": "function group", "label": "key gene label"})
    cdsout.to_csv(os.path.join(a.out_dir, f"{a.label}_prophage_cds.tsv"), sep="\t", index=False)
    shutil.copy(os.path.join(a.fasta_dir, f"{a.label}_prophages.fna"),
                os.path.join(a.out_dir, f"{a.label}_prophages.fna"))

    notes = [
        ("Source", f"{gt.loc[acc, 'organism']}, strain {gt.loc[acc, 'strain']}, assembly {acc} "
                   f"({gt.loc[acc, 'assembly_level']}). Organism name as registered at NCBI."),
        ("Prediction", "geNomad 1.13.0 (database v1.9), end-to-end, default post-classification filters. "
                       "'Provirus' is geNomad's term for an integrated virus; these are prophages."),
        ("Annotation", "Pharokka 1.10.1 (default gene caller) then Phold 1.2.6; function groups are the PHROG "
                       "categories reported by Phold, merged into four groups for display."),
        ("Names phiFunu1/2", "Matched by sequence: the published genomes KR131710.1 (phiFunu1) and KR131711.1 "
                             "(phiFunu2, 38,801 bp scaffold) align to these regions (minimap2, asm20)."),
        ("Name phiFunu3", "Inferred, not sequence-matched: no phiFunu3 sequence is deposited. The qPCR primer pairs F3P3 "
                          "and F3P4 of Wilde & Allen-Vercoe 2023 (Anaerobe 80:102718) amplify inside this prophage, "
                          "which is why it is called phiFunu3."),
        ("Boundaries", "Coordinates are geNomad's raw boundaries and have not been refined. For phiFunu1/2 they extend "
                       "about 3.2-3.3 kb beyond the sequenced phage on the left, and on the right they are within "
                       "~0.2 kb (see 'Edges vs sequenced phage'). Do not treat the FASTA as the exact phage genome."),
        ("Not yet done", "CheckV (completeness, host-contamination trimming) has not been run."),
        ("Gene counts", "CDS counts include the flanking host-side sequence and the extra small ORFs that the default "
                        "gene caller calls, so they are higher than the published counts (66 and 71 for phiFunu1/2)."),
        ("Function labels", "'Named key genes' come from keyword matching on Phold product names and are predictions."),
        ("Identity values", "Phage-coverage and identity in 'Identity evidence' come from minimap2 and are rounded to 3 "
                            "decimals; see check_phage_identity.py for base-level edit distances."),
        ("Induction (literature)", "Wilde & Allen-Vercoe 2023 report that phiFunu1 and phiFunu2 are induced "
                                   "spontaneously and phiFunu3 was never detected as virions under any tested condition."),
    ]
    if len(ckv):
        sfx = "after" if a.stage == "after" else "before"
        parts = []
        for pid, x in ckv.iterrows():
            if pd.notna(x.get("phage_start")):
                parts.append(f"{x['known_phage']} ({pid}): left {int(x['left_extra_' + sfx]):+d} bp, "
                             f"right {int(x['right_extra_' + sfx]):+d} bp")
        if parts:
            notes.append(("Edges vs sequenced phage", "Positive = extra sequence beyond the sequenced phage genome, "
                          "negative = part of the sequenced phage is missing. " + "; ".join(parts) + "."))
        if a.stage == "after":
            notes = [n for n in notes if n[0] not in ("Boundaries", "Not yet done")]
            notes.append(("Boundaries", "CheckV-trimmed. CheckV is conservative on some prophages (left unchanged) and "
                          "can cut into the real phage on others; see 'Edges vs sequenced phage' and checkv_before_after.tsv."))
        else:
            notes = [(t, ("Raw geNomad boundaries, not refined; the matching CheckV-trimmed set is delivered alongside."
                          if t == "Not yet done" else x)) for t, x in notes]
    xlsx = os.path.join(a.out_dir, f"{a.label}_prophage_report.xlsx")
    try:
        with pd.ExcelWriter(xlsx, engine="openpyxl") as xw:
            st = summ.set_index("Prophage ID").T.reset_index().rename(columns={"index": "Field"})
            st.to_excel(xw, sheet_name="Summary", index=False)
            cdsout.to_excel(xw, sheet_name="CDS", index=False)
            prim.to_excel(xw, sheet_name="Primers", index=False)
            pd.DataFrame(notes, columns=["Topic", "Note"]).to_excel(xw, sheet_name="Notes", index=False)
            from openpyxl.styles import Alignment, Font
            widths = {"Summary": [44, 46, 46, 46], "CDS": [14, 22, 10, 10, 7, 30, 48, 8, 28, 16, 14],
                      "Primers": [12, 18, 26, 26, 14, 12, 12, 12, 16], "Notes": [24, 120]}
            for ws in xw.book.worksheets:
                ws.freeze_panes = "B2" if ws.title == "Summary" else "A2"
                for cell in ws[1]:
                    cell.font = Font(bold=True)
                for i, w in enumerate(widths.get(ws.title, []), 1):
                    ws.column_dimensions[ws.cell(1, i).column_letter].width = w
                if ws.title in ("Summary", "Notes"):
                    for row in ws.iter_rows(min_row=2):
                        for cell in row:
                            cell.alignment = Alignment(wrap_text=True, vertical="top")
    except ImportError:
        print("WARNING: openpyxl missing, xlsx not written (the TSV files are complete)")
        xlsx = None

    # ---- checksums + zip ----
    names = sorted(f for f in os.listdir(a.out_dir)
                   if not f.endswith(".zip") and f != "SHA256SUMS.txt")
    with open(os.path.join(a.out_dir, "SHA256SUMS.txt"), "w") as fh:
        for f in names:
            fh.write(f"{sha256_file(os.path.join(a.out_dir, f))}  {f}\n")
    zp = os.path.join(a.out_dir, f"{a.label}_prophage_bundle.zip")
    with zipfile.ZipFile(zp, "w", zipfile.ZIP_DEFLATED) as z:
        for f in names + ["SHA256SUMS.txt"]:
            z.write(os.path.join(a.out_dir, f), f)
    pd.set_option("display.width", 200, "display.max_colwidth", 70)
    print(summ.set_index("Prophage ID").T.to_string())
    print("\nwritten to", a.out_dir)
    print(sorted(os.listdir(a.out_dir)))


if __name__ == "__main__":
    main()
