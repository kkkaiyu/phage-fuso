"""Fetch the known Fusobacterium phages from GenBank (NCBI E-utilities).

Input: a curated accession list (one accession.version per line, e.g. final_acc.txt). Which
accessions belong in it is a manual decision (which phages count as Fusobacterium phages, which
records are duplicates of each other); the list is the record of that decision.

Writes to <out>:
  phages.fa            all records, in the order of the accession list
  split/<id>.fa        one FASTA per record, header = accession only (input for `fuso annotate submit --pattern '*.fa'`)
  accessions.txt       the list used (after --exclude)
  excluded.txt         accessions dropped by --exclude (e.g. a RefSeq copy of a GenBank record)
If --meta is given (the table downloaded by hand from NCBI Virus: Accession, Completeness,
Host Name, Length, Release date, Virus Name) it is checked against the sequences: every accession
present, length equal, COMPLETE/PARTIAL counted. 'Completeness' is calculated by NCBI Virus and is
not in the GenBank record, which is why that table stays a manual input.
"""
import os
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd

from ..io import wrap

EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"


def read_accessions(path):
    ids = []
    for line in open(path):
        a = line.strip().split("\t")[0]
        if a and not a.startswith("#") and a not in ids:
            ids.append(a)
    return ids


def _efetch_fasta(ids, retries=4):
    params = {"db": "nuccore", "id": ",".join(ids), "rettype": "fasta", "retmode": "text",
              "tool": "fusofoundry"}
    key = os.environ.get("NCBI_API_KEY")
    if key:
        params["api_key"] = key
    url = EFETCH + "?" + urllib.parse.urlencode(params)
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                return r.read().decode()
        except Exception as e:  # network hiccup or NCBI rate limit: wait and retry
            if attempt == retries - 1:
                sys.exit(f"ERROR: efetch failed for {ids[:3]}...: {e}")
            time.sleep(2 * (attempt + 1))


def _parse(text):
    recs, name, desc, parts = [], None, "", []
    for line in text.splitlines():
        if line.startswith(">"):
            if name:
                recs.append((name, desc, "".join(parts)))
            head = line[1:].split(None, 1)
            name, desc, parts = head[0], (head[1] if len(head) > 1 else ""), []
        elif name and line.strip():
            parts.append(line.strip())
    if name:
        recs.append((name, desc, "".join(parts)))
    return recs


def fetch(acc_file, out, meta=None, batch=100, exclude=()):
    out = Path(out)
    ids = read_accessions(acc_file)
    dropped = [a for a in ids if a in set(exclude)]
    ids = [a for a in ids if a not in set(exclude)]
    if dropped:
        print(f"excluded {len(dropped)} accession(s): {dropped}")
    unknown = [a for a in exclude if a not in dropped]
    if unknown:
        print(f"WARNING: --exclude ids not in the list: {unknown}", file=sys.stderr)
    if not ids:
        sys.exit(f"ERROR: no accessions in {acc_file}")
    (out / "split").mkdir(parents=True, exist_ok=True)
    delay = 0.12 if os.environ.get("NCBI_API_KEY") else 0.4  # NCBI: 10 / 3 requests per second
    got = {}
    for i in range(0, len(ids), batch):
        chunk = ids[i:i + batch]
        for name, desc, seq in _parse(_efetch_fasta(chunk)):
            got[name] = (desc, seq)
        time.sleep(delay)
    missing = [a for a in ids if a not in got]
    if missing:
        sys.exit(f"ERROR: not returned by NCBI (retired or renamed version?): {missing}")
    extra = [a for a in got if a not in ids]
    if extra:
        print("WARNING: unexpected records returned:", extra, file=sys.stderr)

    with open(out / "phages.fa", "w") as fa:
        for a in ids:
            desc, seq = got[a]
            rec = f">{a} {desc}\n{wrap(seq)}\n"
            fa.write(rec)
            # annotation input: accession only. The NCBI description ends up in the GenBank DEFINITION
            # line, and Phold refuses a DEFINITION that contains ':' (it did for ON464763.1, PV175345.1).
            (out / "split" / f"{a}.fa").write_text(f">{a}\n{wrap(seq)}\n")
    (out / "accessions.txt").write_text("\n".join(ids) + "\n")
    (out / "excluded.txt").write_text("\n".join(dropped) + ("\n" if dropped else ""))
    lens = {a: len(got[a][1]) for a in ids}
    print(f"{len(ids)} records -> {out}/phages.fa and {out}/split/<id>.fa")
    print("length bp  min/median/max:", min(lens.values()), int(pd.Series(lens).median()), max(lens.values()))

    if meta:
        m = pd.read_csv(meta, sep="\t")
        m = m.drop_duplicates("Accession").set_index("Accession")
        absent = [a for a in ids if a not in m.index]
        print(f"\nmeta check ({meta}): {len(ids) - len(absent)} of {len(ids)} accessions in the table")
        if absent:
            print("  not in table:", absent)
        both = [a for a in ids if a in m.index]
        bad = [(a, int(m.loc[a, 'Length']), lens[a]) for a in both if int(m.loc[a, 'Length']) != lens[a]]
        print("  length differs from the table:", bad if bad else "none")
        print("  completeness:", m.loc[both, "Completeness"].value_counts().to_dict())
