"""Pick the genomes and prophages of one research scope (e.g. F. nucleatum) from the full run.

geNomad is run once on every genome (expensive). Everything downstream runs on a *scope*: a named
subset defined in a YAML config. This script applies the config and writes one self-contained scope
folder, so different scopes never overwrite each other and every result can be traced to its config.

    fuso scope select --config config/scopes/nucleatum.yaml --dry-run   # preview only
    fuso scope select --config config/scopes/nucleatum.yaml             # write

Steps (each one is counted in funnel.tsv):
  genomes   1 species / organism match  2 explicit exclusions  3 quality filters  4 one assembly per strain
  prophages 5 geNomad calls of the kept genomes  6 provirus only  7 score  8 hallmarks  9 length / contig end
Safety checks: unknown config keys are errors, a scope that matches no genome stops with the species that
do exist, genomes without a FASTA or never run through geNomad are reported, an existing output folder is
never overwritten without --force (which replaces only the files listed below; results of later stages stay).

Writes to <output.dir> (default results/scopes/<scope.name>/):
  scope.yaml, scope_manifest.json   config used + inputs (sha256), counts, versions
  funnel.tsv                        how many genomes / prophages survive each step
  genomes.tsv, genomes_excluded.tsv
  prophages.tsv, prophages.fna, prophages/<id>.fna, prophages_excluded.tsv
Prophage ids are '<accession>_pp<n>'. With id_mode: stable (default) n counts all provirus calls of the
assembly, so the same prophage has the same id in every scope and annotations can be reused;
id_mode: filtered numbers only the kept ones (how the first F. nucleatum-group run was numbered).
"""
import argparse
import datetime
import difflib
import hashlib
import json
import os
import platform
import re
import shutil
import sys

import pandas as pd

try:
    import yaml
except ImportError:  # pragma: no cover
    sys.exit("PyYAML is needed to read the config: pip install pyyaml")

BAD = re.compile(r"[^A-Za-z0-9._-]")
LEVEL_RANK = {"Complete Genome": 0, "Chromosome": 1, "Scaffold": 2, "Contig": 3}

DEFAULTS = {
    "scope": {"name": None, "description": ""},
    "genomes": {
        "table": "data/genomes/genome_table.tsv",
        "fna_dir": "data/genomes/fna",
        "include_all": False,
        "include_species": [],          # exact, case-insensitive match on the `species` column
        "include_organism_regex": None,  # OR-ed with include_species; matched on `organism`
        "exclude_species": [],
        "exclude_organism_regex": None,
        "include_accessions": [],       # always kept, skip the species and quality steps
        "exclude_accessions": [],
        "assembly_levels": None,        # e.g. [Complete Genome, Chromosome]
        "min_checkm_completeness": None,
        "max_checkm_contamination": None,
        "checkm_missing": "keep",       # keep | drop genomes without a CheckM value (when a CheckM limit is set)
        "min_total_len": None,
        "max_total_len": None,
        "drop_size_outlier": False,
        "max_contigs": None,
        "collapse_strains": True,       # keep one assembly per organism-species + strain
    },
    "prophages": {
        "virus_summary": "results/genomad_virus_summary.tsv",
        "per_genome": "results/genomad_per_genome.tsv",  # optional, only used to spot genomes never run
        "provirus_only": True,
        "min_virus_score": 0.8,
        "min_hallmarks": 1,
        "min_length": None,
        "max_length": None,
        "drop_touching_contig_end": False,
        "id_mode": "stable",            # stable | filtered
    },
    "output": {"dir": None},
}
NEEDED_GENOME_COLS = ["accession", "organism", "assembly_level"]
NEEDED_VIRUS_COLS = ["seq_name", "accession", "contig", "topology", "virus_score", "n_hallmarks"]


def die(msg):
    sys.exit(f"ERROR: {msg}")


def load_config(path):
    with open(path) as fh:
        raw = yaml.safe_load(fh) or {}
    cfg = {k: dict(v) for k, v in DEFAULTS.items()}
    for sec, vals in raw.items():
        if sec not in DEFAULTS:
            die(f"unknown config section '{sec}' (allowed: {', '.join(DEFAULTS)})")
        if not isinstance(vals, dict):
            die(f"config section '{sec}' must be a mapping")
        for k, v in vals.items():
            if k not in DEFAULTS[sec]:
                near = difflib.get_close_matches(k, DEFAULTS[sec], n=1)
                die(f"unknown key '{sec}.{k}'" + (f" (did you mean '{near[0]}'?)" if near else ""))
            cfg[sec][k] = v
    if not cfg["scope"]["name"] or not re.fullmatch(r"[A-Za-z0-9._-]+", str(cfg["scope"]["name"])):
        die("scope.name is required and may only use letters, digits, '.', '_' and '-'")
    g = cfg["genomes"]
    if not (g["include_all"] or g["include_species"] or g["include_organism_regex"] or g["include_accessions"]):
        die("the scope selects nothing: set genomes.include_species, include_organism_regex, "
            "include_accessions or include_all: true")
    if g["checkm_missing"] not in ("keep", "drop"):
        die("genomes.checkm_missing must be keep or drop")
    if cfg["prophages"]["id_mode"] not in ("stable", "filtered"):
        die("prophages.id_mode must be stable or filtered")
    for key in ("include_species", "exclude_species", "include_accessions", "exclude_accessions"):
        if g[key] is None:
            g[key] = []
        if not isinstance(g[key], list):
            die(f"genomes.{key} must be a list")
    for key in ("include_organism_regex", "exclude_organism_regex"):
        if g[key]:
            try:
                re.compile(g[key])
            except re.error as e:
                die(f"genomes.{key} is not a valid regex: {e}")
    if cfg["output"]["dir"] is None:
        cfg["output"]["dir"] = os.path.join("results", "scopes", str(cfg["scope"]["name"]))
    return cfg


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_fasta(path):
    name, parts = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts)
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    if name is not None:
        yield name, "".join(parts)


def wrap(s, n=70):
    return "\n".join(s[i:i + n] for i in range(0, len(s), n))


def select_genomes(cfg, funnel):
    gc = cfg["genomes"]
    t = pd.read_csv(gc["table"], sep="\t", low_memory=False)
    miss = [c for c in NEEDED_GENOME_COLS if c not in t.columns]
    if miss:
        die(f"{gc['table']} lacks columns {miss}")
    if "species" not in t.columns:
        t["species"] = t["organism"].fillna("NA").astype(str).str.split().str[:2].str.join(" ")
    t["_species"] = t["species"].fillna("NA").astype(str).str.strip().str.lower()
    t["_org"] = t["organism"].fillna("").astype(str)
    for c in ("checkm_completeness", "checkm_contamination", "total_len", "n_seqs"):
        if c in t.columns:
            t[c] = pd.to_numeric(t[c], errors="coerce")
    n0 = len(t)
    funnel.append(("genomes in table", n0))

    known = set(t["_species"])
    for sp in gc["include_species"] + gc["exclude_species"]:
        if sp.strip().lower() not in known:
            near = difflib.get_close_matches(sp.strip().lower(), known, n=3)
            print(f"WARNING: species '{sp}' is not in the genome table" + (f" (close: {near})" if near else ""))
    for acc in gc["include_accessions"]:
        if acc not in set(t["accession"]):
            die(f"include_accessions: {acc} is not in the genome table")

    inc = pd.Series(bool(gc["include_all"]), index=t.index)
    if gc["include_species"]:
        inc |= t["_species"].isin([s.strip().lower() for s in gc["include_species"]])
    if gc["include_organism_regex"]:
        inc |= t["_org"].str.contains(gc["include_organism_regex"], case=False, regex=True)
    forced = t["accession"].isin(gc["include_accessions"])
    t["reason"] = ""
    t.loc[~(inc | forced), "reason"] = "outside scope"
    funnel.append(("1 species / organism match", int((t["reason"] == "").sum())))
    if not (t["reason"] == "").any():
        top = t["species"].value_counts().head(15).to_dict()
        die(f"no genome matches the scope. Species in the table: {top}")

    def drop(mask, why):
        t.loc[(t["reason"] == "") & mask & ~forced, "reason"] = why

    drop(t["_species"].isin([s.strip().lower() for s in gc["exclude_species"]]), "excluded species")
    if gc["exclude_organism_regex"]:
        drop(t["_org"].str.contains(gc["exclude_organism_regex"], case=False, regex=True), "excluded organism regex")
    drop(t["accession"].isin(gc["exclude_accessions"]), "excluded accession")
    funnel.append(("2 explicit exclusions", int((t["reason"] == "").sum())))

    if gc["assembly_levels"]:
        drop(~t["assembly_level"].isin(gc["assembly_levels"]), "assembly level")
    for col, lim, op, why in (
            ("checkm_completeness", gc["min_checkm_completeness"], "min", "CheckM completeness"),
            ("checkm_contamination", gc["max_checkm_contamination"], "max", "CheckM contamination")):
        if lim is None:
            continue
        if col not in t.columns:
            die(f"genome table has no column {col}")
        bad = (t[col] < lim) if op == "min" else (t[col] > lim)
        if gc["checkm_missing"] == "drop":
            bad |= t[col].isna()
        drop(bad.fillna(False), why)
    if gc["min_total_len"] is not None or gc["max_total_len"] is not None or gc["drop_size_outlier"]:
        ln = "total_len" if "total_len" in t.columns else "ncbi_total_len"
        if gc["min_total_len"] is not None:
            drop(t[ln] < gc["min_total_len"], "genome too short")
        if gc["max_total_len"] is not None:
            drop(t[ln] > gc["max_total_len"], "genome too long")
        if gc["drop_size_outlier"] and "size_outlier" in t.columns:
            drop(t["size_outlier"].astype(str).str.lower().eq("true"), "size outlier")
    if gc["max_contigs"] is not None:
        drop(t["n_seqs"] > gc["max_contigs"], "too many contigs")
    funnel.append(("3 quality filters", int((t["reason"] == "").sum())))

    if gc["collapse_strains"]:
        ok = t[(t["reason"] == "")].copy()
        ok["rank"] = ok["assembly_level"].map(LEVEL_RANK).fillna(9)
        sk = ok["strain"].fillna("").astype(str).str.strip().str.upper()
        sk = sk.where(~sk.isin(["", "NAN"]), ok["accession"])  # no strain name: never collapsed
        ok["key"] = ok["_org"].str.split().str[:2].str.join(" ") + "|" + sk
        ok["_forced"] = ok["accession"].isin(gc["include_accessions"])
        ok = ok.sort_values(["key", "_forced", "rank", "n_seqs", "accession"], ascending=[True, False, True, True, True])
        keep = set(ok.drop_duplicates("key")["accession"]) | set(ok[ok["_forced"]]["accession"])
        drop(~t["accession"].isin(keep), "redundant assembly of the same strain")
    funnel.append(("4 one assembly per strain", int((t["reason"] == "").sum())))

    sel = t[t["reason"] == ""].drop(columns=["_species", "_org", "reason"]).copy()
    out_of_scope_in_species = t[(t["reason"] != "") & (t["reason"] != "outside scope")].copy()
    return sel, out_of_scope_in_species.drop(columns=["_species", "_org"])


OWN_FILES = ["scope.yaml", "scope_manifest.json", "funnel.tsv", "genomes.tsv", "genomes_excluded.tsv",
             "prophages.tsv", "prophages.fna", "prophages_excluded.tsv"]
DOWNSTREAM = ["annotation_summary.tsv", "cds.tsv", "clusters.tsv", "cluster_summary.tsv", "skani_edges.tsv"]


def main(argv=None):
    ap = argparse.ArgumentParser(prog="fuso scope select", description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True)
    ap.add_argument("--dry-run", action="store_true", help="print the selection and stop, write nothing")
    ap.add_argument("--force", action="store_true", help="overwrite an existing scope folder")
    a = ap.parse_args(argv)

    cfg = load_config(a.config)
    gcfg, pcfg = cfg["genomes"], cfg["prophages"]
    out_dir = cfg["output"]["dir"]
    funnel = []

    sel, dropped = select_genomes(cfg, funnel)
    print(f"scope '{cfg['scope']['name']}': {len(sel)} genomes selected")
    print(sel["species"].value_counts().to_string())
    st = sel["strain"].fillna("").astype(str) if "strain" in sel.columns else pd.Series("", index=sel.index)
    org = pd.Series([o[: -len(x)].strip() if x and o.endswith(x) else o
                     for o, x in zip(sel["organism"].astype(str), st)], index=sel.index)
    print("\norganism names (strain removed), top 12:")
    print(org.value_counts().head(12).to_string())
    print("\nassembly level:", sel["assembly_level"].value_counts().to_dict())
    if len(dropped):
        print("\nin-species genomes dropped:", dropped["reason"].value_counts().to_dict())

    missing_fna = [x for x in sel["accession"] if not os.path.exists(os.path.join(gcfg["fna_dir"], f"{x}.fna"))]
    if missing_fna:
        die(f"{len(missing_fna)} selected genomes have no FASTA in {gcfg['fna_dir']}, e.g. {missing_fna[:3]}")
    if pcfg["per_genome"] and os.path.exists(pcfg["per_genome"]):
        pg = pd.read_csv(pcfg["per_genome"], sep="\t", usecols=["accession"])
        never = sorted(set(sel["accession"]) - set(pg["accession"]))
        if never:
            print(f"WARNING: {len(never)} selected genomes are not in {pcfg['per_genome']} "
                  f"(geNomad not run on them?), e.g. {never[:3]}")

    v = pd.read_csv(pcfg["virus_summary"], sep="\t", low_memory=False)
    miss = [c for c in NEEDED_VIRUS_COLS if c not in v.columns]
    if miss:
        die(f"{pcfg['virus_summary']} lacks columns {miss}")
    v = v[v["accession"].isin(set(sel["accession"]))].copy()
    funnel.append(("5 geNomad calls in the selected genomes", len(v)))
    pos = v["seq_name"].str.extract(r"\|provirus_(\d+)_(\d+)$").astype(float)
    v["start"], v["end"] = pos[0], pos[1]
    v["_is_prov"] = v["topology"].eq("Provirus") & v["start"].notna()
    v = v.sort_values(["accession", "contig", "start"], na_position="first")
    # stable numbering: over all provirus calls of an assembly, before any filter; whole-contig calls are 'vc<n>'
    v["_stable_n"] = v.groupby(["accession", "_is_prov"]).cumcount() + 1

    v["reason"] = ""
    def rule(mask, why):
        v.loc[(v["reason"] == "") & mask, "reason"] = why
    if pcfg["provirus_only"]:
        rule(~v["_is_prov"], "whole-contig virus call, not a prophage")
    funnel.append(("6 provirus only" if pcfg["provirus_only"] else "6 (whole-contig calls kept)", int((v["reason"] == "").sum())))
    rule(v["virus_score"] < pcfg["min_virus_score"], f"virus_score < {pcfg['min_virus_score']}")
    funnel.append(("7 virus score", int((v["reason"] == "").sum())))
    rule(v["n_hallmarks"] < pcfg["min_hallmarks"], f"n_hallmarks < {pcfg['min_hallmarks']}")
    funnel.append(("8 hallmarks", int((v["reason"] == "").sum())))
    length = v["end"] - v["start"] + 1
    length = length.fillna(v["length"]) if "length" in v.columns else length
    if pcfg["min_length"] is not None:
        rule(length < pcfg["min_length"], f"shorter than {pcfg['min_length']} bp")
    if pcfg["max_length"] is not None:
        rule(length > pcfg["max_length"], f"longer than {pcfg['max_length']} bp")
    funnel.append(("9 length", int((v["reason"] == "").sum())))

    keep = v[v["reason"] == ""].copy()
    if pcfg["id_mode"] == "filtered":
        keep["_n"] = keep.groupby(["accession", "_is_prov"]).cumcount() + 1
    else:
        keep["_n"] = keep["_stable_n"]
    keep["id"] = keep["accession"] + keep["_is_prov"].map({True: "_pp", False: "_vc"}) + keep["_n"].astype(int).astype(str)
    print("\nprophage calls:", v["reason"].replace("", "KEPT").value_counts().to_dict())
    print(f"\nfunnel:")
    for step, n in funnel:
        print(f"  {n:>7}  {step}")

    if a.dry_run:
        print("\n--dry-run: nothing written")
        return
    old_ids, downstream = None, []
    if os.path.exists(out_dir) and os.listdir(out_dir):
        if not a.force:
            die(f"{out_dir} already has files; use --force to overwrite")
        # --force replaces only what this command writes; results of later stages are kept
        old = os.path.join(out_dir, "prophages.tsv")
        if os.path.exists(old):
            old_ids = set(pd.read_csv(old, sep="\t")["id"].astype(str))
        downstream = [f for f in DOWNSTREAM if os.path.exists(os.path.join(out_dir, f))]
        for f in OWN_FILES:
            if os.path.exists(os.path.join(out_dir, f)):
                os.remove(os.path.join(out_dir, f))
        shutil.rmtree(os.path.join(out_dir, "prophages"), ignore_errors=True)
    os.makedirs(os.path.join(out_dir, "prophages"), exist_ok=True)

    info = sel.set_index("accession")
    rows, allfa = [], []
    for acc, grp in keep.groupby("accession"):
        contigs = {BAD.sub("_", n): s.upper() for n, s in read_fasta(os.path.join(gcfg["fna_dir"], f"{acc}.fna"))}
        for _, r in grp.iterrows():
            if r["contig"] not in contigs:
                die(f"{r['id']}: contig {r['contig']} not found in the FASTA of {acc}")
            c = contigs[r["contig"]]
            s0 = int(r["start"]) if pd.notna(r["start"]) else 1
            e0 = int(r["end"]) if pd.notna(r["end"]) else len(c)
            seq = c[s0 - 1:e0]
            if len(seq) != e0 - s0 + 1:
                die(f"{r['id']}: coordinates {s0}-{e0} exceed the contig ({len(c)} bp)")
            touches = bool(s0 <= 1 or e0 >= len(c))
            if pcfg["drop_touching_contig_end"] and touches:
                v.loc[r.name, "reason"] = "touches a contig end"
                continue
            fa = f">{r['id']} {r['contig']}_{s0}-{e0}\n{wrap(seq)}\n"
            with open(os.path.join(out_dir, "prophages", f"{r['id']}.fna"), "w") as fh:
                fh.write(fa)
            allfa.append(fa)
            rows.append({
                "id": r["id"], "accession": acc, "organism": info.loc[acc, "organism"],
                "strain": info.loc[acc, "strain"] if "strain" in info.columns else "",
                "assembly_level": info.loc[acc, "assembly_level"], "contig": r["contig"],
                "start": s0, "end": e0, "length": len(seq), "virus_score": r["virus_score"],
                "n_hallmarks": r["n_hallmarks"], "marker_enrichment": r.get("marker_enrichment", ""),
                "taxonomy": r.get("taxonomy", ""),
                "gc": round((seq.count("G") + seq.count("C")) / max(len(seq), 1), 4),
                "contig_len": len(c), "touches_contig_end": touches,
            })
    out = pd.DataFrame(rows)
    if pcfg["drop_touching_contig_end"]:
        funnel.append(("10 not touching a contig end", len(out)))
    out.to_csv(os.path.join(out_dir, "prophages.tsv"), sep="\t", index=False)
    if downstream:
        if old_ids is not None and old_ids == set(out["id"].astype(str)):
            print(f"kept results of later stages (the selection is unchanged): {', '.join(downstream)}")
        else:
            print(f"WARNING: {', '.join(downstream)} were made from the PREVIOUS selection and were kept.\n"
                  "         Re-run `fuso annotate summarize` and `fuso cluster` for this scope before using them.")
    with open(os.path.join(out_dir, "prophages.fna"), "w") as fh:
        fh.write("".join(allfa))
    v[v["reason"] != ""].drop(columns=[c for c in v.columns if c.startswith("_")]).to_csv(
        os.path.join(out_dir, "prophages_excluded.tsv"), sep="\t", index=False)
    sel.to_csv(os.path.join(out_dir, "genomes.tsv"), sep="\t", index=False)
    dropped.to_csv(os.path.join(out_dir, "genomes_excluded.tsv"), sep="\t", index=False)
    pd.DataFrame(funnel, columns=["step", "n"]).to_csv(os.path.join(out_dir, "funnel.tsv"), sep="\t", index=False)
    shutil.copy(a.config, os.path.join(out_dir, "scope.yaml"))
    manifest = {
        "scope": cfg["scope"]["name"], "created": datetime.datetime.now().isoformat(timespec="seconds"),
        "command": "fuso scope select " + " ".join(argv if argv is not None else sys.argv[1:]), "python": platform.python_version(), "pandas": pd.__version__,
        "config_resolved": cfg,
        "inputs": {k: {"path": p, "bytes": os.path.getsize(p), "sha256": sha256(p)}
                   for k, p in (("genome_table", gcfg["table"]), ("virus_summary", pcfg["virus_summary"]))},
        "counts": {"genomes": len(sel), "genomes_with_prophage": int(out["accession"].nunique()) if len(out) else 0,
                   "prophages": len(out)},
        "funnel": funnel,
    }
    with open(os.path.join(out_dir, "scope_manifest.json"), "w") as fh:
        json.dump(manifest, fh, indent=2, default=str)

    print(f"\nselected {len(out)} prophages in {manifest['counts']['genomes_with_prophage']} of {len(sel)} genomes")
    if len(out):
        print("touching a contig end (possibly truncated):", int(out["touches_contig_end"].sum()))
        print("length kb  min/median/max: %.1f / %.1f / %.1f" % (
            out["length"].min() / 1e3, out["length"].median() / 1e3, out["length"].max() / 1e3))
    print("written to", out_dir)

