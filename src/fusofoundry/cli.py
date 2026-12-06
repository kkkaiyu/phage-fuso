"""`fuso` command line. One sub-command group per pipeline stage."""
import argparse
import os

from . import __version__, paths


def _detect(sub):
    d = sub.add_parser("detect", help="stage A: geNomad prophage detection").add_subparsers(
        dest="step", required=True)

    b = d.add_parser("batch", help="concatenate genomes into batch FASTAs")
    b.add_argument("--genomes-dir", default=paths.GENOMES_DIR)
    b.add_argument("--out-dir", default=paths.GENOMAD_BATCHES)
    b.add_argument("--batch-size", type=int, default=50)
    b.add_argument("--limit", type=int, default=0, help="only first N genomes (timing tests)")
    b.set_defaults(run=lambda a: __import__("fusofoundry.detect.genomad", fromlist=["x"]).make_batches(
        a.genomes_dir, a.out_dir, a.batch_size, a.limit))

    s = d.add_parser("submit", help="submit geNomad PBS lanes")
    s.add_argument("--batch-dir", default=paths.GENOMAD_BATCHES)
    s.add_argument("--out-dir", default=paths.GENOMAD_OUT)
    s.add_argument("--lanes", type=int, default=4)
    s.add_argument("--dry-run", action="store_true", help="print qsub commands only")
    s.set_defaults(run=lambda a: __import__("fusofoundry.detect.genomad", fromlist=["x"]).submit(
        a.batch_dir, a.out_dir, a.lanes, a.dry_run))

    g = d.add_parser("aggregate", help="merge batch results into per-virus / per-genome tables")
    g.add_argument("--genomad-dir", default=paths.GENOMAD_OUT)
    g.add_argument("--genome-table", default=paths.GENOME_TABLE)
    g.add_argument("--out-dir", default=paths.GENOMAD_RESULTS)
    g.set_defaults(run=lambda a: __import__("fusofoundry.detect.genomad", fromlist=["x"]).aggregate(
        a.genomad_dir, a.genome_table, a.out_dir))


def _annotate(sub):
    a = sub.add_parser("annotate", help="stage: Pharokka -> Phold on a directory of FASTAs").add_subparsers(
        dest="step", required=True)
    s = a.add_parser("submit", help="submit annotation PBS lanes")
    s.add_argument("--fasta-dir", required=True, help="one FASTA per sequence, named <id>.<ext>")
    s.add_argument("--out", default=paths.ANNOT_PROPHAGES)
    s.add_argument("--lanes", type=int, default=4)
    s.add_argument("--pattern", default="*.fna", help="file glob inside --fasta-dir")
    s.add_argument("--strip", default="", help="prefix removed from the id (e.g. phages.part_)")
    s.add_argument("--cuda", default="2", help="CUDA device index")
    s.add_argument("--only", default="", help="annotate this id only")
    s.add_argument("--dry-run", action="store_true")
    s.add_argument("--register", action="store_true",
                   help="only check ids against the annotated sequences and write the markers; submit nothing")
    s.set_defaults(run=lambda a: __import__("fusofoundry.annotate.run", fromlist=["x"]).submit(
        a.fasta_dir, a.out, a.lanes, a.pattern, a.strip, a.cuda, a.only, a.dry_run,
        register_only=a.register))

    m = a.add_parser("summarize", help="per-prophage annotation summary for a scope")
    m.add_argument("--scope", help="scope name: reads results/scopes/<scope>/prophages.tsv, "
                                   "writes annotation_summary.tsv and cds.tsv next to it")
    m.add_argument("--prophages", help="prophage table with an `id` column (overrides --scope)")
    m.add_argument("--phold-dir", default=paths.ANNOT_PROPHAGES + "/phold")
    m.add_argument("--out-dir", help="default: the scope directory")

    def run(a):
        from fusofoundry.annotate.summarize import summarize
        base = f"results/scopes/{a.scope}" if a.scope else None
        table = a.prophages or (base and f"{base}/prophages.tsv")
        out = a.out_dir or base
        if not table or not out:
            raise SystemExit("ERROR: give --scope, or both --prophages and --out-dir")
        summarize(table, a.phold_dir, out)
    m.set_defaults(run=run)


def _cluster(sub):
    c = sub.add_parser("cluster", help="stage: skani clustering of a scope's prophages (+ known phages)")
    c.add_argument("--scope", help="reads results/scopes/<scope>/{prophages/,annotation_summary.tsv}, "
                                   "writes clusters.tsv etc. there; work files in work/scopes/<scope>/skani")
    c.add_argument("--fna-dir", help="directory of <id>.fna (overrides the scope default)")
    c.add_argument("--summary", help="annotation_summary.tsv (overrides the scope default)")
    c.add_argument("--out-dir")
    c.add_argument("--work-dir")
    c.add_argument("--genome-table", default=paths.GENOME_TABLE)
    c.add_argument("--known", help="FASTA of known phages to include")
    c.add_argument("--known-min-len", type=int, default=5000)
    c.add_argument("--skani", default="skani")
    c.add_argument("--skani-table", help="reuse an existing skani table, skip running skani")
    c.add_argument("--ani", type=float, default=95.0)
    c.add_argument("--af", type=float, default=85.0)
    c.add_argument("--threads", type=int, default=16)
    c.add_argument("--limit", type=int, default=0, help="only the first N sequences (trial run)")

    def run(a):
        from fusofoundry.cluster.skani import cluster
        sc = a.scope
        fna = a.fna_dir or (sc and f"results/scopes/{sc}/prophages")
        summ = a.summary or (sc and f"results/scopes/{sc}/annotation_summary.tsv")
        out = a.out_dir or (sc and f"results/scopes/{sc}")
        work = a.work_dir or (sc and f"work/scopes/{sc}/skani")
        if not (fna and summ and out and work):
            raise SystemExit("ERROR: give --scope, or --fna-dir --summary --out-dir --work-dir")
        gt = a.genome_table if os.path.exists(a.genome_table) else None
        cluster(fna, summ, work, out, gt, a.known, a.known_min_len, a.skani, a.skani_table,
                a.ani, a.af, a.threads, a.limit)
    c.set_defaults(run=run)


def _scope(sub):
    sc = sub.add_parser("scope", help="stage: scope selection and refinement").add_subparsers(
        dest="step", required=True)
    sl = sc.add_parser("select", help="select genomes and prophages for a scope from a YAML config")
    sl.set_defaults(run=None)  # handled in main(): arguments go straight to select.main

    r = sc.add_parser("refine", help="split prophage calls that contain two phages")
    r.add_argument("--scope", required=True, help="parent scope (needs cds.tsv from annotate summarize)")
    r.add_argument("--detect", action="store_true", help="list candidates (>= 2 terL genes) and stop")
    r.add_argument("--ids", nargs="+", help="prophage ids to split")
    r.add_argument("--cut", nargs="+", metavar="ID=POS", default=[],
                   help="manual cut position (bp in the prophage) instead of the automatic one")
    r.add_argument("--out-scope", help="default: <scope>_split")

    def run(a):
        from fusofoundry.scope import refine as R
        if a.detect:
            import pandas as pd
            pd.set_option("display.width", 200)
            print(R.detect(f"results/scopes/{a.scope}").to_string())
            return
        if not a.ids:
            raise SystemExit("ERROR: give --ids (see --detect for candidates)")
        cuts = dict((x.split('=')[0], int(x.split('=')[1])) for x in a.cut)
        R.refine(a.scope, a.ids, a.out_scope, manual_cuts=cuts)
    r.set_defaults(run=run)


def _acquire(sub):
    ac = sub.add_parser("acquire", help="stage 0: download genomes / known phages").add_subparsers(
        dest="step", required=True)
    g = ac.add_parser("genomes", help="download all assemblies of a taxon from NCBI and build genome_table.tsv")
    g.add_argument("--dir", default=os.path.dirname(paths.GENOME_TABLE), help="data directory")
    g.add_argument("--taxon", default="Fusobacterium")
    g.add_argument("--workers", type=int, default=5)
    g.add_argument("--table-only", action="store_true", help="skip the download, rebuild genome_table.tsv")
    g.add_argument("--dry-run", action="store_true", help="print the NCBI commands only")

    ph = ac.add_parser("phages", help="fetch known phage sequences from GenBank by accession list")
    _kp = __import__("fusofoundry.paths", fromlist=["x"]).pipeline_config().get("known_phages", {})
    ph.add_argument("--acc", default=_kp.get("acc", "data/phages/final_acc.txt"),
                    help="accession list, one per line (default: config/pipeline.yaml known_phages.acc)")
    ph.add_argument("--out", default="data/phages")
    ph.add_argument("--meta", help="NCBI Virus table (Accession, Completeness, ...) to check against")
    ph.add_argument("--batch", type=int, default=100)
    ph.add_argument("--exclude", nargs="+", default=_kp.get("exclude", []), metavar="ACC",
                    help="accessions to drop from the list (e.g. a RefSeq copy of a GenBank record)")
    ph.set_defaults(run=lambda a: __import__("fusofoundry.acquire.phages", fromlist=["x"]).fetch(
        a.acc, a.out, a.meta, a.batch, a.exclude))

    def run(a):
        from fusofoundry.acquire import genomes
        d = os.path.abspath(a.dir)
        if not a.table_only:
            genomes.download(d, a.taxon, a.workers, a.dry_run)
        if not a.dry_run:
            genomes.build_table(d)
    g.set_defaults(run=run)


def _known(sub):
    k = sub.add_parser("known", help="stage B: known phages (taxMyPhage, BACPHLIP)").add_subparsers(
        dest="step", required=True)

    def common(p):
        p.add_argument("--phages-dir", default=paths.PHAGES_DIR)
        p.add_argument("--meta", default=paths.PHAGES_DIR + "/meta_all.tsv",
                       help="NCBI Virus table (Accession, Completeness, ...)")
        p.add_argument("--summarize-only", action="store_true", help="skip running, only rebuild the summary")
        p.add_argument("--results", default=paths.KNOWN_RESULTS)

    t = k.add_parser("taxmyphage", help="taxMyPhage on the complete phages")
    common(t)
    t.add_argument("--db", default=paths.TAXMYPHAGE_DB)
    t.add_argument("--out", default=paths.KNOWN_WORK + "/taxmyphage")
    t.add_argument("--threads", type=int, default=8)

    def run_t(a):
        from fusofoundry.known import taxmyphage as T
        if not a.summarize_only:
            T.run(a.phages_dir, a.meta, a.db, a.out, a.threads)
        T.summarize(a.out, a.results)
    t.set_defaults(run=run_t)

    b = k.add_parser("bacphlip", help="BACPHLIP lifestyle prediction")
    common(b)
    b.add_argument("--out", default=paths.KNOWN_WORK + "/bacphlip")
    b.add_argument("--env", default="bacphlip", help="conda env that holds bacphlip")

    def run_b(a):
        from fusofoundry.known import bacphlip as B
        if not a.summarize_only:
            B.run(a.phages_dir, a.out, a.env)
        B.summarize(a.out, a.results, a.phages_dir if os.path.exists(os.path.join(a.phages_dir, 'accessions.txt')) else None)
    b.set_defaults(run=run_b)

    i = k.add_parser("imgvr-classify", help="classify known phages by IMG/VR coverage (from a PAF of IMG/VR contigs on the phages)")
    i.add_argument("--paf", default=paths.PHAGES_DIR + "/imgvr/imgvr_hits.paf")
    i.add_argument("--query-lengths", default=paths.PHAGES_DIR + "/imgvr/query_lengths.tsv",
                   help="two columns, no header: accession, length")
    i.add_argument("--meta", default=paths.PHAGES_DIR + "/meta_all.tsv")
    i.add_argument("--out", default=paths.KNOWN_RESULTS + "/imgvr_classification.csv")

    def run_i(a):
        from fusofoundry.known import imgvr as I
        os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
        I.classify(a.paf, a.query_lengths, a.meta, a.out)
    i.set_defaults(run=run_i)

    tb = k.add_parser("table", help="merge taxMyPhage, BACPHLIP, IMG/VR, Phold into one table (+ README block)")
    tb.add_argument("--phages-dir", default=paths.PHAGES_DIR)
    tb.add_argument("--meta", default=paths.PHAGES_DIR + "/meta_all.tsv")
    tb.add_argument("--bacphlip", default=paths.KNOWN_RESULTS + "/bacphlip.tsv")
    tb.add_argument("--taxmyphage", default=paths.KNOWN_RESULTS + "/taxmyphage_summary.tsv")
    tb.add_argument("--imgvr", default=paths.KNOWN_RESULTS + "/imgvr_classification.csv")
    tb.add_argument("--phold-dir", default=paths.ANNOT_KNOWN + "/phold")
    tb.add_argument("--names", nargs="*", default=["config/phage_names.tsv", paths.PHAGES_DIR + "/names.tsv"])
    tb.add_argument("--out", default=paths.KNOWN_RESULTS + "/known_phages.tsv")
    tb.add_argument("--readme", help="README.md whose TABLE markers get the candidate table (omit to only write --out)")

    def run_tb(a):
        from fusofoundry.known import table as T
        d = T.build(a.phages_dir, a.meta, a.bacphlip, a.taxmyphage, a.imgvr, a.phold_dir, a.names)
        os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
        d.to_csv(a.out, sep="\t", index=False)
        block = T.readme_block(d)
        if a.readme:
            T.write_readme(block, a.readme)
        print(block)
        print("wrote", a.out)
    tb.set_defaults(run=run_tb)


def _rbp(sub):
    r = sub.add_parser("rbp", help="stage: receptor-binding protein candidates").add_subparsers(dest="step", required=True)
    r.add_parser("extract", help="tiered RBP candidates from Phold output (TSV + FASTA)")
    r.add_parser("cluster", help="mmseqs2 clusters of the Tier A RBP proteins")


def _plot(sub):
    pl = sub.add_parser("plot", help="figures").add_subparsers(dest="step", required=True)
    pl.add_parser("overview", help="stacked bars of the prophage groups by host taxon")
    pl.add_parser("maps", help="gene maps of representatives of one group")
    pl.add_parser("rbp-clusters", help="genome x RBP-cluster heatmap and gene arrays")
    pl.add_parser("genomad-qc", help="geNomad QC overview and per-genome distribution figures")
    pl.add_parser("provirus-map", help="linear provirus map per genome (single-contig genomes)")


def main(argv=None):
    import sys
    argv = sys.argv[1:] if argv is None else list(argv)
    passthrough = {("scope", "select"): "fusofoundry.scope.select",   # own option sets, not parsed here
                   ("rbp", "extract"): "fusofoundry.rbp.extract",
                   ("rbp", "cluster"): "fusofoundry.rbp.cluster",
                   ("plot", "rbp-clusters"): "fusofoundry.plots.rbp_clusters",
                   ("plot", "overview"): "fusofoundry.plots.overview",
                   ("plot", "maps"): "fusofoundry.plots.maps",
                   ("plot", "genomad-qc"): "fusofoundry.plots.genomad_qc",
                   ("plot", "provirus-map"): "fusofoundry.plots.provirus_map"}
    if tuple(argv[:2]) in passthrough:
        import importlib
        return importlib.import_module(passthrough[tuple(argv[:2])]).main(argv[2:])
    ap = argparse.ArgumentParser(prog="fuso", description="Fusobacterium prophage pipeline")
    ap.add_argument("--version", action="version", version=f"fuso {__version__}")
    sub = ap.add_subparsers(dest="stage", required=True)
    _detect(sub)
    _annotate(sub)
    _cluster(sub)
    _scope(sub)
    _acquire(sub)
    _known(sub)
    _rbp(sub)
    _plot(sub)
    args = ap.parse_args(argv)
    args.run(args)


if __name__ == "__main__":
    main()
