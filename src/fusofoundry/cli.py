"""`fuso` command line. One sub-command group per pipeline stage."""
import argparse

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


def main(argv=None):
    ap = argparse.ArgumentParser(prog="fuso", description="Fusobacterium prophage pipeline")
    ap.add_argument("--version", action="version", version=f"fuso {__version__}")
    sub = ap.add_subparsers(dest="stage", required=True)
    _detect(sub)
    args = ap.parse_args(argv)
    args.run(args)


if __name__ == "__main__":
    main()
