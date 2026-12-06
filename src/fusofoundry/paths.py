"""Project layout. All stage defaults live here; every CLI option can override them."""
from pathlib import Path


def repo_root(start=None) -> Path:
    """Nearest parent of the working directory that holds pyproject.toml."""
    p = Path(start or Path.cwd()).resolve()
    for d in [p, *p.parents]:
        if (d / "pyproject.toml").exists():
            return d
    raise SystemExit("ERROR: run fuso inside the phage-fuso repository (no pyproject.toml found)")


# New layout (see manual): data/ work/ results/, each split into global and per-scope.
GENOMES_DIR = "data/genomes/fna"
GENOME_TABLE = "data/genomes/genome_table.tsv"
GENOMAD_BATCHES = "work/global/genomad_batches"
GENOMAD_OUT = "work/global/genomad"
GENOMAD_RESULTS = "results/global/genomad"
PBS_TEMPLATES = "templates/pbs"

# annotation (Pharokka -> Phold); one tree for prophages (shared by all scopes), one for known phages
ANNOT_PROPHAGES = "work/global/annotation/prophages"
ANNOT_KNOWN = "work/known/annotation"

# scratch space (never the shared /tmp); override with the FUSO_TMP environment variable
import os as _os
TMP_ROOT = _os.environ.get("FUSO_TMP", "/data1/Kai/tmp")

# known phages
PHAGES_DIR = "data/phages"
KNOWN_WORK = "work/known"
KNOWN_RESULTS = "results/known"
TAXMYPHAGE_DB = "db/taxmyphage_db"


def pipeline_config() -> dict:
    """config/pipeline.yaml as a dict ({} if the file is missing)."""
    f = repo_root() / "config" / "pipeline.yaml"
    if not f.exists():
        return {}
    import yaml
    with open(f) as fh:
        return yaml.safe_load(fh) or {}
