# Running FusoFoundry

This guide is for someone who wants to run the pipeline, not change it. It takes public *Fusobacterium* genomes from NCBI, finds prophages in them, annotates and groups the prophages, and compares them with known *Fusobacterium* phages.

For what the results mean, see the [README](../README.md). **No model-based phage design is done here.**

## 1. What you need

- Linux with conda (or mamba), Python 3.10 or newer, and about 50 GB of free disk space (databases take about 25 GB).
- A PBS/Torque queue (`qsub`) for the three heavy steps: geNomad, Pharokka/Phold annotation, and nothing else. Phold needs one GPU.
- Internet access to NCBI for the downloads.

The PBS job templates in `templates/pbs/` contain site-specific paths (repository location, conda path, GPU node). **Edit them before the first run** (`REPO=`, the `conda` line and `#PBS` lines). Other schedulers need the same templates rewritten.

## 2. Install

```bash
git clone https://github.com/kkkaiyu/phage-fuso.git
cd phage-fuso
git checkout refactor          # remove this line once the refactor branch is merged into main

conda create -n phage-annot2 python=3.11 -y
conda activate phage-annot2
pip install -e .
fuso --help
```

The `fuso` command is installed into the `phage-annot2` environment. Run it from the repository root, or it stops with an error.

Other tools live in their own conda environments, because their dependencies conflict:

| Environment | Tools | Used by |
|---|---|---|
| `phage-annot2` | `fuso`, Phold, skani, mmseqs2, seqkit | everything except the items below |
| `genomad` | geNomad 1.13.0 | `fuso detect` |
| `phage-annot` | Pharokka 1.10.1 | `fuso annotate` |
| `bacphlip` | BACPHLIP | `fuso known bacphlip` |

Install each tool from its own documentation. The environment names above are the ones the templates and defaults expect.

## 3. Databases

Databases go under `db/` (about 25 GB). The geNomad template expects `db/genomad_db`. Install the Pharokka, Phold and taxMyPhage databases with each tool's own installer, then check the expected locations with `fuso <stage> --help` before the first run.

## 4. Run the pipeline

Every command has default paths, so none needs arguments. Most have `--dry-run` or `--help`: use them first.

### Step A. Once for all genomes

```bash
fuso acquire genomes --dry-run     # shows the NCBI commands
fuso acquire genomes               # downloads genomes, builds data/genomes/genome_table.tsv

fuso detect batch                  # groups genomes into batches of 50
fuso detect submit --dry-run
fuso detect submit                 # 4 PBS jobs; this is the slowest step
qstat -u $USER                     # wait until the jobs are gone
fuso detect aggregate              # results/global/genomad/virus_summary.tsv, per_genome.tsv
```

geNomad runs on CPU only (10 cores per job). It is resumable: after an interruption, run `fuso detect submit` again and finished batches are skipped.

### Step B. Once for the known phages

```bash
fuso acquire phages                # accession list and exclusions come from config/pipeline.yaml
fuso annotate submit --fasta-dir data/phages/split --pattern '*.fna' --known
fuso known taxmyphage
fuso known bacphlip
fuso known imgvr-classify          # needs data/phages/imgvr/imgvr_hits.paf (see "Limits")
fuso known table --readme README.md
```

Result: `results/known/known_phages.tsv`, one row per known phage with taxonomy, lifestyle, overlap with IMG/VR and the share of genes of unknown function.

### Step C. For each study scope

A scope is a YAML file under `config/scopes/` that says which species, assemblies and prophage calls to keep. Start from `config/scopes/nucleatum.yaml`, copy it, and change the `name:` and the species list.

```bash
fuso scope select --config config/scopes/nucleatum.yaml --dry-run   # preview, writes nothing
fuso scope select --config config/scopes/nucleatum.yaml

fuso annotate submit --fasta-dir results/scopes/nucleatum/prophages --pattern '*.fna' --dry-run
fuso annotate submit --fasta-dir results/scopes/nucleatum/prophages --pattern '*.fna'
qstat -u $USER                     # wait for the annotation jobs

fuso annotate summarize --scope nucleatum
fuso cluster --scope nucleatum --known data/phages/phages.fa
fuso plot overview --scope nucleatum
```

Everything lands in `results/scopes/nucleatum/`:

| File | Content |
|---|---|
| `funnel.tsv` | how many genomes and prophages remain after each filter |
| `prophages.tsv` | the selected prophages with coordinates and geNomad scores |
| `annotation_summary.tsv` | one row per prophage: gene counts, structural genes found |
| `cds.tsv` | one row per gene |
| `clusters.tsv`, `cluster_summary.tsv` | groups at ANI >= 95% and aligned fraction >= 85% (single linkage), together with the known phages |
| `figures/` | overview figure of groups with several members |

### Step D (optional). Receptor-binding proteins of the known phages

```bash
fuso rbp extract
fuso rbp cluster
fuso plot rbp-clusters
```

The thresholds come from `config/pipeline.yaml` and can be overridden on the command line.

## 5. Checking that it worked

- `bash tests/regression.sh quick` re-runs the main stages on the stored inputs and compares the outputs with stored checksums. It should end with `ALL PASSED`. Use it after changing any code.
- The `funnel.tsv` of a scope shows where genomes or prophages were lost. Compare it with your YAML before trusting a count.
- Numbers from the original run (NCBI changes daily, so a new download may differ slightly): 1,375 genomes; 24 known phages; the `nucleatum` scope gives 135 genomes and 86 prophages in 84 groups; `nucleatum_group` gives 392 genomes and 374 prophages in 222 groups.

## 6. Pitfalls

- **Prophage ids depend on `id_mode`.** `stable` numbers every geNomad call of an assembly; `filtered` numbers only the kept ones. The same id can then mean different sequences in different scopes. Annotations are stored once, per id, so the annotate step compares the sequence checksum and **stops with an error** if an id was already annotated for a different sequence. Do not work around this error; give the new scope the same `id_mode` as the earlier ones, or use another output directory.
- **`fuso scope select --force`** only overwrites the files that select itself wrote. It warns if later results (annotation summary, clusters) belong to a different selection, and you must re-run those stages yourself.
- **Cluster numbers (C001, ...) are not stable across scopes or runs.** Compare prophages by id or sequence.
- **Groups with one prophage are not drawn** in the overview figure. Their data are in `cluster_summary.tsv`.
- **Phold can fail on single sequences.** A colon in the GenBank DEFINITION line breaks it (the pipeline already writes accession-only headers); an empty Foldseek result gives no output for that sequence, which is shown as `n/a`.
- **Do not commit large outputs.** `data/`, `work/`, `logs/`, `db/` and the per-prophage FASTA files are git-ignored on purpose. Use explicit `git add <path>`, never `git add -A`.

## 7. Limits

- A prophage here is a geNomad call, not a proven complete phage. CheckV completeness and a relaxed geNomad run have not been done.
- `data/phages/imgvr/imgvr_hits.paf` (IMG/VR alignment) was produced earlier and **cannot be regenerated** from this repository, so `fuso known imgvr-classify` works only on that file.
- IMG/VR and taxMyPhage labels depend on the database versions used (taxMyPhage 0.3.7, database of 2026-11-27).
- The license has not been decided yet.

## 8. Getting help

Run `fuso <stage> --help` for every option. Open an issue in the repository with the command, the last 20 lines of its output, and the `scope_manifest.json` of the scope in question.
