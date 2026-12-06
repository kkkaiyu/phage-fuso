<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/logo-dark.svg">
    <img src="docs/logo.svg" alt="FusoFoundry" width="420">
  </picture>
</p>

**Toward genome-language-model-guided design of bacteriophages against *Fusobacterium*.**

This repository holds the groundwork: curating known *Fusobacterium* phage genomes, checking how they relate to the training data of the genome language model Evo 2, and characterizing them. **No model-based design or generation has been run yet.**

## Workflow

![FusoFoundry workflow](results/figures/workflow.png)

The pipeline is a Python package (`fusofoundry`) with one command, `fuso`. Every stage has default paths, so a run looks like this:

```bash
pip install -e .                                   # env phage-annot2

# once: genomes, geNomad on all genomes, known phages
fuso acquire genomes
fuso detect batch && fuso detect submit && fuso detect aggregate
fuso acquire phages
fuso known taxmyphage && fuso known bacphlip && fuso known imgvr-classify
fuso known table --readme README.md                # rebuilds the table below

# per scope (config/scopes/<name>.yaml): which genomes and prophages to keep
fuso scope select --config config/scopes/nucleatum.yaml
fuso annotate submit --fasta-dir results/scopes/nucleatum/prophages --pattern '*.fna'
fuso annotate summarize --scope nucleatum
fuso cluster --scope nucleatum --known data/phages/phages.fa
fuso plot overview --scope nucleatum

# receptor-binding protein candidates from the known phages
fuso rbp extract --min-aa 150 --anchor-baseplate
fuso rbp cluster && fuso plot rbp-clusters
```

Step-by-step instructions, expected numbers and known pitfalls are in the pipeline manual (Claude Doc "Fusobacterium prophage pipeline manual"). Filtering is set in YAML files under `config/scopes/`, not in code. `bash tests/regression.sh quick` checks that outputs are unchanged after code edits.

## Candidate phages

<!-- TABLE:START -->
**24 candidates**: 21 complete, 3 partial. Among the complete genomes, BACPHLIP predicts 10 virulent and 11 temperate. IMG/VR overlap: 2 seen, 18 related, 1 unseen, 3 partial (not classified).

| # | Accession | Name | Length (kb) | Taxonomy (taxMyPhage) | Lifestyle (BACPHLIP) | Overlap with Evo 2 training data (IMG/VR) | Released | Unknown function after Phold |
|---|---|---|---:|---|---|---|---|---:|
| 1 | OR492271.1 | phiFN37 | 85.0 | no ICTV relative | temperate (0.97) | related | 2024-09-01 | 66% |
| 2 | OQ808964.1 | vB_FnuS_FNU4 | 44.4 | no ICTV relative | temperate (0.99) | related | 2023-05-01 | 58% |
| 3 | OR492274.1 | phiPaco | 43.2 | no ICTV relative | temperate (0.99) | seen | 2024-09-01 | 44% |
| 4 | MZ503612.1 | FNU_1P | 41.9 | no ICTV relative | temperate (0.99) | related | 2021-08-03 | 44% |
| 5 | ON464762.1 | JD-Fnp5 | 41.4 | no ICTV relative | temperate (0.95) | related | 2022-06-22 | 38% |
| 6 | ON464760.1 | JD-Fnp2 | 41.3 | no ICTV relative | temperate (0.95) | related | 2022-06-22 | 38% |
| 7 | KR131710.1 | Funu1 | 39.9 | no ICTV relative | temperate (0.91) | related | 2015-04-20 | 47% |
| 8 | ON464761.1 | JD-Fnp3 | 39.0 | no ICTV relative | temperate (0.97) | related | 2022-06-22 | 39% |
| 9 | OR492272.1 | phiRTG5 | 37.0 | no ICTV relative | temperate (0.86) | related | 2024-09-01 | 44% |
| 10 | OR492273.1 | phiBB | 36.4 | no ICTV relative | temperate (0.88) | related | 2024-09-01 | 62% |
| 11 | OR492275.1 | phiHugo | 34.7 | no ICTV relative | temperate (0.95) | related | 2024-09-01 | 42% |
| 12 | ON464764.1 | JD-Fnp4 | 180.2 | no ICTV relative | virulent (0.97) | related | 2022-06-22 | 77% |
| 13 | ON464759.1 | JD-Fnp1 | 180.1 | no ICTV relative | virulent (0.98) | related | 2022-06-22 | 75% |
| 14 | ON464763.1 | JD-Fnp6 | 178.5 | no ICTV relative | virulent (0.93) | related | 2022-06-22 | 76% |
| 15 | PV175345.1 | JD-Fnp7 | 174.5 | no ICTV relative | virulent (0.87) | related | 2025-03-09 † | 76% |
| 16 | OP004060.1 | TCUFN6 | 131.5 | new genus (distant ICTV hit) | virulent (0.99) | related | 2026-07-14 † | 64% |
| 17 | MK554696.1 | Fnu1 | 130.9 | Latrobevirus (sp. FNU1) | virulent (0.89) | seen | 2019-03-10 | 70% |
| 18 | PQ464787.1 | TCUFN3 | 127.4 | new genus (distant ICTV hit) | virulent (0.98) | related | 2026-04-11 † | 59% |
| 19 | OR492276.1 | phiKSUM | 111.4 | no ICTV relative | virulent (0.99) | unseen | 2024-09-01 | 70% |
| 20 | OQ808963.1 | vB_FnuS_FNU2 | 104.0 | Latrobevirus (new species) | virulent (0.99) | related | 2023-04-26 | 62% |
| 21 | OQ808965.1 | vB_FnuS_FNU3 | 97.9 | Latrobevirus (new species) | virulent (0.99) | related | 2023-04-26 | 61% |
| 22 | KR131711.1 | Funu2 scaffold 1 | 38.8 | not run (partial) | not called (partial) | partial | 2015-04-20 | 44% |
| 23 | KR131712.1 | Funu2 scaffold 2 | 1.0 | not run (partial) | not called (partial) | partial | 2015-04-20 | 67% |
| 24 | HQ014662.1 | Fnpphi02 | 0.4 | not run (partial) | not called (partial) | partial | 2010-11-03 | n/a |

† Released after Evo 2 (19 Feb 2025), but still `related` to older genomes in IMG/VR, so later release does not mean a new sequence family. Names come from `config/phage_names.tsv` and `data/phages/names.tsv` and are blank where none is recorded.
<!-- TABLE:END -->

Full table: [`results/known/known_phages.tsv`](results/known/known_phages.tsv). KR131711.1 and KR131712.1 are two scaffolds (supercont1.1 and supercont1.2) of the same Funu2 assembly according to the NCBI record, so the 24 records represent 23 distinct phages.

## What the data show so far

- **Lifestyle follows genome size.** All 10 genomes predicted virulent are 98-180 kb. Ten of the 11 predicted temperate genomes are 35-44 kb; the other (phiFN37) is 85 kb.
- **Lifestyle calls and integrase annotation agree** for all 21 complete genomes. The two are not fully independent, because BACPHLIP also uses related protein features. Predictions are computational only.
- **Much of each genome is still unannotated.** After Phold, 38-66% of genes in temperate genomes and 59-77% in virulent genomes have unknown function.
- **ICTV coverage is thin.** Only 3 of 21 complete genomes fall in a classified genus (*Latrobevirus*, which includes Fnu1). Two more have a distant hit but are not placed in any genus; 16 have no ICTV relative at all.
- **Only one genome is clearly outside the Evo 2 training data overlap:** phiKSUM (`unseen`). Two are `seen` (Fnu1 and phiPaco).

## Prophage catalogue

Prophages were called with geNomad 1.13.0 on 1,375 *Fusobacterium* genomes from NCBI, then selected by scope (a YAML file that sets the taxa, quality filters and ID mode). Each prophage is annotated with Pharokka and Phold and grouped with skani (ANI >= 95%, aligned fraction >= 85%, single linkage), together with the known phages of at least 5 kb.

| Scope | Genomes | Prophages | Groups | Note |
|---|---:|---:|---:|---|
| `nucleatum` | 135 | 86 | 84 | 15 groups hold two or more prophages; 52 groups are single prophages |
| `repro_wide` | 393 | 375 | | reproduces the first wide run (includes one *F. paranimalis* genome) |
| `repro_wide_split` | 393 | 379 | 223 | 4 calls that contain two phages were split into `a`/`b` parts; 68 groups have two or more members |
| `nucleatum_group` | 392 | 374 | 222 | *F. nucleatum*, *animalis*, *vincentii*, *polymorphum* (one assembly per strain); 231 genomes carry a prophage, 15 prophages touch a contig end; the overview draws 64 groups, 143 single-prophage groups are not drawn |

Group counts include the known phages of at least 5 kb that fall in the same clustering run. These counts are of geNomad calls. A call is not proven to be a complete phage: CheckV completeness and a relaxed geNomad run have not been done, and the contig-end check for the largest group is still open. Per-scope tables (`prophages.tsv`, `annotation_summary.tsv`, `clusters.tsv`) are written to `results/scopes/<name>/`.

## Example annotated genome

![Fnu1 annotation](results/figures/MK554696.1_phold_map.png)

*Fusobacterium* phage Fnu1 (MK554696.1, 130,914 bp), annotated with Pharokka and Phold. Taxonomy from taxMyPhage: Caudoviricetes; genus *Latrobevirus*; species *Latrobevirus FNU1*. Predicted lifestyle: virulent.

## RBP candidates (exploratory)

Receptor-binding protein (RBP) candidates were extracted from the Phold annotation (`fuso rbp extract --min-aa 150 --anchor-baseplate`).
The current files in `results/known/rbp_candidates.*` list 37 tier A proteins annotated as tail fibre / tail spike / similar, plus
lower-confidence tiers (see [docs/rbp_notes.md](docs/rbp_notes.md); the tier C length floor of 150 aa is a heuristic).

Tier A proteins group into 20 sequence clusters (mmseqs2, 50% identity, 80% coverage; exploratory thresholds): 10 clusters
with 2-5 members and 10 singletons. Several genomes carry three diverged tail-fibre proteins, and near-identical
~180 kb genomes do not necessarily share an RBP cluster, so whole-genome similarity does not predict RBP type.
Sequence similarity does not show shared host range.

![Tier A RBP clusters per genome](results/known/rbp/rbp_cluster_heatmap.png)

A structure trial with ESMFold monomers and RBPseg did not give usable models for the longer fibres (details and numbers in
[docs/rbp_notes.md](docs/rbp_notes.md)).

## Result tables

| File | Content |
|---|---|
| `results/known/known_phages.tsv` | The table above, with taxMyPhage, BACPHLIP, IMG/VR and Phold columns merged |
| `results/known/rbp/` | RBP candidates (tiers A, A2, B, C, S) and their mmseqs2 clusters |
| `results/global/genomad/virus_summary.tsv`, `per_genome.tsv` | geNomad calls for all 1,375 genomes, per sequence and per genome |
| `results/scopes/<name>/` | Per scope: selected prophages, annotation summary, CDS table, clusters, figures |

## Limitations

- IMG/VR alignment detects roughly 90% identity or more, so `related` and `unseen` are conservative: more distant relatives may exist in the training data.
- taxMyPhage compares only against ICTV-classified genomes. "No ICTV relative" reflects how few *Fusobacterium* phages are classified, not that a phage is novel in the literature. The database was downloaded on 2026-11-27 (taxMyPhage 0.3.7).
- Near-identical genomes are counted separately in the candidate table above. The prophage catalogue groups similar sequences (ANI >= 95%), but the known-phage table has not been grouped the same way.
- Three partial sequences are excluded from lifestyle and taxonomy interpretation.

## Reproducing

Code is in `src/fusofoundry/` (command `fuso`); settings are in `config/`. Large inputs and outputs (`db/`, `data/`, `work/`, `results/scopes/*/prophages/`) are not tracked. Genomes and known phages are re-downloaded from NCBI with `fuso acquire genomes` and `fuso acquire phages` (the known-phage accessions are in `data/phages/accessions.txt`). To rebuild the table above: `fuso known table --readme README.md`.

The IMG/VR alignment file (`data/phages/imgvr/imgvr_hits.paf`) cannot be regenerated: the command and database used to produce it were not recorded.

## Software

geNomad, Pharokka, Phold, BACPHLIP, taxMyPhage, skani, mmseqs2, minimap2 (mappy), seqkit.

## License

To be decided.
