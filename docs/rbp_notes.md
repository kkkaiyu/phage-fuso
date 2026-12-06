# RBP candidates and a structure trial

Working notes for the receptor-binding-protein (RBP) part of FusoFoundry. Everything here is exploratory.
No model-based design or generation has been run yet.

## 1. Candidate extraction from Phold output

`scripts/extract_rbp_candidates.py` reads the Phold annotation tables and assigns each CDS to a tier:

| Tier | Meaning |
|---|---|
| A | Annotated as tail fibre / tail spike / receptor-binding / adhesin / depolymerase / lectin and similar |
| A2 | Annotated as collar protein |
| B | Generic "tail" function that is not a structural tail protein |
| C | Unknown-function / hypothetical CDS within a window (default 3 genes) of a tier A/A2 anchor |
| S | Baseplate-type proteins, kept for context; not written to the FASTA |

Counts for the current files in `results/known/rbp_candidates.*`
(run with `--min_aa 150 --anchor_baseplate`): A 37, A2 5, B 50, C 27, S 40.
Without the length floor, tier C is 96.

**The 150 aa floor is a heuristic, not a literature-derived threshold.** It was set from only 12 high-confidence tail fibres
(the smallest was 165 aa). RBPs vary a lot in length, domain composition and divergence, and unannotated or
misannotated RBPs are documented, so a floor and annotation-only anchoring can both miss real RBPs. Treat tier C as
low-confidence leads. Planned change: floor off by default, tier C ranked by evidence, separate strict and relaxed lists.

PV175345.1 has no tier A protein, so it relies on weak leads (CDS_0010, CDS_0051, CDS_0026); not yet checked by homology.

## 2. Sequence clusters of tier A proteins

`scripts/cluster_rbp_tierA.sh` runs `mmseqs easy-cluster` (50% identity, 80% coverage; exploratory thresholds) and draws
`results/known/rbp/rbp_cluster_heatmap.png` (genome x cluster) and `results/known/rbp/rbp_cluster_arrays.png`
(tier A genes along each genome). Membership is in `results/known/rbp/rbp_cluster_table.tsv`; one representative per cluster is in
`results/known/rbp/rbp_tierA_cluster_reps.faa`.

Result: 37 tier A proteins fall into 20 clusters (10 with 2-5 members, 10 singletons).

- Several genomes carry three tier A proteins that belong to three different clusters (OR492271.1, OR492272.1,
  OR492276.1), i.e. diverged tail-fibre paralogues rather than copies.
- The near-identical ~180 kb genomes (ON464759.1, ON464763.1, ON464764.1) share one cluster, while ON464760.1,
  ON464761.1, ON464762.1 fall in another that also contains KR131710.1 and KR131711.1 (Funu1/Funu2 scaffolds).
  Whole-genome similarity therefore does not predict RBP type; this matters for the planned independent-unit grouping.
- This shows sequence similarity only. It does not show shared host range, and the shared cluster across
  different phage groups is not yet checked against flanking genes.

## 3. RBPseg trial (negative result)

Goal: see whether RBPseg (sDp segmentation of a predicted monomer, then merging of trimer fragments) could give
structures for the representatives. Monomers were predicted with ESMFold (HuggingFace `transformers`) on CPU
(`scripts/esmfold_cpu.py`). pLDDT is written to the B-factor column on a 0-1 scale.

| Representative | Length (aa) | Mean pLDDT | Residues pLDDT >= 0.7 | CPU time |
|---|---|---|---|---|
| BQPVYWMX_CDS_0006 (KR131711.1) | 248 | 0.946 | 247 | 84 s |
| HPXEUAGG_CDS_0064 (OR492276.1) | 507 | 0.662 | 283 | ~11 min |
| DOEVTLLF_CDS_0096 (ON464764.1) | 707 | 0.307 | 43 | ~26 min |
| XSURAOYJ_CDS_0012 (OQ808965.1) | 1299 | 0.433 | 147 | ~3 h 16 min |

Findings
- Only the 248 aa monomer is reliable. Single-sequence ESMFold gives low confidence for the longer fibres. With four
  proteins we cannot separate the effect of length from sequence novelty.
- `rbpseg-sdp` needs a confident structure. On 248 aa and 507 aa HDBSCAN returned one cluster and the program crashed
  with an IndexError (a single-cluster case; looks like an RBPseg bug, not verified in its source). For 707 aa it split
  the protein into two fractions (417 and 587 aa, ~297 aa overlap), but the structure is low confidence, so the split is
  not used.
- `rbpseg-classify` queries a multimer database; with a monomer the best match had query TM-score ~0.13 and probability
  ~0, so the reported class is not meaningful.
- Author examples 1, 3, 4 run. Example 2 (merge) failed because the shipped `Examples/Example2-Merge/merged.pdb` has no
  atoms (whether removing it fixes the run was not tested).
- RBPseg installation requires Python 3.9.21 exactly; `rbpseg-merge -r` is a switch (no value).

Conclusion: RBPseg is not usable on these proteins with ESMFold monomers. A possible route is MSA-based trimer
prediction (ColabFold / AlphaFold-multimer / AF3) for selected representatives, starting with the 507 aa and 707 aa ones.
Not started.

## 4. Open items

- Decide the official parameters for `results/known/rbp_candidates.*` (strict vs relaxed) and label the files accordingly.
- PV175345.1 homology check against the cluster representatives.
- Optional: re-cluster at 30% identity / 50% coverage; include A2, B and C proteins in the clustering.
- Add independent evidence for tier C (RBP predictors such as PhageRBPdetection, SeekRBP or PhANNs; structure;
  homology to close relatives). These tools are trained on known RBPs, so they are supporting evidence, not proof.
- Structure route: continue only if a question needs it (domain composition, module exchange). The sequence clusters
  already answer which RBP types occur in which phage.
