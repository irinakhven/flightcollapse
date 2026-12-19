# Running FlightCollapse 0.6.3

[Quick start](../README.md) · [Paper settings](PAPER.md) · [SIRV comparisons](sirv/README.md)

## Inputs

Use a coordinate-sorted and indexed BAM of spliced alignments, a matching
annotation GTF and an indexed genome FASTA. The paper used GENCODE v44 for
human and vM33 for mouse. Keep the 3′ soft clips in the deduplicated BAM so
FlightCollapse can measure poly(A) tails.

The following inputs are optional.

- A tab-separated file with `read_name`, `cell_barcode` and `umi` columns
  enables molecule-level thresholds and a cell-by-transcript matrix. Check
  that the names match with `flightcollapse diagnose-umi -b reads.bam -u barcodes.tsv`.
- A poly(A)-site atlas in BED format can support observed 3′ ends.
- A CAGE peak BED can support alternative transcription start sites. For
  peaks lifted to another assembly, supply the representative start site
  separately with `--cage-reptss` if the peak file no longer contains it.
- One or more STAR `SJ.out.tab` files provide independent junction evidence.
  To use short-read coverage in bigWig format, install the `coverage` extra.

The QC report records the evidence sources active in each run.

## One library

This example uses the settings for the BD176c organoid library. Replace
the input paths and supply all available STAR junction files.

```bash
flightcollapse run \
  -b BD176c.dedup.untrimmed.bam \
  -g gencode.v44.annotation.gtf \
  -f GRCh38.primary_assembly.genome.fa \
  -u BD176c_strict_barcode_umi.tsv \
  --polya-bed atlas.clusters.2.0.GRCh38.96.bed.gz \
  --cage-bed hg38_fair+new_CAGE_peaks_phase1and2.bed.gz \
  --short-read-sj junctions/*SJ.out.tab \
  --set molecules.umi_hamming=0 \
  -o BD176c -p BD176c -j 3
```

The input has already been deduplicated, so `molecules.umi_hamming=0`
disables further merging of UMIs that differ by one base. The `-j 3` option
allows up to three contigs to run in parallel, subject to available memory.

Inspect defaults with `flightcollapse config`. Override a field with
`--set section.key=value` or pass a configuration file with `-c`.
The saved `{prefix}.config.json` records the effective settings.

### Default thresholds

| Stage | Default |
|---|---|
| Alignment gates | primary alignments only, ≥90% of the query aligned (3′ soft clip excluded), ≥95% identity, ≤200 nt 5′ soft clip, chrM excluded |
| Junctions | snapped to annotated sites within 5 bp. A novel junction needs ≥3 molecules, ≥5 reads and ≥0.1% of the reads using its donor and its acceptor, a GT–AG motif (GC–AG or AT–AC need ≥2 short-read libraries or ≥50 reads), no flanking direct repeat of ≥8 nt, and a local FDR ≤0.05 |
| Splice chains | ≥3 molecules and ≥5 reads, and ≥1% of the gene's reads for an unannotated chain. A 5′-truncated suffix merges into its parent unless an annotated TSS or CAGE peak supports its start |
| Ends | 5′ end at the 90th percentile of read starts. 3′ peaks are grouped within 30 bp; a novel 3′ end needs ≥5% of the group's molecules and a non-templated tail of ≥8 nt in ≥30% of them |
| Second pass | mono-exonic models are judged against their gene's exon structure; `end3_novel` models need terminal evidence |
| Final consolidation | same-chain models with 3′ ends within **200 bp** are merged (`--end3-tolerance`); a contiguous sub-chain whose container has ≥2× its support is folded into the container (`--subchain-ratio`). Exact reference matches are never removed, and reads move with the models |

## Pooled catalogues

The organoid atlas and time course use one catalogue across libraries.
The FLIGHT-seq analysis scripts handle pooling and the two external filters.
FlightCollapse performs the collapse in step 2. The wrapper is
`run_pooled_3endfilt_pool.sh` in `00_preprocessing/04_pooled_catalogue_3end_stage_filter/`
of the companion FLIGHT-seq analysis repository. These scripts are separate
from the FlightCollapse installation.

1. **Pool.** Prefix every cell barcode with its library ID
   (`<library>:<barcode>`), merge the per-library barcode/UMI tables into one
   index (`build_pooled_umi_index.py`) and merge the deduplicated, untrimmed
   BAMs with `samtools merge`.
2. **Collapse with 3′ handling switched off**, so that every observed 3′ end
   reaches the external filter. Junction, chain and 5′ processing are unchanged:

   ```bash
   flightcollapse run -c pooled.config.json -o pooled -p organoids_pooled -j 4 \
     --end3-tolerance -1 \
     --set ends.snap_to_gene_level_3p_ends=false \
     --set ends.min_end_share=0 \
     --set ends.require_polya_evidence_for_utr_variant=false \
     --set ends.max_utr_variants_per_parent=1000 \
     --set ends.emit_unresolved_3p=true \
     --set terminal.prune_terminal_variants=false \
     --set terminal.promote_terminal_ends=false \
     --set secondpass.end3_filter=false
   ```

3. **Filter 3′ ends** (`pooled_3end_filter.py`). Each read's non-templated
   A tract is measured between the alignment end and the UMI, and each end is
   classified against the genomic A content and PolyA_DB/PolyASite, adapting
   Svoboda et al. (2022). Internal-priming ends are removed and their molecules
   are reassigned to compatible retained models.
4. **Require reproducibility** (`pooled_stage_filter.py`). A model is kept if
   it has ≥2 UMIs in at least two-thirds of the libraries of any one stage.

The `pooled.config.json` file specifies the merged BAM, pooled barcode index,
references and supporting evidence. The stage filter requires a table that
maps each library to its stage.

## Outputs

- `{prefix}.gtf` / `{prefix}.gff`: transcript models
- `{prefix}.models.tsv`: category, support, parent and associated transcript,
  end evidence and flags for each model
- `{prefix}_umi_corrected_isoform_matrix.mtx` with `{prefix}_cells.txt` and
  `{prefix}_isoforms.txt`: the cell-by-model molecule matrix, written when a
  barcode/UMI table is supplied
- `{prefix}.read_stat.txt.gz` and `{prefix}.group.txt.gz`: read assignments
- `{prefix}.abundance.txt` and `{prefix}.flnc_count.txt`: counts in the
  Iso-Seq/Pigeon layout
- `{prefix}.junctions.tsv.gz`: every junction with its evidence and the reason
  it was kept or rejected
- `{prefix}.group_chains.tsv`: the splice chains inside each model group
- `{prefix}.secondpass.tsv`, `{prefix}.monoexon_rejected.tsv` and
  `{prefix}.posthoc.tsv`: one row per filtering or consolidation decision, with
  its reason and where the reads went
- `{prefix}.qc.json` / `{prefix}.qc.md`: read accounting, active evidence
  channels and invariant checks. A run that fails an invariant exits non-zero
  unless `--no-strict` is given

## Algorithm

[Detailed decision diagram (PDF)](flightcollapse_logic_v0.6.3.pdf) ·
[HTML version](flightcollapse_logic_v0.6.3.html) ·
[Five-step diagram (SVG)](flightcollapse_algorithm_distilled.svg)

1. Admit reads through one set of alignment gates.
2. Build a junction catalogue, snapping junctions to annotated sites, before
   building any chain.
3. Curate novel junctions by molecule and read support, splice motif, share of
   each splice site, template-switch repeats and a calibrated local FDR.
4. Group reads by exact curated chain. Resolve 5′-truncated suffixes toward the
   longest supported chain unless independent start-site evidence supports an
   alternative start.
5. Cluster 3′ ends by molecule-weighted peak, using non-templated tail
   evidence. An annotated end may refine a nearby observed end but cannot
   create a distant one.
6. Process unspliced reads on a separate track.
7. In the second pass, judge mono-exonic models against their gene's exon structure,
   and hold `end3_novel` models to the terminal evidence tiers.
8. Final consolidation: merge same-chain 3′ variants within the tolerance and
   fold contiguous sub-chain fragments into their container.

Each contig is processed independently. Model IDs, read assignments and
the matrix are assembled in contig order.

## Categories and SQANTI3/Pigeon

Pigeon and SQANTI3 classify finished models relative to the reference.
FlightCollapse records categories and end evidence during model building,
so this mapping is approximate. For a direct comparison, run Pigeon on the
FlightCollapse GFF and join the two tables by transcript ID.

| Pigeon/SQANTI3 | FlightCollapse | Meaning in FlightCollapse |
|---|---|---|
| FSM | `FSM` | Chain and both ends match one annotated transcript within tolerance. |
| FSM | `end3_annotated` | The chain matches one transcript; the 3′ end matches an annotated end of another isoform. |
| FSM | `end3_novel` | Annotated chain with a new 3′ end that passed the terminal evidence tiers. |
| FSM | `end3_unresolved` | Annotated chain with a displaced 3′ end lacking evidence. Not emitted by default. |
| FSM | `end5_alt` / `end5_extended` | Annotated chain starting at an alternative annotated TSS, or extending beyond the annotated starts. |
| ISM | usually merged; `end5_novel` if kept | A 5′-truncated suffix is merged into its parent. When a CAGE peak supports its start, it is kept as `end5_novel`. FlightCollapse has no general ISM category. |
| NIC | `NIC`, sometimes `NNC` | `NIC` requires every donor–acceptor pair to be annotated. A new pairing of known sites is `NNC` in FlightCollapse but can be NIC in SQANTI3. |
| NNC | `NNC` | At least one junction is novel after curation. |
| FSM / NIC / NNC with a retained intron | `IR` | Reference-like chain with one or more introns read through. |
| several | `READTHROUGH` | The 3′ end continues past the annotated gene end. |
| FSM, genic, genic-intron | `monoexon_3UTR` / `monoexon_internal` | Unspliced models in a known locus. Internal models need poly(A) evidence. |
| intergenic | `monoexon_intergenic` | Unspliced model outside annotated genes, with poly(A) evidence and ≥10 reads. |
| — | `INFERRED` | A gene's best-supported isoform, recorded in place of a mono-exonic fragment that the gene's structure rules out. Marked `INFERRED` and `HYPOTHETICAL`, with `inferred=1`. |

Useful `models.tsv` columns: `category`, `parent_transcript`,
`associated_transcript`, `dist_to_ref_tss`, `dist_to_ref_tts`, `end3_from`,
`tss_evidence_source`, `exact_chain_frac`, `three_prime_dispersion`,
`structural_diff` and `flags`.

## Tests

```bash
git clone --branch v0.6.3 https://github.com/irinakhven/flightcollapse.git
cd flightcollapse
python -m venv .venv
source .venv/bin/activate
python -m pip install -e ".[test]"
python -m pytest -q
```

For earlier releases, see the [changelog](../CHANGELOG.md),
[version history](VERSION_HISTORY.md) and [0.1.18 technical notes](TECHNICAL_NOTES.md).
