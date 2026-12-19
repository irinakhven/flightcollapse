# flightcollapse 0.6.0

Two post-hoc rules, from the SIRV Set 4 benchmark on BD144_kin. Nothing about
how models are *built* changed: same reads, same junction curation, same suffix
resolution, same 3'-peak clustering, same second pass. `--no-posthoc` reproduces
0.5.1 output exactly.

## Added

`src/flightcollapse/posthoc.py` — final per-contig consolidation, run as step 8b
after the second pass and **before** read bookkeeping, so `group.txt`,
`read_stat`, the abundance tables and the molecule matrix all describe the
catalogue that is actually written. The order inside the step is fixed: 3'
consolidation, then the fragment filter, so the ratio in the second rule is
tested on consolidated counts. Support means `n_mols` where positive, else
`n_reads`.

**Rule 1 — same-chain 3' consolidation.** Models are partitioned by contig,
strand and *exact* intron chain; nothing is ever compared across a partition, so
the rule cannot merge two splice structures. Within a partition the
representative is chosen by annotated 3' end > support > transcript length >
start, and absorbs every model whose 5' end is within `end5_window` and whose 3'
end is within `end3_tolerance` **of it**. Anchoring to the representative rather
than chaining pairwise bounds every cluster at the tolerance. Absorbed models'
reads move to the representative and molecules are recounted from them.
INFERRED models are untouched.

**Rule 2 — reference-free sub-chain (fragment) filter.** A model is removed when
its ordered intron chain is a contiguous sub-chain of a longer model on the same
contig and strand (junctions within `subchain_fuzzy`), its terminal exons lie
inside the matching exons of that model (within `subchain_terminal_slack`, so an
alternative first exon starting in an upstream intron is kept), and that model
carries at least `subchain_ratio` x its support. A mono-exonic model is a
fragment when it lies inside one exon of such a model. `protected_categories`
(FSM) is never removed; INFERRED is neither removed nor used as a container.
Decisions are taken in one pass on pre-filter supports; a container that is
itself removed resolves to the final survivor. Reads fold into the surviving
container, or become unassigned and are counted when `fold_reads` is off.

Also: `{prefix}.posthoc.tsv` audit (one row per removal, with the index *and*
id of the model it went into), a `posthoc` block in `qc.json`, posthoc counters
in `read_accounting`, and `posthoc_end3_absorbed` / `posthoc_fragments_absorbed`
in surviving models' evidence.

## Parameters (config section `posthoc`)

| key | default | notes |
|---|---|---|
| `enabled` | `true` | `--no-posthoc` turns both rules off |
| `end3_tolerance` | **500** | `--end3-tolerance BP`; 0 = identical 3' ends only; < 0 disables rule 1 |
| `end5_window` | 100 | a guard, not a knob; must be >= 0 |
| `subchain_filter` | `true` | `--no-subchain-filter` |
| `subchain_ratio` | 2.0 | `--subchain-ratio X`; validated >= 1 |
| `subchain_fuzzy` | 5 | validated >= 0 |
| `subchain_terminal_slack` | 50 | validated >= 0 |
| `protected_categories` | `["FSM"]` | |
| `fold_reads` | `true` | |
| `write_audit` | `true` | |

## Evidence

SIRV Set 4, BD144_kin, 69 conventional SIRVs. Exact match = junctions +/- 5 bp,
ends +/- 50 bp. Values are precision / recall / F1, both rules applied.

| arm | read filter | N = 0 | N = 200 | **N = 500** | N = 1000 |
|---|---|---|---|---|---|
| no annotation | none | 0.54 / 0.84 / 0.66 | 0.73 / 0.84 / 0.78 | **0.82 / 0.84 / 0.83** | 0.86 / 0.83 / 0.84 |
| no annotation | >= 50 reads | 0.76 / 0.84 / 0.80 | 0.83 / 0.84 / 0.83 | **0.88 / 0.84 / 0.86** | 0.89 / 0.83 / 0.86 |
| reference | none | 0.74 / 0.87 / 0.80 | 0.80 / 0.87 / 0.83 | **0.86 / 0.87 / 0.86** | 0.92 / 0.87 / 0.90 |
| reference | >= 50 reads | 0.87 / 0.87 / 0.87 | 0.92 / 0.87 / 0.90 | **0.94 / 0.87 / 0.90** | 0.94 / 0.87 / 0.90 |

The same run with neither rule scores 0.28 / 0.84 / 0.42 without annotation, so
the fragment filter alone (N = 0) is worth 26 points of precision at no cost in
recall. N = 500 is the largest tolerance that loses no recall in either arm; at
N = 1000 the annotation-free arm gives up one true model.

Other annotation-free callers on the same data: IsoQuant 0.89 / 0.67 / 0.76,
FLAIR transcriptome mode 0.53 / 0.86 / 0.65 (0.69 / 0.86 / 0.77 at >= 50 reads),
Bambu 1.00 / 0.25 / 0.40.

**BD144_HM and BD144_ND have not confirmed these defaults yet.** The release
ships 500 on BD144_kin alone; the SIRV benchmark reports N in {0, 50, 100, 200,
300, 500, 750, 1000, 2000} for all three, and the default is a one-line change
in `PosthocParams` if the other two disagree.

## Changed from the handed-over reference implementation

- **`end3_tolerance` default is 500, not 200**, with the evidence table above in
  the config docstring, the CLI help, the README and the technical notes.
- **Both rules are indexed instead of quadratic.** The fragment search looked
  every model up against every other model on the contig, which is 88x slower at
  1,800 models on one synthetic contig and widens quadratically: about 25 s per
  contig at 9,000 models, roughly 20 minutes per sample across a genome, on a
  stage meant to tidy the output. It now looks a candidate's first intron up in
  a positional index; mono-exonic candidates go through an exon index with a
  running-maximum end. The 3' rule bisects a position-sorted view of each
  partition instead of scanning it. The per-survivor fragment tally was also
  quadratic and is now a single pass.
- **Read tallies survive a recount.** `_move_reads` returns the count it folded
  in from a source with no read-index array, because `_recount` sets `n_reads`
  from the index array and would otherwise discard it.
- **The audit's `into_model_id` is always present**, defaulted at build time
  rather than left to the writer.
- **Container choice is explicitly deterministic** (best support, then leftmost,
  then longest) rather than depending on list order.
- `_genomic_introns` is computed once per model per rule instead of per
  comparison, and its docstring says why `TranscriptModel.chain` is not used:
  the chain runs in transcript orientation and so is reversed on the minus
  strand, which would silently break the sub-chain test there.

## Changed

- Three first-pass tests (`test_pipeline`, `test_promotion`,
  `test_terminal_score_independence`) pin `posthoc.enabled = False`, as they
  already pinned the second pass. They test first-pass mono-exon behaviour, and
  the new filter correctly folds that simulated fragment into its container.
  Only the first of the three was pinned in the handed-over tree, which is why
  it reported 419 passing with 2 failures outstanding.

## Tests

`tests/test_posthoc.py` — 29 tests. Beyond the handoff list:

- the indexed filter is checked against the literal all-pairs definition of the
  rule on 40 randomised catalogues built from truncations, alternative first
  exons, exon skips and mono-exons;
- the two rules are shown to run in the documented order, by a fixture where the
  fragment survives if they do not;
- `--no-posthoc` is shown byte-identical to physically bypassing step 8b,
  comparing decompressed content so a `.gz` header timestamp cannot make it pass
  or fail by accident;
- every downstream table is shown to name only surviving models, and every audit
  row to point at a model that is in the catalogue.

Suite: 431 passed, 10 skipped.

Cross-version check, outside the suite: 0.5.1 and 0.6.0 `--no-posthoc` run over
the same simulated dataset produce all fifteen output files identical — twelve
byte for byte, and the three gzipped ones byte for byte after decompression,
the containers differing only in the wall clock gzip writes into its header.

---

# flightcollapse 0.6.1

## Fixed

- `posthoc.filter_subchains` indexed candidate containers on `(strand, position
  bucket)` without the contig. `_is_fragment_of` rejects a cross-contig pair, so
  the definition was always right; the index was not. The pipeline calls the
  filter once per contig, so **no 0.6.0 run is affected** — every model it saw
  was already on one contig. It bites the moment the function is called on a
  whole catalogue at once, which is exactly what the 3' tolerance sweep does:
  two contigs share coordinates, and a chr2 model would have been offered as the
  container for an identically placed chr1 one. Now keyed on
  `(contig, strand, bucket)`, with the exon index likewise.
  `tests/test_posthoc.py::test_a_fragment_never_crosses_a_contig` pins it, and
  checks the same pair on one contig is still removed so the guard is not a
  blanket refusal.

Suite: 432 passed, 10 skipped.

## Not changed

Rules, defaults, outputs and the audit are identical to 0.6.0. A 0.6.0 run and a
0.6.1 run of the same sample produce the same catalogue.

---

# flightcollapse 0.6.2

## Added

- `posthoc.end5_window` accepts a **negative** value, which removes the 5' guard
  from the 3' rule entirely: same contig, same strand, same exact intron chain
  and 3' ends within `end3_tolerance` becomes the whole of rule 1, and the 5'
  end is left to the sub-chain filter. CLI: `--end5-window BP`.

  This is a real choice rather than a loosening, and the docstring says so. The
  sub-chain filter only ever compares a model whose chain is a STRICT sub-chain
  of another, so it never sees two models that share a chain exactly — with the
  guard off, two identical chains differing only in where transcription started
  merge, alternative TSS included. With the guard on, a 5'-truncated copy of a
  model never merges either, because it shares that model's chain exactly and so
  is invisible to the filter as well. The guard decides which of those two you
  would rather have.

  `validate()` rejects a negative `end5_window` together with
  `subchain_filter = false`: nothing would be looking at the 5' end at all.

Defaults are unchanged — `end5_window` is still 100.

Suite: 434 passed, 10 skipped.
