# SIRV reads and benchmarks

These interactive views extend Fig. 2 and Extended Data Fig. 3 of the
FLIGHT-seq paper. The links open the original public views on Claude.
The three benchmark dashboards also run offline.

## BD144 HEK293T libraries

BD144_kin, BD144_HM and BD144_ND are three libraries prepared from the
same HEK293T cDNA. Their benchmark uses FlightCollapse 0.5.1 models and
0.6.0 consolidation. See [settings for 0.6.3](../PAPER.md#reproducing-the-bd144-comparison).

| View | What to look for |
| --- | --- |
| [Read browser](https://claude.ai/artifact/Ag9bS5cmB5zYLQB3NpPzrj) | Choose BD144_kin and SIRV5 to compare individual alignments, reference transcripts and caller models at the locus shown in Extended Data Fig. 3c. |
| [Collapse benchmark](https://claude.ai/artifact/8vcRxQmtg7jg5VaoNpwAKM) | Switch between the full annotation and no annotation to compare caller precision and recall. When you select all samples, the plots show all three libraries and the top summary still describes BD144_kin. |
| [Hold-out benchmark](https://claude.ai/artifact/LH53CpxKYyMwK4L5QWZcHq) | Inspect the 14, 13 and 12 transcripts hidden in the three folds. Each of the 39 targets was tested in each of the three libraries. |

### Conventional SIRVs

The scores below are means of the three library scores for 69 conventional
SIRVs at native model support. An exact model must match every splice
junction within 5 bp and both transcript ends within 50 bp. The 3′ tolerance
in the table controls consolidation before scoring.

| Annotation | 3′ tolerance | Precision | Recall | F1 |
| --- | ---: | ---: | ---: | ---: |
| Full | 200 bp | 0.80 | 0.87 | 0.83 |
| Full | 500 bp | 0.87 | 0.87 | 0.87 |
| None | 200 bp | 0.70 | 0.84 | 0.77 |
| None | 500 bp | 0.81 | 0.84 | 0.83 |

In the hold-out test, FlightCollapse recovered 111 of the 117 hidden
transcript–library pairs at each tolerance.

## Retinal organoids and retina nuclei

The [read browser](https://claude.ai/artifact/BBdakeTEEgugM3DbApXbnN)
shows alignments and models for nine libraries. The
[platform benchmark](https://claude.ai/artifact/XHn5g1TeFhwUGbSNQ4bXMv)
compares callers, including FlightCollapse 0.6.3, at original depth and
after subsampling each 10x library to 285,873 selected SIRV reads.

Choose **w28 organoids** or **w38 organoids** under **Libraries in view**
to examine libraries at the same developmental stage. The initial view
also includes retina nuclei and a week 20 library with no FLIGHT-seq match.

| Material | FLIGHT-seq | 10x |
| --- | --- | --- |
| Week 28 retinal organoids | BD206a, BD207a, BD208a | Lib1471 |
| Week 38 retinal organoids | BD209c | Lib1472 |
| Week 20 retinal organoids | — | Lib1450 |
| D29 human retina nuclei | BD186a | 1419 |

**Fig. 2g and Extended Data Fig. 3f use two standard-chemistry pairs.**
Choose individual libraries to inspect BD206a and Lib1471 at week 28,
or BD209c and Lib1472 at week 38. The week 28 group also includes BD207a
and BD208a, which used different reverse transcription conditions.

**The depth controls differ.** Fig. 2g subsampled each 10x library to
299,720 reads, the rounded median for the two paired FLIGHT-seq libraries.
The extended dashboard uses the median for all five FLIGHT-seq libraries
(285,873). Selecting a subset in the dashboard changes the libraries
displayed and retains the original subsampling depth.

The platform dashboard uses a 50 bp end tolerance for exact **models**
and for the **read fidelity by length** plot. The overall read summary
combines reads with both ends within 50 bp and those within 100 bp only.

## Offline benchmarks

Download and extract the [v0.6.3 source archive](https://github.com/irinakhven/flightcollapse/archive/refs/tags/v0.6.3.zip).
Open any of the following files from `docs/sirv/` in a browser. Keep
`d3.v7.min.js` in the same folder.

- [BD144 collapse benchmark](bd144-collapse.html)
- [BD144 hold-out benchmark](bd144-holdout.html)
- [Retina and organoid platform benchmark](retina-organoid-benchmark.html)

The HTML files contain aggregate results and use [D3 7.9.0](https://github.com/d3/d3/tree/v7.9.0)
under its [ISC licence](D3-LICENSE.txt). The two online read browsers
show a sample of alignments for each contig alongside full counts. Rare
classes are oversampled for display. Use the full counts to estimate
frequencies. Individual read records and the Lexogen reference FASTA are
excluded from this software repository.
