# FlightCollapse

FlightCollapse builds transcript models from aligned single-cell long reads.
It groups reads by splice junctions, resolves truncated transcripts and
distinguishes alternative ends. A reference annotation helps refine and name
the models. The splice chains come from the reads.

## Install

FlightCollapse 0.6.3 requires Python 3.9 or later. This command uses Git.

```bash
python -m pip install "flightcollapse @ git+https://github.com/irinakhven/flightcollapse.git@v0.6.3"
flightcollapse --version
```

## Run one library

Use a coordinate-sorted, indexed BAM of deduplicated reads with the 3′ soft
clips intact. The annotation and indexed genome FASTA must use the same assembly.

```bash
flightcollapse run \
  -b reads.bam -g annotation.gtf -f genome.fa \
  -u barcodes.tsv --set molecules.umi_hamming=0 \
  -o results -p sample
```

Supply `read_name`, `cell_barcode` and `umi` in the tab-separated barcode file
to get a cell-by-transcript count matrix. Omit `-u barcodes.tsv` if no table
is available. Start with `results/sample.gtf` for the models and
`results/sample.qc.md` for read counts and quality checks.

[Run guide and pooled catalogues](docs/USAGE.md) · [Algorithm diagram](docs/flightcollapse_logic_v0.6.3.pdf) · [Paper settings by version](docs/PAPER.md)

## SIRV spike-ins

Explore the reads and caller results behind Fig. 2 and Extended Data Fig. 3.

| Libraries | Interactive views |
| --- | --- |
| BD144 HEK293T | [Read browser](https://claude.ai/artifact/Ag9bS5cmB5zYLQB3NpPzrj) · [Collapse benchmark](https://claude.ai/artifact/8vcRxQmtg7jg5VaoNpwAKM) · [Hold-out benchmark](https://claude.ai/artifact/LH53CpxKYyMwK4L5QWZcHq) |
| Retinal organoids and retina nuclei, FLIGHT-seq vs 10x | [Read browser](https://claude.ai/artifact/BBdakeTEEgugM3DbApXbnN) · [Platform benchmark](https://claude.ai/artifact/XHn5g1TeFhwUGbSNQ4bXMv) |

See the [SIRV guide](docs/sirv/README.md) for matched samples, scoring and offline benchmarks.

## Citation

Khven, I. (2026). *FlightCollapse* (v0.6.3) [Computer software]. Zenodo.
[10.5281/zenodo.25417801](https://doi.org/10.5281/zenodo.25417801)

[Software citation](CITATION.cff) · [Release history](CHANGELOG.md) · [MIT licence](LICENSE)
