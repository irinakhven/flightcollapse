# FlightCollapse versions in the FLIGHT-seq paper

Use [v0.6.3](https://github.com/irinakhven/flightcollapse/tree/v0.6.3) for
the single-library and pooled organoid catalogues, the mouse brain library
and the FLIGHT-seq versus 10x SIRV comparison. Two earlier analyses used
different versions. The tags below preserve the software as it was run.

| Analysis | Version used | Settings for 0.6.3 |
| --- | --- | --- |
| Individual organoid libraries | 0.6.3 | Use the [single-library command](USAGE.md#one-library) with the default 200 bp 3′ tolerance and no 5′ window. |
| Pooled organoid catalogues | 0.6.3 | [Disable native 3′ filtering](USAGE.md#pooled-catalogues) before applying the external 3′ and stage filters. |
| Mouse brain, BD113 control | 0.6.3 | Set `--end3-tolerance 500 --end5-window -1 --subchain-ratio 2`. |
| Fig. 2c,e and Extended Data Fig. 3c,e, BD144 SIRVs | [0.5.1](https://github.com/irinakhven/flightcollapse/tree/v0.5.1) models with [0.6.0](https://github.com/irinakhven/flightcollapse/tree/v0.6.0) consolidation | Set `--end5-window 100` and use `--end3-tolerance 200` or `--end3-tolerance 500` for the corresponding comparison. |
| Fig. 2d,f, genome-wide reproducibility in BD144 | [0.6.2](https://github.com/irinakhven/flightcollapse/tree/v0.6.2) | The settings used in the paper match the 0.6.3 defaults of 200 bp, no 5′ window and a twofold sub-chain threshold. |
| Fig. 2g, retinal organoid SIRVs | 0.6.3 | Use 200 or 500 bp for the 3′ tolerance. See the [sample groups and scoring rules](sirv/README.md#retinal-organoids-and-retina-nuclei). |

## Reproducing the BD144 comparison

FlightCollapse 0.6.0 added consolidation after model building. Applying the
0.6.3 consolidation with the original 100 bp 5′ window to the same 0.5.1
models reproduces the 0.6.0 benchmark. The 5′ window is off by default in
0.6.3. Leaving it off adds one model in the annotation-free BD144_ND run at
each of the two 3′ tolerances. Recall is unchanged. The other ten comparisons
and all 18 hold-out comparisons agree.

The [standard benchmark results](sirv/compare_060_063.tsv) and
[hold-out results](sirv/holdout_060_063.tsv) give per-library values.
See the [version history](VERSION_HISTORY.md) and [changelog](../CHANGELOG.md)
for changes between releases.

## Checking the installed version

```bash
flightcollapse --version
flightcollapse config
```

Use `flightcollapse config` to check parameter defaults. The 0.6.3
`run --help` text still lists the earlier values for `--end3-tolerance`
and `--end5-window`. The effective defaults are 200 and −1 (off).
