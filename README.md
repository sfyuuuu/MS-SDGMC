# MS-SDGMC

MS-SDGMC is a MATLAB implementation of graph-based multi-view clustering with
cluster-count estimation. It learns a consensus graph from multiple views and
estimates the cluster count within a user-specified range.

## Requirements

- MATLAB (tested with R2024b)
- Statistics and Machine Learning Toolbox for the `kmeans` fallback

## Quick start

Run the demo from the repository root in MATLAB.

```matlab
demo_MS_SDGMC
```

The demo uses NGs, a 500-sample dataset with three views. It prints the estimated
spectral cluster count, the number of returned clusters, and ACC, NMI, and ARI
as percentages.

## Benchmark experiments

```matlab
run_benchmarks
run_benchmarks(["NGs", "ORL"], 3, 42)
```

The first command runs BBC, WebKB, NGs, Mfeat, HW2sources, Hdigit, and ORL once
each with seed `0`. The second command runs three trials per selected dataset
with seed `42`. Dataset names use the filenames in `data/` without the `.mat`
extension. Each invocation seeds MATLAB's random stream once and restores the
caller's RNG state when it exits.

The benchmark uses a dropout rate of `0.1`, a lock window of `15` iterations,
per-sample normalization, and a cluster-count search range from `2` to
`min(60, sampleCount - 1)`. It reports the mean and standard deviation of each
metric, the number of trials that recover the true cluster count, and the mean
absolute cluster-count error. The method stores dense sample-by-sample
matrices, so larger benchmarks such as Hdigit require more memory and time.

## Use your own data

`MS_SDGMC.m` is the main algorithm function. Add the repository root to the
MATLAB path or set it as the current folder. Prepare `views` as a cell array of
numeric feature matrices with samples in columns and the same sample order in
every view. Each view may have a different number of features. Use at least
four samples.

```matlab
[labels, clusterCountTrace] = MS_SDGMC(views, 2, 20, 0.1, true, 15);
```

Use a valid search range for your sample count. The arguments after `views`
are the lower and upper cluster-count bounds, the dropout rate, the
normalization flag, and the lock window. `labels` contains one cluster
assignment per sample. `clusterCountTrace` contains the spectral cluster-count
estimate at each iteration.

Ground-truth labels are used for benchmark evaluation. To run the benchmark
with your own labeled MAT file, place it in `data/` and pass its name to
`run_benchmarks`. See the [data format and sources](data/README.md).

## Citation and license

Please cite the accompanying MS-SDGMC paper if you use this implementation.
The public paper link and citation details are pending.

See [LICENSE](LICENSE) for the current licensing status. The assignment helper
in `private/hungarian.m` retains its original attribution to Niclas Börlin.
