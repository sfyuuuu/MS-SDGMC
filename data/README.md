# Benchmark data

Place the benchmark MAT files in this directory using the filenames below.

| File | Samples | Views | Feature field | Label field | Source |
| --- | ---: | ---: | --- | --- | --- |
| `BBC.mat` | 685 | 4 | `data` | `truelabel` | GMC benchmark collection |
| `WebKB.mat` | 1051 | 2 | `X` | `Y` | Exact MAT-file source pending |
| `NGs.mat` | 500 | 3 | `data` | `truelabel` | GMC benchmark collection |
| `Mfeat.mat` | 2000 | 6 | `data` | `truelabel` | GMC benchmark collection |
| `HW2sources.mat` | 2000 | 2 | `data` | `truelabel` | GMC benchmark collection |
| `Hdigit.mat` | 10000 | 2 | `data` | `truelabel` | GMC benchmark collection |
| `ORL.mat` | 400 | 3 | `fea` | `gt` | GMC benchmark collection |

The six files marked as GMC match the corresponding files in the local GMC
distribution. The [GMC dataset directory](https://github.com/cshaowang/gmc/tree/master/Dataset)
is a reference for those files. Use the 1051-sample WebKB variant listed here
for these experiments. The redistribution terms for the packaged MAT files
remain to be verified.

## Custom MAT files

Store the features in `X`, `data`, or `fea`, preferably as a cell array with one
numeric matrix per view. Store the ground-truth label vector in `truelabel`,
`Y`, `gnd`, `gt`, `label`, or `labels`. When labels are stored as a cell
array, the loader uses its first cell.

Keep the same sample order in every view and in the labels. The loader uses
the length of the label vector to orient each view with samples in columns.
For square matrices, store samples in columns.
