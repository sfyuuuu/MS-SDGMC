function run_benchmarks(datasetNames, repeats, seed)
%RUN_BENCHMARKS Run MS-SDGMC on MAT files in the data directory.
%   RUN_BENCHMARKS runs the seven benchmark datasets once with seed 0.
%   RUN_BENCHMARKS(DATASETNAMES, REPEATS, SEED) selects the datasets and
%   randomization settings. Use dataset names without the .mat extension.
if nargin < 1
    datasetNames = ["BBC", "WebKB", "NGs", "Mfeat", "HW2sources", "Hdigit", "ORL"];
end
if nargin < 2
    repeats = 1;
end
if nargin < 3
    seed = 0;
end
datasetNames = string(datasetNames);
validateattributes(datasetNames, {'string'}, {'vector', 'nonempty'});
if any(ismissing(datasetNames) | strlength(datasetNames) == 0)
    error('MS_SDGMC:InvalidDatasetName', 'Dataset names must be nonempty.');
end
validateattributes(repeats, {'numeric'}, {'scalar', 'real', 'finite', 'integer', 'positive'});
validateattributes(seed, {'numeric'}, {'scalar', 'real', 'finite', 'integer', 'nonnegative', '<=', 2^32 - 1});

previousRng = rng;
restoreRng = onCleanup(@() rng(previousRng));
rng(seed, 'twister');

root = fileparts(mfilename('fullpath'));
dropoutRate = 0.1;
lockWindow = 15;
normalizeSamples = true;
minClusters = 2;
maxClusterLimit = 60;
fprintf('MS-SDGMC | dropout=%.2f | lock window=%d | repeats=%d | seed=%d\n', ...
    dropoutRate, lockWindow, repeats, seed);

for dataset = reshape(datasetNames, 1, [])
    file = fullfile(root, 'data', dataset + ".mat");
    [views, truth] = load_benchmark(file);
    sampleCount = size(views{1}, 2);
    trueCount = numel(unique(truth));
    maxClusters = min(maxClusterLimit, sampleCount - 1);
    fprintf('\n%s | samples=%d | views=%d | true c=%d | search=[%d,%d]\n', ...
        dataset, sampleCount, numel(views), trueCount, minClusters, maxClusters);

    counts = zeros(repeats, 1);
    metrics = zeros(repeats, 3);
    for trial = 1:repeats
        [labels, trace] = MS_SDGMC( ...
            views, minClusters, maxClusters, dropoutRate, ...
            normalizeSamples, lockWindow);
        counts(trial) = numel(unique(labels));
        [acc, nmi, ari] = clustering_metrics(truth, labels);
        metrics(trial, :) = [acc, nmi, ari];
        fprintf('  Run %d/%d | spectral c=%d | output c=%d | ACC=%.2f%% | NMI=%.2f%% | ARI=%.2f%%\n', ...
            trial, repeats, trace(end), counts(trial), acc, nmi, ari);
    end

    average = mean(metrics, 1);
    deviation = std(metrics, 0, 1);
    fprintf('  ACC %.2f +/- %.2f%% | NMI %.2f +/- %.2f%% | ARI %.2f +/- %.2f%%\n', ...
        average(1), deviation(1), average(2), deviation(2), average(3), deviation(3));
    fprintf('  Exact recovery %d/%d | count MAE %.2f\n', ...
        nnz(counts == trueCount), repeats, mean(abs(counts - trueCount)));
end
end
