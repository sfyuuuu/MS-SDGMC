function [acc, nmi, ari] = clustering_metrics(truth, labels)
%CLUSTERING_METRICS Return ACC, NMI, and ARI as percentages.
[~, ~, trueIndices] = unique(truth(:));
[~, ~, predictedIndices] = unique(labels(:));
n = numel(truth);
counts = accumarray([trueIndices, predictedIndices], 1);
padded = zeros(max(size(counts)));
padded(1:size(counts, 1), 1:size(counts, 2)) = counts;
[~, cost] = hungarian(-padded);
acc = -100 * cost / n;

rowCounts = sum(counts, 2);
columnCounts = sum(counts, 1);
p = rowCounts / n;
q = columnCounts / n;
joint = counts(counts > 0) / n;
hx = -sum(p .* log2(p));
hy = -sum(q .* log2(q));
hxy = -sum(joint .* log2(joint));
nmi = 200 * (hx + hy - hxy) / (hx + hy + eps);

pairs = @(x) sum(x(:) .* (x(:) - 1)) / 2;
truePairs = pairs(rowCounts);
predictedPairs = pairs(columnCounts);
expected = truePairs * predictedPairs / pairs(n);
denominator = (truePairs + predictedPairs) / 2 - expected;
ari = 0;
if abs(denominator) >= eps
    ari = 100 * (pairs(counts) - expected) / denominator;
end
end
