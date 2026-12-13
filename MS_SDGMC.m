function [y, c_trace] = MS_SDGMC(X, c_min, c_max, dropout_rate, normData, T_lock)

% Parameters and initialization
if ~iscell(X)
    X = {X};
end

NITER = 30;
K_default = 15;

gamma = 1e-4;
gamma_max = 10;
rho_gamma = 0.2;

mu = 0.1;
rho_mu = 1.2;
mu_max = 1e6;

is_locked = false;

m = length(X);
num = size(X{1}, 2);

for v = 1:m
    if size(X{v}, 2) ~= num
        error('All views must have the same number of samples.');
    end
end

if num < 4
    error('Too few samples for graph construction.');
end

K = min(K_default, num - 2);

c_min = max(1, round(c_min));
c_max = min(num - 1, round(c_max));

if c_min > c_max
    error('Invalid search range: c_min > c_max.');
end

dropout_rate = max(0, min(dropout_rate, 0.95));

c_curr = c_min;
c_final = 0;

c_trace = nan(1, NITER);

% Sample normalization
if normData == 1
    for v = 1:m
        for j = 1:num
            normItem = std(X{v}(:, j));
            if normItem == 0
                normItem = eps;
            end
            X{v}(:, j) = (X{v}(:, j) - mean(X{v}(:, j))) / normItem;
        end
    end
end

% Initial view graphs
S0 = cell(1, m);
idxx = cell(1, m);
ed = cell(1, m);

for v = 1:m
    ed{v} = L2_distance_1(X{v}, X{v});
    [~, idxx{v}] = sort(ed{v}, 2);

    S0{v} = InitializeSIGs_Simple(ed{v}, idxx{v}, K);
end

% Initial consensus graph and view weights
U = zeros(num, num);

for v = 1:m
    U = U + S0{v};
end

U = U / m;

for i = 1:num
    U(i, :) = ProjectSimplex(U(i, :));
end

U_prev = U;
w = ones(1, m) / m;

for iter = 1:NITER

    % View graphs with candidate dropout
    for v = 1:m
        S0{v} = zeros(num, num);

        n_drop = floor(num * dropout_rate);
        is_dropped = false(1, num);

        if n_drop > 0
            drop_idx = randperm(num, n_drop);
            is_dropped(drop_idx) = true;
        end

        for i = 1:num
            candidates = idxx{v}(i, 2:end);

            valid_id = candidates(~is_dropped(candidates));

            if length(valid_id) < K + 1
                fallback = setdiff(candidates, valid_id, 'stable');
                need = K + 1 - length(valid_id);

                if length(fallback) < need
                    error('Insufficient fallback candidates. Please reduce K.');
                end

                valid_id = [valid_id, fallback(1:need)];
            end

            id = valid_id(1:K+1);
            di = ed{v}(i, id);

            numerator = di(K+1) - di + ...
                2 * w(v) * U(i, id(:)) - ...
                2 * w(v) * U(i, id(K+1));

            denominator1 = K * di(K+1) - sum(di(1:K));
            denominator2 = 2 * w(v) * sum(U(i, id(1:K))) - ...
                2 * K * w(v) * U(i, id(K+1));

            denom = denominator1 + denominator2;

            if abs(denom) < eps
                rowVals = ones(1, K) / K;
            else
                val = numerator / denom;
                rowVals = max(val(1:K), 0);

                if sum(rowVals) <= eps
                    rowVals = ones(1, K) / K;
                else
                    rowVals = rowVals / sum(rowVals);
                end
            end

            S0{v}(i, id(1:K)) = rowVals;
        end
    end

    % IRLS view weights
    for v = 1:m
        distUS = norm(U - S0{v}, 'fro');
        w(v) = 1 / (2 * distUS + eps);
    end

    % Cluster count and spectral embedding
    sU = (U + U') / 2;
    sU(1:num+1:end) = 0;

    D = diag(sum(sU, 2));
    L = D - sU;
    L = (L + L') / 2;

    if ~is_locked
        c_estimated = EstimateC_Eigengap(L, c_min, c_max);
        c_trace(iter) = c_estimated;

        if iter >= T_lock && ...
                all(c_trace(iter-T_lock+1:iter) == c_estimated)
            is_locked = true;
            c_final = c_estimated;
            c_curr = c_final;
        else
            c_curr = c_estimated;
        end
    else
        c_curr = c_final;
        c_trace(iter) = c_curr;
    end

    try
        opts.disp = 0;
        opts.tol = 1e-4;

        if c_curr < num
            [F, ~] = eigs(L, c_curr, 'sa', opts);
        else
            [eig_vec, val_D] = eig(full(L));
            [~, ind] = sort(real(diag(val_D)), 'ascend');
            F = eig_vec(:, ind(1:c_curr));
        end
    catch
        [eig_vec, val_D] = eig(full(L));
        [~, ind] = sort(real(diag(val_D)), 'ascend');
        F = eig_vec(:, ind(1:c_curr));
    end

    % Consensus graph with proximal momentum
    dist_F = L2_distance_1(F', F');

    Term_Data = zeros(num, num);
    for v = 1:m
        Term_Data = Term_Data + w(v) * S0{v};
    end
    Term_Data = 2 * Term_Data;

    Term_Prox = mu * U_prev;
    Term_Rank = 0.5 * gamma * dist_F;
    denom = 2 * sum(w) + mu;

    U_raw = (Term_Data + Term_Prox - Term_Rank) / denom;

    U = zeros(num, num);
    for i = 1:num
        U(i, :) = ProjectSimplex(U_raw(i, :));
    end

    % Stopping rule and coefficient updates
    diff_U = norm(U - U_prev, 'fro') / (norm(U_prev, 'fro') + eps);
    U_prev = U;

    if is_locked && diff_U < 1e-5 && iter > 15
        break;
    end

    gamma = min(gamma * (1 + rho_gamma), gamma_max);
    mu = min(mu * rho_mu, mu_max);
end

c_trace = c_trace(1:iter);

% Final labels
if c_final == 0
    c_final = c_curr;
end

sU = (U + U') / 2;
sU(1:num+1:end) = 0;
sU(sU < 1e-12) = 0;

try
    if exist('graph', 'file') == 2
        G_graph = graph(sparse(sU));
        y = conncomp(G_graph);
        y = y(:);
        clusternum = max(y);
    else
        [clusternum, y] = graphconncomp(sparse(sU));
        y = y(:);
    end
catch
    clusternum = 0;
    y = [];
end

if isempty(y) || clusternum ~= c_final
    try
        y = kmeans(F, c_final, ...
            'Replicates', 20, ...
            'MaxIter', 200, ...
            'Display', 'off');
    catch
        F(isnan(F)) = 0;
        F(isinf(F)) = 0;

        y = kmeans(F, c_final, ...
            'Replicates', 20, ...
            'MaxIter', 200, ...
            'Display', 'off');
    end
end

y = y(:);

end

function S = InitializeSIGs_Simple(distMatrix, sortedIdx, K)

num = size(distMatrix, 1);
S = zeros(num, num);

for i = 1:num
    id = sortedIdx(i, 2:K+2);
    di = distMatrix(i, id);

    numerator = di(K+1) - di;
    denominator = K * di(K+1) - sum(di(1:K));

    if abs(denominator) < eps
        rowVals = ones(1, K) / K;
    else
        val = numerator / denominator;
        rowVals = max(val(1:K), 0);

        if sum(rowVals) <= eps
            rowVals = ones(1, K) / K;
        else
            rowVals = rowVals / sum(rowVals);
        end
    end

    S(i, id(1:K)) = rowVals;
end

end

function c_est = EstimateC_Eigengap(L, c_min, c_max)

N = size(L, 1);

c_min = max(1, round(c_min));
c_max = min(N - 1, round(c_max));

if c_min > c_max
    c_est = max(1, min(c_min, N - 1));
    return;
end

try
    opts.disp = 0;
    opts.tol = 1e-3;

    k_req = min(N, c_max + 1);

    if k_req < N
        [~, D] = eigs(L, k_req, 'sa', opts);
        vals = sort(real(diag(D)));
    else
        vals = sort(real(eig(full(L))));
        vals = vals(1:k_req);
    end

    gaps = diff(vals);

    start_idx = c_min;
    end_idx = min(c_max, length(gaps));

    if start_idx > end_idx
        c_est = c_min;
        return;
    end

    valid_gaps = gaps(start_idx:end_idx);
    [~, peak_idx] = max(valid_gaps);

    c_est = start_idx + peak_idx - 1;

catch
    c_est = c_min;
end

end

function x = ProjectSimplex(v)

v = v(:);
n = length(v);

u = sort(v, 'descend');
cssv = cumsum(u);

rho = find(u + (1 - cssv) ./ (1:n)' > 0, 1, 'last');

if isempty(rho)
    x = ones(n, 1) / n;
else
    theta = (cssv(rho) - 1) / rho;
    x = max(v - theta, 0);

    if sum(x) <= eps
        x = ones(n, 1) / n;
    else
        x = x / sum(x);
    end
end

x = x';

end

function d = L2_distance_1(a, b)

aa = sum(a .* a, 1);
bb = sum(b .* b, 1);

d = bsxfun(@plus, aa', bb) - 2 * (a' * b);
d = max(d, 0);

end
