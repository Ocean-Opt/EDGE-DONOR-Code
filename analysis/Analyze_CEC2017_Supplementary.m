function out = Analyze_CEC2017_Supplementary(T)
%ANALYZE_CEC2017_SUPPLEMENTARY Reproduce Tables S12-S14.
% T contains the validated Supplementary group selected by Run_Analysis.
% The first algorithm is the reference method.

% 1. Define the benchmark and the algorithm order.
dims = [30 50];
ids = [1 3:30]';
reps = 51;

alg = ["EDGE-DONOR","L-SHADE","Active CMA-ES-P1","BeSD"];

n = numel(ids);
k = numel(alg);

details = cell(numel(dims), 1);
summary = cell(numel(dims), 1);

assert(all(ismember(T.Dimension, dims)), ...
    'Unexpected dimension in the CEC2017 supplementary data.');

for i = 1:numel(dims)

    % 2. Construct the error matrix.
    d = dims(i);

    E = EdgeStats.benchmarkData(T, d, ids, alg, reps);

    % 3. Compute mean and best final errors.
    mu = EdgeStats.meanErrors(E);

    best = squeeze(min(E, [], 2));

    % Identify first-place results before rounding, including exact ties.
    firstMean = mu == min(mu, [], 2);

    firstBest = best == min(best, [], 2);

    % 4. Store per-function results for Tables S12 and S13.
    details{i} = table( ...
        repmat(d,n*k,1), ...
        repelem(ids,k), ...
        repmat(alg(:),n,1), ...
        reshape(mu.',[],1), ...
        reshape(best.',[],1), ...
        reshape(firstMean.',[],1), ...
        reshape(firstBest.',[],1), ...
        'VariableNames', {'Dimension','FunctionID','Algorithm', ...
                          'Mean','Best','IsFirstMean','IsFirstBest'});

    % 5. Compare mean errors across functions.
    % Positive differences favor EDGE-DONOR.
    delta = mu(:,2:end) - mu(:,1);

    wins = sum(delta > 0, 1).';

    ties = sum(delta == 0, 1).';

    losses = sum(delta < 0, 1).';

    [rawP, effect] = EdgeStats.signedRank(delta);

    % Apply Holm correction within each dimension.
    adjustedP = EdgeStats.holm(rawP);

    % 6. Store first-place counts and pairwise results for Table S14.
    % Pairwise statistics are not applicable to the reference algorithm.
    summary{i} = table( ...
        repmat(d,k,1), ...
        alg(:), ...
        sum(firstMean,1).', ...
        sum(firstBest,1).', ...
        [NaN; wins], ...
        [NaN; ties], ...
        [NaN; losses], ...
        [NaN; rawP], ...
        [NaN; adjustedP], ...
        [NaN; effect], ...
        'VariableNames', {'Dimension','Algorithm','FirstMean','FirstBest', ...
                          'DonorWins','Ties','DonorLosses','RawP', ...
                          'HolmP','RankBiserial'});

end

% 7. Return both tables for export by Run_Analysis.
out.statistics = vertcat(details{:});

out.summary = vertcat(summary{:});

end
