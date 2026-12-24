function out = Analyze_CEC2017(T)
%ANALYZE_CEC2017 Reproduce Table 2 and Tables S1-S9 from the main runs.
% T contains the validated Main group selected by Run_Analysis.
% The first algorithm in each list is the reference method.

% 1. Define the benchmark and the algorithm order.
dims = [30 50 100];
ids = [1 3:30]';
reps = 51;
n = numel(ids);

nine = ["EDGE-DONOR","DE1","PSO","HCLDMS-PSO","PSA", ...
        "PID-DE","FoPSA-III","MTDE","DEPA2"];

seven = ["EDGE-DONOR","HCLDMS-PSO","PSA","PID-DE", ...
         "MTDE","JADE","Active CMA-ES-P1"];

summary = zeros(numel(dims), 8);
details = cell(numel(dims), 1);
comparisons = cell(numel(dims), 1);

for i = 1:numel(dims)

    d = dims(i);

    if d == 100
        alg = seven;
    else
        alg = nine;
    end

    k = numel(alg);

    % 2. Construct the error matrix.
    E = EdgeStats.benchmarkData(T, d, ids, alg, reps);

    % 3. Compute unrounded means and sample standard deviations.
    mu = EdgeStats.meanErrors(E);

    sd = squeeze(std(E, 0, 2));

    best = mu == min(mu, [], 2);

    % 4. Compute the dimension-wise results for Table 2.
    [r, q, p] = EdgeStats.friedmanTest(mu);

    position = 1 + sum(r < r(1));

    % Positive differences favor EDGE-DONOR.
    % Apply Holm correction within each dimension.
    delta = mu(:,2:end) - mu(:,1);

    [rawP, effect] = EdgeStats.signedRank(delta);

    adjustedP = EdgeStats.holm(rawP);

    wins = sum(adjustedP <= 0.05 & effect > 0);

    summary(i,:) = [d, r(1), position, q, k-1, p, wins, k-1];

    % 5. Store one row per function and algorithm for Tables S1-S9.
    details{i} = table( ...
        repmat(d,n*k,1), ...
        repelem(ids,k), ...
        repmat(alg(:),n,1), ...
        reshape(mu.',[],1), ...
        reshape(sd.',[],1), ...
        reshape(best.',[],1), ...
        'VariableNames', {'Dimension','FunctionID','Algorithm', ...
                          'Mean','Std','IsBest'});

    % 6. Store one paired comparison per competing algorithm.
    comparisons{i} = table( ...
        repmat(d,k-1,1), ...
        alg(2:end)', ...
        rawP, ...
        adjustedP, ...
        effect, ...
        'VariableNames', {'Dimension','Comparator','RawP', ...
                          'HolmP','RankBiserial'});

end

% 7. Return the three tables for export by Run_Analysis.
out.summary = array2table(summary, 'VariableNames', ...
    {'Dimension','MeanRank','Rank','FriedmanChiSquare','DF', ...
     'PValue','SignificantWins','Comparisons'});

out.statistics = vertcat(details{:});

out.comparisons = vertcat(comparisons{:});

end
