function out = Analyze_CEC2020(T)
%ANALYZE_CEC2020 Reproduce Tables 5-6 and the tests in Section 5.2.
% T contains the CEC2020 runs validated by Read_Data.

% 1. Define the eight problems and the nine algorithms.
problems = ["RC03","RC04","RC15","RC16","RC19","RC20","RC24","RC45"];
dims = [7; 6; 7; 14; 4; 2; 7; 25];
budgets = [1; 1; 1; 2; 1; 1; 1; 2] * 100000;

alg = ["EDGE-DONOR","L-SHADE","JADE","MTDE","HCLDMS-PSO", ...
       "PID-DE","PSA","Active CMA-ES-P1","BeSD"];

n = numel(problems);
k = numel(alg);
reps = 25;

assert(height(T) == n*k*reps && all(T.MeanCV >= 0) && ...
    all(T.Feasible == (T.MeanCV == 0)), ...
    'Invalid CEC2020 run count or constraint violations.');

best = nan(n,k);
counts = zeros(n,k);
scores = zeros(n,k);
wins = zeros(n,k-1);
losses = zeros(n,k-1);

for i = 1:n

    % 2. Align runs by RunID and algorithm before any sorting.
    X = T(T.ProblemID == problems(i), :);
    [found, a] = ismember(X.Algorithm, alg);

    assert(height(X) == reps*k && all(found) && ...
        all(X.Dimension == dims(i)) && all(X.Budget == budgets(i)) && ...
        numel(unique(X.Seed)) == reps, ...
        'Unexpected CEC2020 data for %s.', problems(i));

    idx = sub2ind([reps k], X.RunID, a);
    f = nan(reps,k);
    cv = nan(reps,k);
    f(idx) = X.BestF;
    cv(idx) = X.MeanCV;

    % 3. Compare paired final solutions using feasibility first.
    % Lower violation wins. Compare objectives only if both are feasible.
    outcome = sign(cv(:,2:end) - cv(:,1));
    both = cv(:,1) == 0 & cv(:,2:end) == 0;
    gap = f(:,2:end) - f(:,1);
    outcome(both) = sign(gap(both));

    wins(i,:) = sum(outcome > 0, 1);
    losses(i,:) = sum(outcome < 0, 1);

    % 4. Compute the best feasible objective and the problem score.
    counts(i,:) = sum(cv == 0, 1);
    [best(i,:), scores(i,:)] = scoreProblem(f, cv);
end

% 5. Identify ties before rounding and compute weighted overall scores.
isBest = best == min(best, [], 2, 'omitnan');

weights = 1 + sum(dims > [10 30 50 150], 2);
weights = weights / sum(weights);

overall = scores.' * weights;
position = 1 + sum(overall.' < overall, 2);
totalFeasible = sum(counts, 1).';

% 6. Use unweighted problem scores for Friedman and Wilcoxon tests.
[meanRank, q, p] = EdgeStats.friedmanTest(scores);

delta = scores(:,2:end) - scores(:,1);
[rawP, effect] = EdgeStats.signedRank(delta);
adjustedP = EdgeStats.holm(rawP);

% 7. Adjust the 64 paired sign tests as a separate family.
column = @(x) reshape(x.', [], 1);

wins = column(wins);
losses = column(losses);
ties = reps - wins - losses;

signP = EdgeStats.signTest(wins, losses);
signHolm = EdgeStats.holm(signP);

% 8. Return the result tables for export by Run_Analysis.
out.statistics = table( ...
    repelem(problems(:),k), ...
    repmat(alg(:),n,1), ...
    column(best), ...
    column(counts), ...
    column(counts) / reps, ...
    column(isBest), ...
    column(scores), ...
    'VariableNames', {'ProblemID','Algorithm','BestFeasible', ...
        'FeasibleCount','FeasibleRate','IsBest','ProblemScore'});

summary = table( ...
    alg(:), ...
    overall, ...
    position, ...
    totalFeasible, ...
    repmat(n*reps,k,1), ...
    totalFeasible / (n*reps), ...
    sum(isBest,1).', ...
    meanRank(:), ...
    [NaN; rawP], ...
    [NaN; adjustedP], ...
    [NaN; effect], ...
    'VariableNames', {'Algorithm','OverallScore','Rank', ...
        'FeasibleCount','TotalRuns','FeasibleRate','BestCount', ...
        'MeanRank','RawP','HolmP','RankBiserial'});

out.summary = sortrows(summary, 'Rank');

out.friedman = table(n, k, q, k-1, p, ...
    'VariableNames', {'Problems','Algorithms','FriedmanChiSquare', ...
        'DF','PValue'});

out.paired = table( ...
    repelem(problems(:),k-1), ...
    repmat(alg(2:end).',n,1), ...
    wins, ties, losses, ...
    signP, signHolm, ...
    (wins - losses) / reps, ...
    'VariableNames', {'ProblemID','Comparator','DonorWins','Ties', ...
        'DonorLosses','RawP','HolmP','NetWinRate'});
end


function [best, score] = scoreProblem(f, cv)
% Sort feasible runs by objective and infeasible runs by violation.
% Break exact ties by the original run index.
[reps, k] = size(f);
runID = (1:reps).';

for j = 1:k
    failed = cv(:,j) > 0;
    key = f(:,j);
    key(failed) = cv(failed,j);

    [~, order] = sortrows([failed, key, runID]);
    f(:,j) = f(order,j);
    cv(:,j) = cv(order,j);
end

best = f(1,:);
best(cv(1,:) > 0) = NaN;

% Keep the objective and violation from the same selected run.
% The means include all runs, including infeasible ones.
mid = (reps + 1) / 2;
F = [f(1,:); mean(f,1); f(mid,:)];
V = [cv(1,:); mean(cv,1); cv(mid,:)];

% Normalize the best, mean and median separately across algorithms.
Z = zeros(3,k);

for j = 1:3
    ok = V(j,:) == 0;
    z = F(j,:);
    anchor = 0;

    if any(ok)
        anchor = max(z(ok));
    end

    z(~ok) = anchor + V(j,~ok);
    span = max(z) - min(z);

    if span > 0
        Z(j,:) = (z - min(z)) / span;
    end
end

score = 0.5*Z(1,:) + 0.3*Z(2,:) + 0.2*Z(3,:);
end
