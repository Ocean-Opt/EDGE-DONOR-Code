function out = Analyze_CEC2022(T)
%ANALYZE_CEC2022 Reproduce Table 3, Tables S10-S11 and S15-S16.
% T contains the Main and Supplementary groups selected by Run_Analysis.

% 1. Define the two comparisons. EDGE-DONOR is the reference.
dims = [10 20];
ids = (1:12)';
reps = 30;
n = numel(ids);

groups = ["Main","Supplementary"];

nine = ["EDGE-DONOR","DE1","PSO","HCLDMS-PSO","PSA", ...
        "PID-DE","FoPSA-III","MTDE","DEPA2"];

four = ["EDGE-DONOR","L-SHADE","Active CMA-ES-P1","BeSD"];

details = cell(numel(dims), numel(groups));
summary = cell(size(details));
tests = zeros(numel(dims), 4);

assert(all(ismember(T.Dimension, dims)), ...
    'Unexpected dimension in the CEC2022 data.');

% Stack each function's results in algorithm order.
column = @(x) reshape(x.', [], 1);

for g = 1:numel(groups)

    group = groups(g);
    X = T(T.Group == group, :);

    if group == "Main"
        alg = nine;
    else
        alg = four;
    end

    k = numel(alg);

    for i = 1:numel(dims)

        % 2. Align final errors and first-hit evaluations.
        d = dims(i);

        [E, FE] = EdgeStats.benchmarkData(X, d, ids, alg, reps);

        % 3. Recompute scores within this group and dimension.
        [score, direct] = EdgeStats.score2022(E, FE);

        total = sum(score, 1).';

        position = 1 + sum(total.' > total, 2);

        % 4. Compute the error and target-attainment statistics.
        hits = squeeze(sum(isfinite(FE), 2));

        mu = EdgeStats.meanErrors(E);

        med = squeeze(median(E, 2));

        meanFE = squeeze(mean(FE, 2, 'omitnan'));

        medianFE = squeeze(median(FE, 2, 'omitnan'));

        % 5. Compare direct scores against an even split.
        delta = direct - reps^2 / 2;

        [rawP, effect] = EdgeStats.signedRank(delta);

        % Apply Holm correction within each group and dimension.
        adjustedP = EdgeStats.holm(rawP);

        % Higher scores rank first in the main Friedman test.
        if group == "Main"

            [~, q, p] = EdgeStats.friedmanTest(-score);

            tests(i,:) = [d, q, k-1, p];

        end

        % 6. Store per-function scores and supporting statistics.
        donorPoints = [nan(n,1), direct];

        details{i,g} = table( ...
            repmat(group,n*k,1), ...
            repmat(d,n*k,1), ...
            repelem(ids,k), ...
            repmat(alg(:),n,1), ...
            column(score), ...
            column(donorPoints), ...
            column(hits), ...
            column(mu), ...
            column(med), ...
            column(meanFE), ...
            column(medianFE), ...
            'VariableNames', {'Group','Dimension','FunctionID', ...
                'Algorithm','Score','DonorPoints','Successes', ...
                'MeanError','MedianError','MeanHitFE','MedianHitFE'});

        % 7. Store totals and comparisons for Table 3 and Table S16.
        % Pairwise statistics are not applicable to the reference algorithm.
        summary{i,g} = table( ...
            repmat(group,k,1), ...
            repmat(d,k,1), ...
            alg(:), ...
            total, ...
            position, ...
            sum(hits,1).', ...
            [NaN; rawP], ...
            [NaN; adjustedP], ...
            [NaN; effect], ...
            'VariableNames', {'Group','Dimension','Algorithm', ...
                'TotalScore','Rank','Successes','RawP', ...
                'HolmP','RankBiserial'});

    end
end

% 8. Return the result tables for export by Run_Analysis.
out.statistics = vertcat(details{:});

out.summary = vertcat(summary{:});

out.friedman = array2table(tests, 'VariableNames', ...
    {'Dimension','FriedmanChiSquare','DF','PValue'});

end
