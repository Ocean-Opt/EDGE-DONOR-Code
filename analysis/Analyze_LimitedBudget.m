function out = Analyze_LimitedBudget(T, E)
%ANALYZE_LIMITEDBUDGET Reproduce Tables 9 and S20 and Section 5.4.
% Each budget is a separate experiment initialized from the recorded seed.

problems = ["RC03","RC32"];
budgets = [10000 25000];
alg = ["EDGE-DONOR"; "L-SHADE"; "L-SHADE"];
repair = ["hard_clip"; "parent_midpoint"; "hard_clip"];
levels = ["1e-2","1e-4","1e-6","1e-8"];
tol = 1e-4;

assert(height(T) == 300, 'Expected 300 limited-budget runs.');
details = cell(4,1);
endpoints = cell(4,1);
finalTests = cell(4,1);
targetTests = cell(4,1);
panel = 0;

for problem = problems
    for budget = budgets
        panel = panel + 1;

        % 1. Collect the three configurations in matched seed order.
        f = zeros(25,3);
        err = zeros(25,3);
        hits = cell(3,1);
        times = cell(3,1);
        ert = zeros(3,4);
        successes = zeros(3,4);

        for j = 1:3
            [X, times{j}, hits{j}, ert(j,:)] = EdgeStats.targetGroup( ...
                T, E, problem, budget, alg(j), repair(j), levels);
            f(:,j) = X.BestF;
            err(:,j) = abs(X.BestF - X.ReferenceF);
            successes(j,:) = sum(hits{j},1);
        end

        % 2. Table 9 contains one ERT and one count per target.
        config = table(repmat(problem,3,1), repmat(budget,3,1), alg, repair, ...
            'VariableNames', {'ProblemID','Budget','Algorithm','BoundaryHandling'});
        details{panel} = [config(repelem(1:3,4),:), ...
            table(repmat(levels(:),3,1), reshape(successes.',[],1), ...
            reshape(ert.',[],1), 'VariableNames', {'Target','Successes','ERT'})];

        % 3. Mark the smallest unrounded endpoints in each column of S20.
        lo = min(err,[],1).';
        hi = max(err,[],1).';
        endpoints{panel} = [config, table(lo, hi, lo == min(lo), hi == min(hi), ...
            'VariableNames', {'MinError','MaxError','IsBestMin','IsBestMax'})];

        % 4. Use the practical tie threshold only for final objectives.
        diffF = f(:,2:3) - f(:,1);
        wins = sum(diffF > tol,1).';
        losses = sum(diffF < -tol,1).';
        p = EdgeStats.signTest(wins, losses);

        labels = config(2:3,{'ProblemID','Budget','BoundaryHandling'});
        labels.Properties.VariableNames{3} = 'LSHADE_Repair';
        finalTests{panel} = [labels, table(wins, 25-wins-losses, losses, ...
            p, EdgeStats.holm(p), 'VariableNames', ...
            {'DonorWins','Ties','DonorLosses','RawP','HolmP'})];

        % 5. Separate Holm families for attainment and joint-hit times.
        parts = cell(2,1);
        for j = 1:2
            hit = EdgeStats.pairedHits(hits{1}, hits{j+1});
            speed = EdgeStats.pairedTimes(times{1}, times{j+1});
            reduction = EdgeStats.ertReduction(ert(1,:), ert(j+1,:));

            parts{j} = [labels(repmat(j,4,1),:), ...
                table(levels(:), reduction(:), hit.AOnly, hit.BOnly, ...
                hit.RawP, 'VariableNames', {'Target','ERTReduction', ...
                'DonorOnly','LSHADE_Only','AttainmentRawP'}), speed];
        end
        S = vertcat(parts{:});
        S = renamevars(S, 'RawP', 'TimeRawP');
        S.AttainmentHolmP = EdgeStats.holm(S.AttainmentRawP);
        S.TimeHolmP = EdgeStats.holm(S.TimeRawP);
        targetTests{panel} = S;
    end
end

out.statistics = vertcat(details{:});
out.endpoints = vertcat(endpoints{:});
out.paired = vertcat(finalTests{:});
out.targets = vertcat(targetTests{:});
end
