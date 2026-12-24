classdef EdgeStats
%EDGESTATS Shared numerical methods for the EDGE-DONOR paper.
% Benchmarks use function-by-run-by-algorithm arrays. Paired tests
% receive one comparison per column. Positive differences favor DONOR.

    methods (Static)
        function [E, FE] = benchmarkData(T, d, ids, alg, reps)
            % Construct an error matrix indexed by function, run and algorithm.

            n = numel(ids);
            k = numel(alg);

            X = T(T.Dimension == d, :);

            [okF, f] = ismember(X.FunctionID, ids);
            [okA, a] = ismember(X.Algorithm, alg);

            assert(height(X) == n*reps*k && all(okF & okA), ...
                'Invalid benchmark data at D=%d.', d);

            E = nan(n, reps, k);

            idx = sub2ind(size(E), f, X.RunID, a);

            E(idx) = X.Error;

            assert(all(E >= 0, 'all'), ...
                'Invalid error values at D=%d.', d);

            keys = X(a == 1, {'FunctionID','Seed'});

            assert(height(unique(keys)) == n*reps, ...
                'Repeated seeds within a function at D=%d.', d);

            if nargout > 1
                FE = nan(size(E));
                FE(idx) = X.FirstHitFE;
            end
        end

        function [score, direct] = score2022(E, FE)
            % Compare all pairs of runs. Lower keys win.
            [n, reps, k] = size(E);
            key = E;
            hit = isfinite(FE);
            key(hit) = -1 ./ FE(hit);

            score = zeros(n,k);
            direct = zeros(n,k-1);

            for a = 1:k-1
                left = key(:,:,a);

                for b = a+1:k
                    right = reshape(key(:,:,b),n,1,reps);
                    points = sum((left < right) + 0.5*(left == right), [2 3]);

                    score(:,a) = score(:,a) + points;
                    score(:,b) = score(:,b) + reps^2 - points;

                    if a == 1
                        direct(:,b-1) = points;
                    end
                end
            end
        end

        function mu = meanErrors(E)
            % Compensated summation of nonnegative errors in RunID order.
            s = zeros(size(E,1), size(E,3));
            c = s;

            for j = 1:size(E,2)
                x = reshape(E(:,j,:), size(s));
                t = s + x;
                c = c + ((max(s,x) - t) + min(s,x));
                s = t;
            end

            mu = (s + c) / size(E,2);
        end

        function [r, ties] = meanRanks(mu)
            % Average the per-function midranks, with smaller values ranked first.
            [n, k] = size(mu);
            R = zeros(n,k);
            ties = 0;

            for j = 1:n
                v = mu(j,:);
                count = sum(v' == v, 1);
                R(j,:) = 1 + sum(v' < v, 1) + (count - 1)/2;
                if nargout > 1
                    ties = ties + sum(count.^2 - 1);
                end
            end

            r = mean(R, 1);
        end

        function [r, q, p] = friedmanTest(mu)
            % Rank unrounded means within each function and correct for ties.
            [n, k] = size(mu);
            [r, ties] = EdgeStats.meanRanks(mu);
            correction = 1 - ties / (n*(k^3-k));
            assert(correction > 0, 'All algorithms are tied on every function.');

            q = 12*n/(k*(k+1)) * sum((r - (k+1)/2).^2) / correction;
            p = gammainc(q/2, (k-1)/2, 'upper');
        end

        function [rawP, effect] = signedRank(delta)
            % Exact two-sided Wilcoxon signed-rank tests, one per comparator.
            assert(all(isfinite(delta),'all'), 'Expected finite paired differences.');
            m = size(delta,2);
            rawP = ones(m,1);
            effect = zeros(m,1);

            for j = 1:m
                z = delta(:,j);
                z = z(z ~= 0);
                if isempty(z)
                    % The archive uses p = 1 and a neutral effect for all ties.
                    continue
                end

                % Double the midranks so all rank sums are integers.
                u = abs(z);
                ranks2 = 1 + sum(u' < u, 2) + sum(u' <= u, 2);
                pos = sum(ranks2(z > 0));
                neg = sum(ranks2(z < 0));
                effect(j) = (pos - neg) / (pos + neg);

                % Count sign assignments in the smaller tail.
                low = min(pos, neg);
                ways = zeros(1,low+1);
                ways(1) = 1;

                for w = ranks2'
                    if w <= low
                        ways(w+1:end) = ways(w+1:end) + ways(1:end-w);
                    end
                end

                rawP(j) = min(1, 2*sum(ways)/2^numel(z));
            end
        end

        function p = signTest(wins, losses)
            % Two-sided exact sign test, excluding ties.
            p = ones(size(wins));
            for j = 1:numel(wins)
                nPairs = wins(j) + losses(j);
                tail = 1;
                for h = 1:min(wins(j), losses(j))
                    tail = tail + nchoosek(nPairs,h);
                end
                p(j) = min(1, 2*tail / 2^nPairs);
            end
        end

        function adjustedP = holm(rawP)
            % Keep unavailable tests in the planned family, but do not report a p-value.
            missing = isnan(rawP);
            rawP(missing) = 1;
            [sortedP, order] = sort(rawP(:));
            m = numel(rawP);
            adjustedP = zeros(size(rawP));
            adjustedP(order) = min(1, cummax(sortedP .* (m:-1:1)'));
            adjustedP(missing) = NaN;
        end

        function [X, FE, hit, lower, upper] = targetGroup(T, E, problem, budget, alg, repair, levels)
            % Align the 25 paired runs and target events without relying on CSV row order.
            keep = T.ProblemID == problem & T.Budget == budget & T.Algorithm == alg;
            if repair ~= ""
                keep = keep & T.BoundaryHandling == repair;
            end
            X = sortrows(T(keep,:), 'RunID');
            assert(isequal(X.RunID, (1:25)') && numel(unique(X.Seed)) == 25 && ...
                all(X.Feasible == 1), 'Unexpected runs for %s, %s.', problem, alg);

            [found, row] = ismember(E.TaskID, X.TaskID);
            [wanted, col] = ismember(E.Target, levels);
            use = found & wanted;
            sz = [height(X), numel(levels)];
            idx = sub2ind(sz, row(use), col(use));
            assert(numel(unique(idx)) == prod(sz) && numel(idx) == prod(sz), ...
                'Invalid target coverage for %s, %s.', problem, alg);

            FE = nan(sz);
            hit = false(sz);
            FE(idx) = E.FirstHitFE(use);
            hit(idx) = E.Success(use) == 1;

            % Check the archived endpoints against each success flag.
            if repair == ""
                err = abs(X.Profit - X.ReferenceProfit);
            else
                err = abs(X.BestF - X.ReferenceF);
            end
            reached = err <= str2double(levels(:).');
            if any(levels == "f<=-4529")
                reached(:,levels == "f<=-4529") = X.BestF <= -4529;
            end
            assert(isequal(reached, hit), 'Target flags disagree with final results.');

            % Charge a miss at the full budget. Keep interval hits as bounds.
            lo = nan(sz);
            hi = nan(sz);
            lo(idx) = E.LowerInclusiveFE(use);
            hi(idx) = E.UpperInclusiveFE(use);
            exact = isfinite(FE);
            lo(exact) = FE(exact);
            hi(exact) = FE(exact);
            lo(~hit) = budget;
            hi(~hit) = budget;
            successes = sum(hit,1);
            lower = sum(lo,1) ./ successes;
            upper = sum(hi,1) ./ successes;

            if nargout < 5
                assert(~any(hit & ~exact,'all'), 'Interval hits require both ERT bounds.');
            end
        end

        function reduction = ertReduction(donor, baseline)
            % The ratio is undefined if either method never hits the target.
            reduction = 1 - donor ./ baseline;
            reduction(~isfinite(donor) | ~isfinite(baseline)) = NaN;
        end

        function S = pairedHits(A, B)
            % Exact McNemar test from discordant seed pairs, one column per target.
            both = sum(A & B,1).';
            onlyA = sum(A & ~B,1).';
            onlyB = sum(~A & B,1).';
            neither = sum(~A & ~B,1).';
            p = EdgeStats.signTest(onlyA, onlyB);
            S = table(both, onlyA, onlyB, neither, p, ...
                'VariableNames', {'BothSucceeded','AOnly','BOnly','Neither','RawP'});
        end

        function S = pairedTimes(A, B)
            % Condition on a known first-hit evaluation for both members of a pair.
            delta = B - A;
            n = sum(isfinite(delta),1).';
            wins = sum(delta > 0,1).';
            losses = sum(delta < 0,1).';
            saved = median(delta ./ B, 1, 'omitnan').';
            p = EdgeStats.signTest(wins, losses);
            p(n == 0) = NaN;
            S = table(n, wins, n-wins-losses, losses, saved, p, ...
                'VariableNames', {'BothSucceeded','DonorFirst','Ties','ComparatorFirst', ...
                'MedianReduction','RawP'});
        end
    end
end
