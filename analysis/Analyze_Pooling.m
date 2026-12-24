function out = Analyze_Pooling(T, E)
%ANALYZE_POOLING Reproduce Table 10 and the paired tests in Section 5.5.
% Profit is maximized. The target is an absolute gap to the reference profit.

problems = ["HAVERLY1","HAVERLY2","HAVERLY3","BENTAL4"];
alg = ["EDGE-DONOR","L-SHADE"];
levels = ["1e-2","1e-4","1e-6","1e-8"];
budget = 100000;
assert(height(T) == 200, 'Expected 200 pooling runs.');

summary = cell(4,1);
detail = cell(4,2);
speed = cell(4,1);
for i = 1:4
    problem = problems(i);
    ref = unique(T.ReferenceProfit(T.ProblemID == problem));
    assert(isscalar(ref), 'Inconsistent reference profit for %s.', problem);

    best = zeros(1,2);
    successes = zeros(1,2);
    times = cell(1,2);

    % 1. Preserve the six interval observations on Haverly 2.
    for a = 1:2
        [X, times{a}, hit, lower, upper] = EdgeStats.targetGroup( ...
            T, E, problem, budget, alg(a), "", levels);
        checkDesigns(X);

        best(a) = max(X.Profit);
        successes(a) = sum(hit(:,end));
        intervals = sum(hit & isnan(times{a}),1);
        detail{i,a} = table(repmat(problem,4,1), repmat(alg(a),4,1), ...
            levels(:), sum(hit,1).', intervals(:), lower(:), upper(:), ...
            'VariableNames', {'ProblemID','Algorithm','Target','Successes', ...
            'IntervalHits','ERTLower','ERTUpper'});
    end

    % 2. Table 10 counts successes at 1e-8, including interval hits.
    summary{i} = table(problem, ref, best(1), best(2), ...
        successes(1), successes(2), height(X), ...
        'VariableNames', {'ProblemID','ReferenceProfit','DonorBest', ...
        'LSHADE_Best','DonorSuccesses','LSHADE_Successes','TotalRuns'});

    % 3. Only the three prespecified instances enter the 12 time tests.
    if problem ~= "HAVERLY2"
        assert(all(isfinite([times{:}]),'all'), 'Incomplete first-hit data.');
        labels = table(repmat(problem,4,1), levels(:), ...
            'VariableNames', {'ProblemID','Target'});
        speed{i} = [labels, EdgeStats.pairedTimes(times{1}, times{2})];
    end
end

out.summary = vertcat(summary{:});
out.statistics = vertcat(detail{:});
keep = problems ~= "HAVERLY2";
out.paired = vertcat(speed{keep});
out.paired.HolmP = EdgeStats.holm(out.paired.RawP);
end


function checkDesigns(X)
% Independently reconstruct feed flows and profits from the saved vectors.
% The tolerance below covers roundoff in the exported design coordinates.
x = cell2mat(cellfun(@(s) reshape(jsondecode(s),1,[]), ...
    cellstr(X.BestX), 'UniformOutput', false));
q = x(:,1);
y = x(:,2:3);
z = x(:,4:5);
sales = y + z;
pool = sum(y,2);
high = (q-1).*pool/2;
low = (3-q).*pool/2;
direct = sum(z,2);

demand = [100 200];
if X.ProblemID(1) == "HAVERLY2"
    demand(1) = 600;
end
if X.ProblemID(1) == "BENTAL4"
    feeds = [high, x(:,6), low-x(:,6), direct];
    price = [6; 15; 16; 10];
    cap = [300 50 300 300];
else
    feeds = [high, low, direct];
    price = [6; 16; 10];
    if X.ProblemID(1) == "HAVERLY3"
        price(2) = 13;
    end
    cap = repmat(sum(demand),1,3);
end

profit = sales * [9;15] - feeds * price;
quality = (q - [2.5 1.5]).*y + [-0.5 0.5].*z;
violations = [1-q, q-3, -y, -z, -feeds, feeds-cap, ...
    sales-demand, pool-sum(demand), quality];
assert(all(violations <= 1e-10,'all') && all(abs(profit-X.Profit) <= 1e-10), ...
    'Pooling design does not match the archived feasible profit.');
end
