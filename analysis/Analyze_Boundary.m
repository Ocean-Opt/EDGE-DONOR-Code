function out = Analyze_Boundary(T, E)
%ANALYZE_BOUNDARY Reproduce Tables 7 and 8 and the tests in Section 5.3.
% Compare clipping and parent midpoint repair with the same 25 seeds.

budget = 100000;
levels = ["1e-2","1e-4","1e-6","1e-8"];
targets = ["f<=-4529", levels];
alg = ["EDGE-DONOR"; "EDGE-DONOR"; "L-SHADE"; "L-SHADE"];
repair = ["hard_clip"; "parent_midpoint"; "hard_clip"; "parent_midpoint"];

assert(height(T) == 200, 'Expected 200 boundary runs.');

% 1. Align first hits across configurations before calculating paired tests.
best = zeros(4,1);
hits = cell(4,1);
times = cell(4,1);
ert03 = zeros(4,5);
ert32 = zeros(4,4);

for i = 1:4
    [X, ~, hits{i}, ert03(i,:)] = EdgeStats.targetGroup( ...
        T, E, "RC03", budget, alg(i), repair(i), targets);
    best(i) = min(X.BestF);

    [~, times{i}, ~, ert32(i,:)] = EdgeStats.targetGroup( ...
        T, E, "RC32", budget, alg(i), repair(i), levels);
end

% 2. Table 7 reports one success count for all five RC03 targets.
successes = zeros(4,1);
for i = 1:4
    counts = sum(hits{i},1);
    assert(all(counts == counts(1)), 'RC03 success counts differ by target.');
    successes(i) = counts(1);
end

out.rc03 = table(alg, repair, best, successes, repmat(25,4,1), ...
    ert03(:,1), ert03(:,end), 'VariableNames', ...
    {'Algorithm','BoundaryHandling','BestFeasible','Successes', ...
     'TotalRuns','ERT_F4529','ERT_1e8'});

% 3. Hold one factor fixed. Adjust the four contrasts x five targets together.
pairs = [1 2; 3 4; 1 3; 2 4];
tests = cell(4,1);
for i = 1:4
    a = pairs(i,1);
    b = pairs(i,2);
    labels = table(repmat(alg(a),5,1), repmat(repair(a),5,1), ...
        repmat(alg(b),5,1), repmat(repair(b),5,1), targets(:), ...
        'VariableNames', {'AlgorithmA','RepairA','AlgorithmB','RepairB','Target'});
    tests{i} = [labels, EdgeStats.pairedHits(hits{a}, hits{b})];
end
out.attainment = vertcat(tests{:});
out.attainment.HolmP = EdgeStats.holm(out.attainment.RawP);

% 4. Table 8 compares the algorithms under the same repair rule.
% ERT reduction uses the ratio of ERTs, not a median of paired ratios.
speed = cell(2,1);
for i = 1:2
    donor = ert32(i,:).';
    baseline = ert32(i+2,:).';
    labels = table(repmat(repair(i),4,1), levels(:), ...
        donor, baseline, EdgeStats.ertReduction(donor, baseline), ...
        'VariableNames', {'BoundaryHandling','Target','DonorERT', ...
        'LSHADE_ERT','ERTReduction'});
    speed{i} = [labels, EdgeStats.pairedTimes(times{i}, times{i+2})];
end
out.rc32 = vertcat(speed{:});
out.rc32.HolmP = EdgeStats.holm(out.rc32.RawP);
end
