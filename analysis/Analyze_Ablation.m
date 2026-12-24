function out = Analyze_Ablation(T17, T22)
%ANALYZE_ABLATION Reproduce Table 4 and Tables S17-S19.
% Run_Analysis selects the ablation groups from both benchmark suites.

% 1. Define the four mechanism groups for CEC2017 at D = 30.
ids17 = [1 3:30]';
ids22 = (1:12)';

families = ["Signal","History","Candidate","PID"];

variants = {["NE","NG","NORM","TRIAL"], ...
            ["NH05","NH27","SUCCESS","NoV"], ...
            "DE2", ...
            ["noP","noI","noD"]};

alg = ["EDGE-DONOR", variants{:}];

A = T17(T17.Group == "Ablation", :);
B = T17(T17.Group == "IntegralAblation", :);

assert(all(A.Dimension == 30) && all(ismember(B.Dimension,[50 100])) ...
    && all(ismember(T22.Dimension,[10 20])), ...
    'Unexpected dimension in the ablation data.');

% 2. Compute each mean once for Table S17.
E = EdgeStats.benchmarkData(A, 30, ids17, alg, 51);
mu = EdgeStats.meanErrors(E);
mainStats = errorTable("CEC2017", 30, ids17, alg, mu);

% 3. Rank EDGE-DONOR separately within each group for Table 4.
mainTests = cell(size(families));

for g = 1:numel(families)

    names = ["EDGE-DONOR", variants{g}];
    [~, idx] = ismember(names, alg);

    mainTests{g} = compareErrors("CEC2017", 30, families(g), ...
        names, mu(:,idx));
end

% 4. Compare EDGE-DONOR and noI across dimensions for Tables S18-S19.
pair = ["EDGE-DONOR","noI"];
suites = ["CEC2017","CEC2022"];
dims = {[50 100], [10 20]};

extraStats = cell(2,2);
extraTests = cell(2,2);
efficiency = cell(2,1);

for s = 1:numel(suites)

    suite = suites(s);

    for i = 1:numel(dims{s})

        d = dims{s}(i);

        if suite == "CEC2017"

            ids = ids17;
            E = EdgeStats.benchmarkData(B, d, ids, pair, 51);

        else

            ids = ids22;
            [E, FE] = EdgeStats.benchmarkData(T22, d, ids, pair, 30);

            efficiency{i} = efficiencyTable(d, E, FE);

        end

        mu = EdgeStats.meanErrors(E);

        extraStats{i,s} = errorTable(suite, d, ids, pair, mu);
        extraTests{i,s} = compareErrors(suite, d, "Integral", pair, mu);
    end
end

% 5. Apply Holm within each suite and family. DE2 uses its raw p-value.
summary = vertcat(mainTests{:}, extraTests{:});
summary.ReportedP = summary.RawP;

[~,~,familyID] = unique(summary(:,{'Suite','Family'}));

for j = 1:max(familyID)

    rows = familyID == j;

    if nnz(rows) > 1
        summary.ReportedP(rows) = EdgeStats.holm(summary.RawP(rows));
    end
end

% 6. Return the three result tables for export by Run_Analysis.
out.statistics = vertcat(mainStats, extraStats{:});

out.summary = movevars(summary, 'ReportedP', 'After', 'RawP');

out.efficiency = vertcat(efficiency{:});

end


function T = errorTable(suite, d, ids, alg, mu)
% Store one mean final error per function and algorithm.
n = numel(ids);
k = numel(alg);

T = table( ...
    repmat(suite,n*k,1), ...
    repmat(d,n*k,1), ...
    repelem(ids,k), ...
    repmat(alg(:),n,1), ...
    reshape(mu.',[],1), ...
    'VariableNames', {'Suite','Dimension','FunctionID', ...
        'Algorithm','MeanError'});
end


function T = compareErrors(suite, d, family, alg, mu)
% Rank unrounded mean errors within the current comparison group.
r = EdgeStats.meanRanks(mu);

% Positive differences favor EDGE-DONOR.
delta = mu(:,2:end) - mu(:,1);
[rawP, effect] = EdgeStats.signedRank(delta);

m = size(delta,2);

T = table( ...
    repmat(suite,m,1), ...
    repmat(d,m,1), ...
    repmat(family,m,1), ...
    alg(2:end).', ...
    repmat(r(1),m,1), ...
    r(2:end).', ...
    sum(delta > 0,1).', ...
    sum(delta == 0,1).', ...
    sum(delta < 0,1).', ...
    rawP, ...
    effect, ...
    'VariableNames', {'Suite','Dimension','Family','Variant', ...
        'DonorMeanRank','VariantMeanRank','DonorWins','Ties', ...
        'DonorLosses','RawP','RankBiserial'});
end


function T = efficiencyTable(d, E, FE)
% Table S18 uses all runs for scores and individual success counts.
score = EdgeStats.score2022(E, FE);
total = sum(score,1);

donorFE = FE(:,:,1);
noIFE = FE(:,:,2);

% Compare first-hit evaluations only for jointly successful runs.
both = isfinite(donorFE) & isfinite(noIFE);

assert(any(both,'all'), 'No jointly successful pairs at D=%d.', d);

gap = noIFE(both) - donorFE(both);

T = table( ...
    d, ...
    total(1), ...
    total(2), ...
    numel(donorFE), ...
    nnz(isfinite(donorFE)), ...
    nnz(isfinite(noIFE)), ...
    nnz(both), ...
    nnz(gap > 0), ...
    nnz(gap < 0), ...
    median(donorFE(both)), ...
    median(noIFE(both)), ...
    median(gap), ...
    'VariableNames', {'Dimension','DonorScore','NoIScore', ...
        'TotalRuns','DonorSuccesses','NoISuccesses','BothSucceeded', ...
        'DonorFirst','NoIFirst','DonorMedianFE','NoIMedianFE', ...
        'MedianNoIMinusDonorFE'});
end
