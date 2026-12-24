function D = Read_Data(dataDir, jobs)
%READ_DATA Load the CSV files required by Run_Analysis.

arguments
    dataDir (1,1) string
    jobs (1,:) string = "all"
end

% 1. Define the columns used by each study
bench = ["Group","Dimension","FunctionID","Algorithm", ...
         "RunID","Seed","Error"];

eng = ["TaskID","ProblemID","Dimension","Algorithm", ...
       "RunID","Seed","Budget","Feasible","BestX"];

rc = [eng,"BoundaryHandling","BestF","ReferenceF","FirstFeasibleFE"];

cols.cec2017 = [bench,"TailSeed"];

cols.cec2022 = [bench,"FirstHitFE"];

cols.cec2020 = [eng,"BestF","MeanCV"];

cols.boundary = [rc,"SharedCEC2020TaskID","MonitorRole"];

cols.limited_budget = rc;

cols.pooling = [eng,"Profit","ReferenceProfit","FirstFeasibleFE", ...
                "BestFE","H2Checkpoints"];

cols.targets = ["Study","TaskID","Target","Success","FirstHitFE", ...
                "LowerInclusiveFE","UpperInclusiveFE", ...
                "FirstHitObjective","FirstHitCV","Evidence"];


% 2. Select each required file once
jobs = lower(strtrim(jobs));

files = string(fieldnames(cols))';

needed = false(size(files));

for job = jobs

    switch job

        case {"all","tables"}
            use = files;

        case {"design","ablation"}
            use = ["cec2017","cec2022"];

        case {"cec2017","cec2017_supplementary"}
            use = "cec2017";

        case {"cec2022","cec2020"}
            use = job;

        case {"boundary","limited_budget","pooling"}
            use = [job,"targets"];

        case "figures"
            use = ["cec2017","cec2022","boundary", ...
                   "limited_budget","pooling","targets"];

        otherwise
            error('Unknown analysis task: %s', job);

    end

    needed = needed | ismember(files, use);

end


% 3. Read and check the selected tables
D = struct();

for name = files(needed)

    file = fullfile(dataDir, name + ".csv");

    T = readCSV(file, cols.(name));

    if name ~= "targets"
        checkRuns(T, name);
    end

    D.(name) = T;

end


% 4. Match target events to their parent runs
studies = ["boundary","limited_budget","pooling"];

if isfield(D, "targets")
    mustBeMember(D.targets.Study, studies);
end

for study = studies

    if isfield(D, study)

        E = D.targets(D.targets.Study == study, :);

        checkTargets(D.(study), E, study);

    end

end

if any(ismember(jobs, ["all","figures"]))
    D.dataDir = dataDir;
end

end


function T = readCSV(file, required)
% Read a CSV file and check its columns and data types.

assert(isfile(file), 'File not found: %s', file);

textCols = ["Group","Algorithm","TaskID","ProblemID", ...
            "BoundaryHandling","BestX","SharedCEC2020TaskID", ...
            "MonitorRole","H2Checkpoints","Study","Target","Evidence"];

opts = detectImportOptions(file, 'Delimiter', ',', ...
    'VariableNamingRule', 'preserve');

absent = setdiff(required, string(opts.VariableNames));

assert(isempty(absent), ...
    'Missing columns in %s: %s', file, strjoin(absent, ', '));

nums = setdiff(required, textCols);

opts = setvartype(opts, nums, 'double');

opts = setvartype(opts, intersect(required, textCols), 'string');

opts.ImportErrorRule = 'error';

T = readtable(file, opts);

optional = ["FirstHitFE","LowerInclusiveFE","UpperInclusiveFE", ...
            "FirstHitObjective","FirstHitCV","Evidence", ...
            "SharedCEC2020TaskID","H2Checkpoints"];

mandatory = setdiff(required, optional);

assert(height(T) > 0 && ~any(ismissing(T(:,mandatory)), 'all'), ...
    'Empty table or missing required values in %s.', file);

assert(~any(isinf(T{:,nums}), 'all'), ...
    'Infinite values in %s.', file);

end


function checkRuns(T, name)
% Check run identifiers and paired random seeds.

seeds = "Seed";

if ismember(name, ["cec2017","cec2022"])

    block = ["Group","Dimension","FunctionID"];

    if name == "cec2017"

        n = 51;

        seeds = ["Seed","TailSeed"];

    else

        n = 30;

        hit = ~isnan(T.FirstHitFE);

        validateattributes(T.FirstHitFE(hit), ...
            {'double'}, {'positive','integer'});

        assert(isequal(hit, T.Error < 1e-8), ...
            'Inconsistent first-hit records in CEC2022.');

    end

else

    n = 25;

    block = ["ProblemID","Budget"];

    assert(numel(unique(T.TaskID)) == height(T), ...
        'Duplicate TaskID in %s.', name);

    assert(all(ismember(T.Feasible, [0 1])), ...
        'Invalid Feasible in %s.', name);

    validateattributes(T.Budget, ...
        {'double'}, {'positive','integer'});

end

group = [block,"Algorithm"];

if ismember(name, ["boundary","limited_budget"])
    group = [group,"BoundaryHandling"];
end

[~,~,g] = unique(T(:,group));

assert(all(accumarray(g,1) == n) && ...
       all(ismember(T.RunID, 1:n)) && ...
       height(unique(T(:,[group,"RunID"]))) == height(T), ...
       'Missing or duplicate runs in %s.', name);

validateattributes(T{:,seeds}, ...
    {'double'}, {'nonnegative','integer'});

[~,first,pair] = unique(T(:,[block,"RunID"]));

assert(isequal(T{:,seeds}, T{first(pair),seeds}), ...
    'Paired seeds differ in %s.', name);

end


function checkTargets(T, E, study)
% Require one event per task and target.

[found, idx] = ismember(E.TaskID, T.TaskID);

assert(all(found), ...
    'Unknown TaskID in %s targets.', study);

rc03 = T.ProblemID == "RC03";

valid = ismember(E.Target, ["1e-2","1e-4","1e-6","1e-8"]) | ...
        (rc03(idx) & E.Target == "f<=-4529");

assert(all(valid) && ...
       height(unique(E(:,["TaskID","Target"]))) == height(E) && ...
       all(accumarray(idx,1,[height(T),1]) == 4 + rc03), ...
       'Invalid target coverage in %s.', study);


% Distinguish exact hits, interval observations and misses
b = T.Budget(idx);

f = E.FirstHitFE;

lo = E.LowerInclusiveFE;

hi = E.UpperInclusiveFE;

exact = f >= 1 & f <= b & f == fix(f) & ...
        isnan(lo) & isnan(hi);

interval = isnan(f) & lo >= 1 & lo < hi & hi <= b & ...
           lo == fix(lo) & hi == fix(hi);

miss = isnan(f) & isnan(lo) & isnan(hi);

assert(all((E.Success == 1 & (exact | interval)) | ...
           (E.Success == 0 & miss)), ...
           'Inconsistent target records in %s.', study);

end
