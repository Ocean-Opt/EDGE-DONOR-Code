function results = Run_Analysis(task, dataDir, outputDir)
%RUN_ANALYSIS Reproduce paper results from saved experimental data.
%
%   Run_Analysis                       All tables and figures
%   Run_Analysis('tables')             All tables only
%   Run_Analysis('cec2017')            CEC2017 main comparison
%   Run_Analysis('figures')            All figures only

arguments
    task      (1,1) string = "all"
    dataDir   (1,1) string = ""
    outputDir (1,1) string = ""
end

% 1. Locate the input and output directories
root = fileparts(fileparts(mfilename('fullpath')));

if dataDir == ""
    dataDir = fullfile(root, "data");
end

if outputDir == ""
    outputDir = fullfile(root, "generated");
end

% 2. Select the analysis tasks
task = lower(strtrim(task));

tableJobs = ["design", "cec2017", "cec2017_supplementary", ...
             "cec2022", "ablation", "cec2020", ...
             "boundary", "limited_budget", "pooling"];

switch task
    case "all"
        jobs = [tableJobs, "figures"];

    case "tables"
        jobs = tableJobs;

    otherwise
        mustBeMember(task, [tableJobs, "figures"]);
        jobs = task;
end

% 3. Load and validate the required data
D = Read_Data(dataDir, jobs);

results = struct();

% 4. Run each selected analysis
for job = jobs

    fprintf('Running %s...\n', job);

    switch job

        case "design"
            out = struct('settings', ...
                benchmarkDesign(D.cec2017, D.cec2022));

        case "cec2017"
            out = Analyze_CEC2017( ...
                selectGroup(D.cec2017, "Main"));

        case "cec2017_supplementary"
            out = Analyze_CEC2017_Supplementary( ...
                selectGroup(D.cec2017, "Supplementary"));

        case "cec2022"
            out = Analyze_CEC2022( ...
                selectGroup(D.cec2022, ["Main", "Supplementary"]));

        case "ablation"
            out = Analyze_Ablation( ...
                selectGroup(D.cec2017, ["Ablation", "IntegralAblation"]), ...
                selectGroup(D.cec2022, "IntegralAblation"));

        case "cec2020"
            out = Analyze_CEC2020(D.cec2020);

        case "boundary"
            out = Analyze_Boundary( ...
                D.boundary, D.targets(D.targets.Study == job, :));

        case "limited_budget"
            out = Analyze_LimitedBudget( ...
                D.limited_budget, D.targets(D.targets.Study == job, :));

        case "pooling"
            out = Analyze_Pooling( ...
                D.pooling, D.targets(D.targets.Study == job, :));

        case "figures"
            figDir = fullfile(outputDir, "figures");

            if ~isfolder(figDir)
                mkdir(figDir);
            end

            Make_Figures(D, figDir);

            results.figures = figDir;

            continue
    end

    % 5. Store and export the result tables
    results.(job) = out;

    tableDir = fullfile(outputDir, "tables");

    if ~isfolder(tableDir)
        mkdir(tableDir);
    end

    for name = string(fieldnames(out))'

        file = fullfile(tableDir, job + "_" + name + ".csv");

        writetable(out.(name), file);

    end
end

end


function T = selectGroup(T, groups)
% Select records belonging to the specified experimental groups.

T = T(ismember(T.Group, groups), :);

end


function T = benchmarkDesign(A, B)
% Table 1. Evaluation budgets follow the benchmark protocol.

Suite = ["CEC2017"; "CEC2017"; "CEC2017"; "CEC2022"; "CEC2022"];

Dimension = [30; 50; 100; 10; 20];

Budget = [300000; 500000; 1000000; 200000; 1000000];

Functions = zeros(5, 1);
RunsPerFunction = zeros(5, 1);

for k = 1:5

    if Suite(k) == "CEC2017"
        X = A;
    else
        X = B;
    end

    mask = X.Group == "Main" & ...
           X.Dimension == Dimension(k) & ...
           X.Algorithm == "EDGE-DONOR";

    Functions(k) = numel(unique(X.FunctionID(mask)));

    RunsPerFunction(k) = numel(unique(X.RunID(mask)));

end

T = table(Suite, Dimension, Functions, RunsPerFunction, Budget);

end
