function results = runBenchmark(D, functionIDs, runs, algorithms, folder)
%RUNBENCHMARK Rerun selected EDGE-DONOR trials using the archived seeds.

arguments
    D (1,1) double {mustBeMember(D,[10 20 30 50 100])}
    functionIDs double {mustBeVector,mustBeNonempty}
    runs double {mustBeVector,mustBeNonempty}
    algorithms string {mustBeVector,mustBeNonempty} = "EDGE-DONOR"
    folder (1,1) string = ""
end

if D <= 20
    suite = 2022;
    binary = 'cec22_test_func';
    validIDs = 1:12;
    budget = 200000 + 800000*(D == 20);
    optimum = [300 400 600 800 900 1800 2000 2200 2300 2400 2600 2700];
else
    suite = 2017;
    binary = 'cec17_func';
    validIDs = [1 3:30];
    budget = 10000*D;
    optimum = 100*(1:30);
end
assert(all(ismember(functionIDs,validIDs)), ...
    'EDGE:Function','Invalid CEC%d function ID.',suite);

% Each algorithm has one source group at a given dimension.
if D == 30
    group = "Ablation";
    variants = ["NE","NG","NORM","TRIAL","NH05","NH27", ...
                "SUCCESS","NoV","DE2","noP","noI","noD"];
else
    group = "IntegralAblation";
    variants = "noI";
end
assert(all(ismember(algorithms,["EDGE-DONOR",variants])), ...
    'EDGE:Algorithm','Unsupported variant for D = %d.',D);

here = fileparts(mfilename('fullpath'));
root = fileparts(fileparts(here));
oldDir = pwd;
oldPath = path;
oldRng = rng;
cleanup = onCleanup(@() restore(oldDir,oldPath,oldRng));
addpath(root,fullfile(root,'analysis'),'-begin');

name = "cec" + suite;
data = Read_Data(fullfile(root,'data'),name);
T = data.(name);
isFull = T.Algorithm == "EDGE-DONOR";
T = T(T.Dimension == D & ((isFull & T.Group == "Main") | ...
    (~isFull & T.Group == group)),:);

% Preserve the requested function, replicate and algorithm order.
[~,fi] = ismember(T.FunctionID,functionIDs);
[~,ri] = ismember(T.RunID,runs);
[~,ai] = ismember(T.Algorithm,algorithms);
selected = fi > 0 & ri > 0 & ai > 0;
[~,order] = sortrows([fi(selected),ri(selected),ai(selected)]);
T = T(selected,:);
T = T(order,:);
n = height(T);
assert(n == numel(functionIDs)*numel(runs)*numel(algorithms), ...
    'EDGE:Selection','A trial is unavailable or a selector is repeated.');
fprintf('CEC%d, D = %d. %d trial(s), at most %.0f evaluations in total.\n', ...
    suite,D,n,n*budget);

% Official MEX files resolve input_data relative to the current folder.
if folder == ""
    folder = string(getenv(sprintf('CEC%d_DIR',suite)));
end
assert(folder ~= "" && isfolder(folder),'EDGE:Benchmark', ...
    'Set folder in the script or define CEC%d_DIR. See experiments/README.md.',suite);
verifyBenchmark(suite,folder,here);
cd(folder);
if suite == 2017
    clear cec17_func
    T.FirstHitFE = nan(n,1);
else
    clear cec22_test_func
    T.TailSeed = nan(n,1);
end
assert(strcmpi(which(binary),fullfile(pwd,[binary '.' mexext])), ...
    'EDGE:Benchmark','Incorrect benchmark binary on the MATLAB path.');
objective = str2func(binary);

% The solver receives settings and seeds only.
tasks = T(:,{'Group','Dimension','FunctionID','Algorithm','RunID','Seed','TailSeed'});
results = tasks;
results.ActualFEs = zeros(n,1);
results.Error = nan(n,1);
results.FirstHitFE = nan(n,1);
results.ReferenceError = T.Error;
results.ReferenceHitFE = T.FirstHitFE;
results.MatchesReference = false(n,1);

for j = 1:n
    target = optimum(tasks.FunctionID(j));
    [best,used,hit] = runTrial(objective,tasks(j,:),suite,budget,target);
    err = best - target;
    tolerance = 4*eps(max([1,abs(target),abs(best)]));
    results.ActualFEs(j) = used;
    results.Error(j) = err;
    results.FirstHitFE(j) = hit;
    results.MatchesReference(j) = isequaln(hit,T.FirstHitFE(j)) && ...
        abs(err - T.Error(j)) <= tolerance;
end
if any(~results.MatchesReference)
    warning('EDGE:ReplayDifference','%d of %d runs differ from the archive.', ...
        nnz(~results.MatchesReference),n);
end
end


function [best,used,hit] = runTrial(objective,task,suite,budget,target)
% Count each evaluation before testing the stopping conditions.
D = task.Dimension;
fid = task.FunctionID;
id = task.Algorithm;
seed = task.Seed;
tail = task.TailSeed;
used = 0;
hit = NaN;
best = Inf;
rng(seed,'twister');

try
    if id == "EDGE-DONOR" && suite == 2017
        EDGE_DONOR(@evaluate,-100,100,D,budget,seed,tail);
    else
        % CEC2022 continues the main stream in the final partial round.
        runVariant(@evaluate,D,budget,seed,tail,id);
    end
catch exception
    if ~strcmp(exception.identifier,'EDGE:Stop')
        rethrow(exception)
    end
end

assert(used == budget || (suite == 2022 && used == hit), ...
    'EDGE:Incomplete','The solver stopped before reaching the target or budget.');

    function y = evaluate(x)
        assert(used < budget && numel(x) == D && isreal(x) && all(isfinite(x(:))), ...
            'EDGE:Candidate','Invalid candidate or exhausted budget.');
        y = objective(reshape(x,D,1),fid);
        assert(isscalar(y) && isreal(y) && isfinite(y), ...
            'EDGE:Objective','Invalid benchmark evaluation.');

        used = used + 1;
        if y < best
            best = y;
        end
        if suite == 2022 && best - target < 1e-8
            hit = used;
        end
        if used == budget || ~isnan(hit)
            error('EDGE:Stop','Terminal evaluation reached.');
        end
    end
end


function runVariant(evaluate,D,budget,seed,tailSeed,variant)
%RUNVARIANT Apply the study's ablation settings and terminal-round convention.
% CEC2017 uses a separate tail seed. CEC2022 continues the main stream.
% The shared evaluation callback stops a run immediately at its final call.

stream = RandStream('mt19937ar','Seed',seed);
initialSize = 12*D;
N = initialSize;
X = -100 + rand(stream,N,D).*200;
id = (1:N).';
fitness = zeros(N,1);
displacement = zeros(N,D);
previous = displacement;
older = displacement;

for i = 1:N
    fitness(i) = evaluate(X(i,:));
end
[best,j] = min(fitness);
bestX = X(j,:);
used = N;

kp = double(variant ~= "noP");
ki = 0.5 * (variant ~= "noI");
kd = 1.2 * (variant ~= "noD");

while used < budget
    remaining = budget - used;
    if remaining >= 2*N
        targets = 1:N;
    else
        tail = stream;
        if isfinite(tailSeed)
            tail = RandStream('mt19937ar','Seed',tailSeed);
        end
        order = randperm(tail,N);
        targets = order(1:ceil(remaining/2));
    end

    % Freeze all generation inputs until every selected parent is processed.
    guide = bestX;
    [~,rank] = sortrows([fitness,id]);
    elite = rank(1:max(2,ceil(0.1*N)));
    nextX = X;
    nextF = fitness;
    nextSignal = previous;

    for i = targets
        parent = X(i,:);
        [U,donor] = proposal(X,i,elite,stream);

        % Preserve the random number sequence used in the reported experiments.
        unusedDraw = rand(stream); %#ok<NASGU>
        rhoG = rand(stream);
        rhoD = rand(stream);

        if variant == "DE2"
            % This control evaluates a second independent trial before U.
            Q = proposal(X,i,elite,stream);
        else
            direction = donor - parent;
            if variant == "TRIAL"
                direction = U - parent;
            elseif variant == "NORM"
                scale = max(abs(direction));
                if scale > 0
                    ratio = norm((U-parent)./scale,2) / norm(direction./scale,2);
                    direction = ratio .* direction;
                end
            end

            globalTerm = (1/3).*rhoG.*(guide-parent);
            donorTerm = (1/3).*rhoD.*direction;
            if variant == "NE"
                donorTerm(:) = 0;
            elseif variant == "NG"
                globalTerm(:) = 0;
            end

            signal = globalTerm + donorTerm;
            switch variant
                case "NH05"
                    delta = 0.5.*signal;
                case "NH27"
                    delta = 2.7.*signal;
                otherwise
                    h1 = previous(i,:);
                    delta = kp.*(signal-h1) + ki.*signal + ...
                        kd.*(signal-2.*h1+older(i,:));
            end
            step = delta;
            if variant ~= "NoV"
                step = 0.7.*displacement(i,:) + delta;
            end
            Q = min(100,max(-100,parent+step));
            nextSignal(i,:) = signal;
        end

        % Strict improvements give tie priority to the parent, then Q, then U.
        fq = evaluate(Q);
        used = used + 1;
        if fq < nextF(i)
            nextX(i,:) = Q;
            nextF(i) = fq;
        end
        if used < budget
            fu = evaluate(U);
            used = used + 1;
            if fu < nextF(i)
                nextX(i,:) = U;
                nextF(i) = fu;
            end
        end
        if nextF(i) < best
            best = nextF(i);
            bestX = nextX(i,:);
        end
        if variant == "SUCCESS" && nextF(i) == fitness(i)
            nextSignal(i,:) = 0;
        end
    end

    displacement = nextX - X;
    older = previous;
    previous = nextSignal;
    X = nextX;
    fitness = nextF;

    % Preserve the original order and identifiers of surviving parents.
    nextSize = max(4,round(4+(initialSize-4)*(1-used/budget)^1.5));
    if nextSize < N
        [~,rank] = sortrows([fitness,id]);
        keep = sort(rank(1:nextSize));
        X = X(keep,:);
        fitness = fitness(keep);
        displacement = displacement(keep,:);
        previous = previous(keep,:);
        older = older(keep,:);
        id = id(keep);
        N = nextSize;
    end
end
end


function [trial,donor] = proposal(X,i,elite,stream)
[N,D] = size(X);
pool = 1:N;
pool(i) = [];
pbest = elite(randi(stream,numel(elite)));
r = pool(randperm(stream,N-1,2));

donor = X(i,:) + 0.7.*(X(pbest,:)-X(i,:)) + 0.7.*(X(r(1),:)-X(r(2),:));
donor = min(100,max(-100,donor));
forced = randi(stream,D);
mask = rand(stream,1,D) <= 0.9;
mask(forced) = true;
trial = X(i,:);
trial(mask) = donor(mask);
end


function verifyBenchmark(suite,folder,here)
% Compare the selected suite with the Windows R2024b reference.
ref = readtable(fullfile(here,'ReferenceFiles.csv'),'TextType','string');
report = ref(ref.Suite == suite,{'File','SHA256'});
assert(~isempty(report),'EDGE:Benchmark','No reference files for CEC%d.',suite);
report.File = replace(report.File,".mexw64","." + string(mexext));
report.Status = repmat("missing",height(report),1);

for i = 1:height(report)
    file = fullfile(folder,report.File(i));
    if ~isfile(file)
        continue
    end
    if strcmpi(fileDigest(file),report.SHA256(i))
        report.Status(i) = "match";
    else
        report.Status(i) = "different";
    end
end

if any(report.Status ~= "match")
    bad = report(report.Status ~= "match",{'File','Status'});
    disp(bad(1:min(height(bad),5),:));
    warning('EDGE:BenchmarkFiles', ...
        '%d files differ from the Windows reference or are missing.',height(bad));
end
assert(~any(report.Status == "missing"),'EDGE:Benchmark', ...
    'The CEC%d installation is incomplete.',suite);
end


function digest = fileDigest(file)
fid = fopen(file,'rb');
assert(fid >= 0,'EDGE:File','Cannot read %s.',file);
cleanup = onCleanup(@() fclose(fid));
md = java.security.MessageDigest.getInstance('SHA-256');
md.update(fread(fid,Inf,'*uint8'));
digest = reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]);
end


function restore(folder,oldPath,oldRng)
cd(folder);
path(oldPath);
rng(oldRng);
end
