function [results,events,checks] = runEngineering(study,problem,runIDs,options)
%RUNENGINEERING Repeat selected EDGE-DONOR trials for one engineering problem.

arguments
    study (1,1) string {mustBeMember(study, ...
        ["cec2020","boundary","limited_budget","pooling"])}
    problem (1,1) string
    runIDs double {mustBeVector,mustBeNonempty}
    options.Folder (1,1) string = ""
    options.Repair (1,1) string {mustBeMember(options.Repair, ...
        ["hard_clip","parent_midpoint"])} = "hard_clip"
    options.Budget (1,1) double {mustBeMember(options.Budget,[10000 25000])} = 10000
end

oldPath = path;
oldRng = rng;
restorePath = onCleanup(@() path(oldPath));
restoreRng = onCleanup(@() rng(oldRng));
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(fullfile(root,'analysis'),'-begin');

% Restrict the archive to one configuration before matching run numbers.
data = Read_Data(fullfile(root,'data'),study);
T = data.(study);
keep = T.Algorithm == "EDGE-DONOR" & T.ProblemID == problem;
if study == "boundary"
    keep = keep & T.BoundaryHandling == options.Repair;
elseif study == "limited_budget"
    keep = keep & T.BoundaryHandling == "hard_clip" & T.Budget == options.Budget;
end
T = T(keep,:);
[found,idx] = ismember(runIDs(:),T.RunID);
assert(all(found) && numel(unique(idx)) == numel(idx), ...
    'EDGE:Selection','Invalid problem, configuration or run, or repeated run ID.');
T = T(idx,:);
n = height(T);
fprintf('%s, %s. %d trial(s), %.0f evaluations in total.\n', ...
    study,problem,n,sum(T.Budget));

if study ~= "pooling"
    checkModels(options.Folder);
end
results = T;
events = table();
if study ~= "cec2020"
    E = data.targets;
    events = E(E.Study == study & ismember(E.TaskID,T.TaskID),:);
end
checks = table(T.TaskID,false(n,1),false(n,1),false(n,1), ...
    'VariableNames',{'TaskID','OutcomeOK','DesignOK','TargetsOK'});

% Only the problem, budget, seed and repair rule enter the optimization.
midpoint = study == "boundary" && options.Repair == "parent_midpoint";
for i = 1:n
    row = T(i,:);
    context = EngineeringContext(problem,row.Budget);
    assert(context.Problem.D == row.Dimension,'Dimension mismatch for %s.',row.TaskID);
    rng(row.Seed,'twister');
    constrainedDonor(context,row.Seed,midpoint);
    history = context.snapshot();

    [result,checks.OutcomeOK(i),checks.DesignOK(i)] = summarize(history,row,study);
    results(i,:) = result;
    if study == "cec2020"
        checks.TargetsOK(i) = true;
    else
        select = events.TaskID == row.TaskID;
        [hits,checks.TargetsOK(i)] = firstHits(history,events(select,:),row,study);
        events(select,:) = hits;
    end
end
checks.MatchesReference = checks.OutcomeOK & checks.DesignOK & checks.TargetsOK;
if any(~checks.MatchesReference)
    warning('EDGE:ReplayDifference','%d of %d runs differ from the archive.', ...
        nnz(~checks.MatchesReference),n);
end
end


function constrainedDonor(c,seed,midpoint)
%CONSTRAINEDDONOR EDGE-DONOR with feasibility-first selection.
lb = c.Problem.lb;
ub = c.Problem.ub;
d = c.Problem.D;
n0 = 12*d;
X = lb + (ub-lb).*rand(n0,d);
records = c.batch(X);
ids = (1:n0)';
V = zeros(n0,d);
h1 = V;
h2 = V;

while c.remaining()>0
    % The guide, p-best set and donors are frozen for each generation.
    n = size(X,1);
    guide = c.guide();
    order = c.rank(records,ids);
    elite = order(1:max(2,ceil(.1*n)));
    targets = 1:n;
    if c.remaining() < 2*n
        tail = RandStream('mt19937ar','Seed',seed+100000);
        perm = randperm(tail,n);
        targets = perm(1:ceil(c.remaining()/2));
    end

    for i = targets
        parent = X(i,:);
        pool = 1:n;
        pool(i) = [];
        pb = elite(randi(numel(elite)));
        pair = pool(randperm(n-1,2));
        raw = parent + .7.*(X(pb,:)-parent) + .7.*(X(pair(1),:)-X(pair(2),:));
        donor = repair(raw,parent,lb,ub,midpoint);
        U = parent;
        j = randi(d);
        mask = rand(1,d)<=.9;
        mask(j) = true;
        U(mask) = donor(mask);

        % Preserve the random draw order of the reported runs.
        unused = rand; %#ok<NASGU>
        e = (1/3).*rand.*(guide-parent) + (1/3).*rand.*(donor-parent);
        delta = (e-h1(i,:)) + .5.*e + 1.2.*(e-2.*h1(i,:)+h2(i,:));
        step = .7.*V(i,:) + delta;
        Q = repair(parent+step,parent,lb,ub,midpoint);

        % Evaluate Q before U. A tie keeps the earlier candidate.
        q = c.evaluate(Q);
        if c.better(q,records(i))
            records(i) = q;
        end
        if c.remaining()>0
            u = c.evaluate(U);
            if c.better(u,records(i))
                records(i) = u;
            end
        end
        V(i,:) = c.positions(records(i))-parent;
        h2(i,:) = h1(i,:);
        h1(i,:) = e;
    end

    if c.remaining()>0
        used = c.Budget - c.remaining();
        next = max(4,round(4+(n0-4)*(1-used/c.Budget)^1.5));
        order = c.rank(records,ids);
        keep = sort(order(1:next));
        ids = ids(keep);
        records = records(keep);
        V = V(keep,:);
        h1 = h1(keep,:);
        h2 = h2(keep,:);
        X = c.positions(records);
    end
end
end

function y = repair(y,parent,lb,ub,midpoint)
if midpoint
    low = y<lb;
    high = y>ub;
    y(low) = (parent(low)+lb(low))/2;
    y(high) = (parent(high)+ub(high))/2;
else
    y = min(ub,max(lb,y));
end
end


function [r,ok,designOK] = summarize(c,row,study)
% Only metadata and reference targets are reused from the input.
r = row;
id = c.Best;
x = c.BestX;
designOK = closeEnough(x,jsondecode(row.BestX));
r.BestX = string(jsonencode(x));
r.Feasible = double(c.Feasible(id));
ok = r.Feasible==row.Feasible;
if study=="pooling"
    r.Profit = -c.F(id);
    r.BestFE = id;
    ok = ok && closeEnough(r.Profit,row.Profit) && id==row.BestFE;
    r.H2Checkpoints = string(missing);
    if row.ProblemID=="HAVERLY2"
        checkpoints = [30000;50000;100000];
        snapshot = zeros(3,3);
        for j=1:3
            k = c.minimum(1:checkpoints(j));
            snapshot(j,:) = [checkpoints(j),c.F(k),c.CV(k)];
        end
        r.H2Checkpoints = string(jsonencode(snapshot));
        ok = ok && closeEnough(snapshot,jsondecode(row.H2Checkpoints));
    end
else
    r.BestF = c.F(id);
    ok = ok && closeEnough(r.BestF,row.BestF);
end
if study=="cec2020"
    r.MeanCV = c.CV(id);
    ok = ok && closeEnough(r.MeanCV,row.MeanCV);
else
    r.FirstFeasibleFE = NaN;
    k = find(c.Feasible,1);
    if ~isempty(k)
        r.FirstFeasibleFE = k;
    end
    ok = ok && isequaln(r.FirstFeasibleFE,row.FirstFeasibleFE);
    if study=="boundary"
        r.MonitorRole = "same_execution";
    end
end
end

function [H,ok] = firstHits(c,E,row,study)
% A replay observes every paid FE, even for interval-censored archive rows.
if study=="pooling"
    reference = -row.ReferenceProfit;
else
    reference = row.ReferenceF;
end
H = E;
H{:,["FirstHitFE","LowerInclusiveFE","UpperInclusiveFE", ...
     "FirstHitObjective","FirstHitCV"]} = nan(height(E),5);
H.Evidence(:) = "per_paid_evaluation";
ok = true;
for j=1:height(E)
    if E.Target(j)=="f<=-4529"
        pass = c.F<=-4529;
    else
        pass = abs(c.F-reference)<=str2double(E.Target(j));
    end
    k = find(c.Feasible & pass,1);
    H.Success(j) = double(~isempty(k));
    ok = ok && H.Success(j)==E.Success(j);
    if isempty(k)
        continue
    end
    H.FirstHitFE(j) = k;
    H.FirstHitObjective(j) = c.F(k);
    H.FirstHitCV(j) = c.CV(k);
    ok = ok && (k==E.FirstHitFE(j) || ...
        (k>=E.LowerInclusiveFE(j) && k<=E.UpperInclusiveFE(j))) && ...
        (isnan(E.FirstHitObjective(j)) || closeEnough(c.F(k),E.FirstHitObjective(j))) && ...
        (isnan(E.FirstHitCV(j)) || closeEnough(c.CV(k),E.FirstHitCV(j)));
end
end

function yes = closeEnough(a,b)
a = a(:);
b = b(:);
yes = numel(a)==numel(b) && all(abs(a-b)<=8*eps(max(1,abs(b))));
end


function checkModels(folder)
% Resolve and verify the two official RC model files.
if folder == ""
    folder = string(getenv('CEC2020_DIR'));
end
if folder ~= ""
    assert(isfolder(folder),'Set folder in the script or define CEC2020_DIR.');
    addpath(folder,'-begin');
end
digests.cec20_func = 'ba127ffe663b9b6a0f64012f01db357925476e86b15ad7b846fd0f00f8d528df';
digests.Cal_par = '6d072ef1beb4d467e4e63183fcc7aa983faa652c1acaf32e2aa6f3d1ef70a720';
for name = ["Cal_par","cec20_func"]
    file = which(name);
    assert(~isempty(file),'Engineering:MissingDependency', ...
        'Missing %s.m. See experiments/README.md.',name);
    fid = fopen(file,'rb');
    assert(fid>=0,'Unable to read %s.',file);
    release = onCleanup(@()fclose(fid));
    md = java.security.MessageDigest.getInstance('SHA-256');
    md.update(fread(fid,Inf,'*uint8'));
    clear release
    hash = reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]);
    assert(strcmpi(hash,digests.(name)),'Engineering:VersionMismatch', ...
        'Unexpected version of %s. Check source bytes and MATLAB path.',file);
end
end
