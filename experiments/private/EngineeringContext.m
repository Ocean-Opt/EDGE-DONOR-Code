function api = EngineeringContext(problemID,budget)
%ENGINEERINGCONTEXT Keep the paid evaluations for one constrained trial.
% Each returned function operates on the same trial-local history.

problem = problemSpec(problemID);
count = 0;
best = Inf;
X = zeros(budget,problem.D);
F = nan(budget,1);
CV = inf(budget,1);
valid = false(budget,1);
feasible = false(budget,1);

api.Problem = problem;
api.Budget = budget;
api.remaining = @remaining;
api.evaluate = @evaluate;
api.batch = @batch;
api.better = @better;
api.rank = @rankCandidates;
api.guide = @guide;
api.positions = @positions;
api.snapshot = @snapshot;

    function n = remaining()
        n = budget - count;
    end

    function x = guide()
        x = X(best,:);
    end

    function x = positions(ids)
        x = X(ids,:);
    end

    function id = evaluate(x)
        if count >= budget
            error('EDGE:Budget','Evaluation budget exhausted.');
        end
        x = x(:)';
        p = problem;
        assert(isreal(x) && numel(x) == p.D && all(x >= p.lb & x <= p.ub), ...
            'Invalid candidate for %s.',p.ID);
        [f,g,h] = p.model(x,p.number);
        count = count + 1;
        id = count;
        X(id,:) = x;
        F(id) = f;
        g = constraints(g,p.n_g);
        h = constraints(h,p.n_h);
        values = [f,g,h];
        if isreal(values) && all(isfinite(values))
            v = abs(h);
            v(v <= 1e-4) = 0;
            valid(id) = true;
            CV(id) = (sum(max(g,0)) + sum(v))/max(1,p.n_g+p.n_h);
            feasible(id) = all(g <= 0) && all(v == 0);
        elseif ~(p.number == 20 && x(1) == 0 && isreal(values) && ...
                isfinite(f) && isempty(h) && ...
                ((x(2)>0 && all(g(1:2)==Inf) && g(3)>-Inf) || ...
                (x(2)==0 && all(isnan(g(1:2))) && g(3)==Inf)))
            error('Engineering:Model','Invalid %s output at FE %d.',p.ID,id);
        end
        % The singular RC20 endpoint consumes one evaluation and stays invalid.
        if better(id,best)
            best = id;
        end
    end

    function ids = batch(population)
        assert(size(population,1) <= remaining(),'Batch exceeds budget.');
        ids = zeros(size(population,1),1);
        for k = 1:numel(ids)
            ids(k) = evaluate(population(k,:));
        end
    end

    function yes = better(a,b)
        if isinf(a) || isinf(b)
            yes = a < b;
        elseif valid(a) ~= valid(b)
            yes = valid(a);
        elseif feasible(a) ~= feasible(b)
            yes = feasible(a);
        elseif feasible(a)
            yes = F(a) < F(b);
        else
            yes = CV(a) < CV(b);
        end
    end

    function order = rankCandidates(tokens,ids)
        t = tokens(:);
        metric = CV(t);
        ok = feasible(t);
        metric(ok) = F(t(ok));
        [~,order] = sortrows([~valid(t),~ok,metric,ids(:)]);
    end

    function id = minimum(tokens)
        order = rankCandidates(tokens,1:numel(tokens));
        id = tokens(order(1));
    end

    function s = snapshot()
        assert(count == budget && isfinite(best) && valid(best), ...
            'EDGE:Incomplete','Expected a complete trial with a valid solution.');
        s.Best = best;
        s.BestX = X(best,:);
        s.F = F;
        s.CV = CV;
        s.Feasible = feasible;
        s.minimum = @minimum;
    end
end


function a = constraints(a,n)
if n==0 && isscalar(a) && a==0
    a=[];
end
assert(numel(a)==n,'Unexpected number of constraints.');
a=a(:)';
end

function p = problemSpec(id)
p.ID=char(id);
if startsWith(id,"RC")
    p.number=str2double(extractAfter(id,"RC"));
    bounds=Cal_par(p.number);
    p.lb=bounds.xmin(:)';
    p.ub=bounds.xmax(:)';
    p.n_g=bounds.g;
    p.n_h=bounds.h;
    p.model=@cec20_func;
else
    p.lb=[1 0 0 0 0];
    p.ub=[3 100 200 100 200];
    p.n_g=8;
    p.n_h=0;
    p.model=@pooling;
    switch id
        case "HAVERLY1"
            p.number=61;
        case "HAVERLY2"
            p.number=58;
            p.ub=[3 600 200 600 200];
        case "HAVERLY3"
            p.number=62;
        case "BENTAL4"
            p.number=63;
            p.lb(6)=0;
            p.ub(6)=50;
            p.n_g=10;
        otherwise
            error('Unknown problem %s.',id);
    end
end
p.D=numel(p.lb);
end

function [f,g,h] = pooling(x,num)
% Pool sulfur, two pool flows and two bypass flows. Minimize negative profit.
q=x(1); y1=x(2); y2=x(3); z1=x(4); z2=x(5);
pool=y1+y2;
high=(q-1)*pool/2;
low=(3-q)*pool/2;
direct=z1+z2;
out1=y1+z1;
out2=y2+z2;
quality=[(q-2.5)*y1-0.5*z1,(q-1.5)*y2+0.5*z2];
h=[];
if num==63
    cheap=x(6);
    other=low-cheap;
    f=6*high+15*cheap+16*other+10*direct-9*out1-15*out2;
    g=[quality,out1-100,out2-200,high-300,cheap-50, ...
       other-300,direct-300,pool-300,-other];
else
    price=16;
    if num==62
        price=13;
    end
    cap=100;
    if num==58
        cap=600;
    end
    supply=cap+200;
    f=6*high+price*low+10*direct-9*out1-15*out2;
    g=[quality,out1-cap,out2-200,high-supply,low-supply, ...
       direct-supply,pool-supply];
end
end
