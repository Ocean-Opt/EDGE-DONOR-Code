function [bestX, bestF, info] = EDGE_DONOR(objective, lb, ub, D, budget, seed, tailSeed)
%EDGE_DONOR Minimize a deterministic function subject to box constraints.
%   [bestX, bestF, info] = EDGE_DONOR(objective, lb, ub, D, budget, seed)
%   [bestX, bestF, info] = EDGE_DONOR(objective, lb, ub, D, budget, seed, tailSeed)
%
%   objective accepts a 1-by-D row vector and returns a finite real scalar.
%   Each bound may be a scalar or a vector with D elements.
%   budget is the exact number of evaluations, including initialization.
%   It must be an integer greater than or equal to 12*D.
%   seed and tailSeed are integers in [0, 2^32 - 1].
%   tailSeed controls only the target order in a final partial round.
%   Its default value is mod(seed + 1, 2^32).
%
%   bestX is the best row vector found, and bestF is its objective value.
%   info reports evaluation counts and population sizes.

    % Input validation
    narginchk(6, 7);

    if ~isa(objective, 'function_handle')
        error('EDGE_DONOR:Objective', 'Supply a function handle.');
    end

    validateattributes(D, {'numeric'}, ...
        {'real', 'finite', 'scalar', 'integer', 'positive'});
    D = double(D);

    initialSize = 12 * D;

    validateattributes(budget, {'numeric'}, ...
        {'real', 'finite', 'scalar', 'integer', '>=', initialSize, '<=', flintmax});
    budget = double(budget);

    seed = checkedSeed(seed);

    if nargin < 7
        tailSeed = mod(seed + 1, 2^32);
    else
        tailSeed = checkedSeed(tailSeed);
    end

    lb = boundRow(lb, D);
    ub = boundRow(ub, D);

    if any(lb >= ub) || any(~isfinite(ub - lb))
        error('EDGE_DONOR:Bounds', ...
            'Each coordinate needs a positive finite interval width.');
    end

    % Algorithm parameters
    minSize = 4;              % Minimum population size
    reductionExponent = 1.5; % Population reduction exponent
    eliteFraction = 0.1;      % Elite fraction
    minElite = 2;             % Minimum number of elite individuals
    F = 0.7;                  % Mutation factor
    CR = 0.9;                 % Crossover probability
    alpha = 1/3;              % Signal weight
    Kp = 1.0;                 % Proportional gain
    Ki = 0.5;                 % Integral gain
    Kd = 1.2;                 % Derivative gain
    omega = 0.7;              % Weight of the previous displacement

    % Initialize the population and feedback state
    mainStream = RandStream('mt19937ar', 'Seed', seed);
    population = lb + rand(mainStream, initialSize, D) .* (ub - lb);
    ids = (1:initialSize)';
    populationSize = initialSize;

    fitness = zeros(initialSize, 1);
    displacement = zeros(initialSize, D);
    history1 = displacement;
    history2 = displacement;

    used = 0;
    bestF = Inf;
    bestX = [];

    for target = 1:initialSize
        fitness(target) = evaluate(population(target, :));
    end

    evaluatedQ = 0;
    evaluatedU = 0;

    % Main optimization loop
    while used < budget

        remaining = budget - used;
        fullRound = remaining >= 2 * populationSize;

        if fullRound
            targets = 1:populationSize;
        else
            % Randomize the target order for the final partial round.
            tailStream = RandStream('mt19937ar', 'Seed', tailSeed);
            order = randperm(tailStream, populationSize);
            tailTargets = ceil(remaining / 2);
            targets = order(1:tailTargets);
        end

        % Freeze the guide and elite set for the entire round.
        guide = bestX;
        [~, rankOrder] = sortrows([fitness, ids], [1 2]);

        eliteCount = min(populationSize, ...
            max(minElite, ceil(eliteFraction * populationSize)));

        elite = rankOrder(1:eliteCount);

        % Store updates separately so every target sees the same population.
        nextX = population;
        nextF = fitness;
        nextDisplacement = displacement;
        nextH1 = history1;
        nextH2 = history2;

        for target = targets

            parent = population(target, :);

            % Generate the direct trial U and the projected donor.
            [trialU, donor] = proposal(population, target, lb, ub, ...
                elite, mainStream, F, CR);

            % Preserve the random number sequence used in the reported experiments.
            unusedDraw = rand(mainStream); %#ok<NASGU>
            rhoG = rand(mainStream);
            rhoD = rand(mainStream);

            % Combine the global and donor signals.
            globalTerm = alpha .* rhoG .* (guide - parent);
            donorTerm = alpha .* rhoD .* (donor - parent);
            signal = globalTerm + donorTerm;

            % Generate the feedback trial Q.
            h1 = history1(target, :);
            h2 = history2(target, :);

            delta = Kp .* (signal - h1) ...
                + Ki .* signal ...
                + Kd .* (signal - 2 .* h1 + h2);

            rawStep = omega .* displacement(target, :) + delta;
            trialQ = project(parent + rawStep, lb, ub);

            % Evaluate Q first. Ties favor the parent, then Q, then U.
            fQ = evaluate(trialQ);
            evaluatedQ = evaluatedQ + 1;

            chosen = parent;
            chosenF = fitness(target);

            if fQ < chosenF
                chosen = trialQ;
                chosenF = fQ;
            end

            if used < budget
                fU = evaluate(trialU);
                evaluatedU = evaluatedU + 1;

                if fU < chosenF
                    chosen = trialU;
                    chosenF = fU;
                end
            end

            % Keep the signal history even when the parent survives.
            nextX(target, :) = chosen;
            nextF(target) = chosenF;
            nextDisplacement(target, :) = chosen - parent;
            nextH2(target, :) = h1;
            nextH1(target, :) = signal;

        end

        % Apply all updates synchronously.
        population = nextX;
        fitness = nextF;
        displacement = nextDisplacement;
        history1 = nextH1;
        history2 = nextH2;

        % Reduce the population only after a complete round.
        if fullRound

            nextSize = max(minSize, round(minSize + (initialSize - minSize) ...
                * (1 - used / budget)^reductionExponent));

            if nextSize < populationSize

                % Break fitness ties by permanent ID and preserve survivor order.
                [~, rankOrder] = sortrows([fitness, ids], [1 2]);
                keep = sort(rankOrder(1:nextSize));

                population = population(keep, :);
                fitness = fitness(keep);
                displacement = displacement(keep, :);
                history1 = history1(keep, :);
                history2 = history2(keep, :);
                ids = ids(keep);

                populationSize = nextSize;

            end
        end
    end

    % Verify the evaluation budget.
    assert(used == budget && used == initialSize + evaluatedQ + evaluatedU);

    % Report evaluation counts and population sizes.
    info = struct( ...
        'evaluations', used, ...
        'initialSize', initialSize, ...
        'finalSize', populationSize, ...
        'evaluatedQ', evaluatedQ, ...
        'evaluatedU', evaluatedU);

    % Update the best solution immediately after each evaluation.
    function value = evaluate(position)

        value = objective(position);

        validateattributes(value, {'numeric'}, ...
            {'real', 'finite', 'scalar'});

        value = double(value);
        used = used + 1;

        if value < bestF
            bestF = value;
            bestX = position;
        end

    end
end


function [trial, donor] = proposal(population, target, lb, ub, elite, stream, F, CR)
    % Current-to-pbest/1 mutation
    [n, D] = size(population);

    pool = 1:n;
    pool(target) = [];

    pbest = elite(randi(stream, numel(elite)));
    indices = pool(randperm(stream, numel(pool), 2));

    parent = population(target, :);

    raw = parent + F .* (population(pbest, :) - parent) ...
        + F .* (population(indices(1), :) - population(indices(2), :));

    donor = project(raw, lb, ub);

    % Binomial crossover with one forced donor coordinate
    forced = randi(stream, D);
    mask = rand(stream, 1, D) <= CR;
    mask(forced) = true;

    trial = parent;
    trial(mask) = donor(mask);
    trial = project(trial, lb, ub);
end


function x = project(x, lb, ub)
    % Project each coordinate onto its feasible interval.
    x = min(ub, max(lb, x));
end


function b = boundRow(b, D)
    % Convert a scalar or vector bound to a 1-by-D row vector.
    validateattributes(b, {'numeric'}, {'real', 'finite', 'vector'});

    b = double(b(:)');

    if isscalar(b)
        b = repmat(b, 1, D);
    elseif numel(b) ~= D
        error('EDGE_DONOR:Bounds', ...
            'Supply a scalar bound or one value per coordinate.');
    end
end


function seed = checkedSeed(seed)
    % Validate the random seed.
    validateattributes(seed, {'numeric'}, ...
        {'real', 'finite', 'scalar', 'integer', '>=', 0, '<=', 2^32 - 1});

    seed = double(seed);
end
