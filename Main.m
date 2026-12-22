% EDGE-DONOR: A simple example for continuous optimization
% Run this script with EDGE_DONOR.m in the same directory.

% Problem definition
objective = @(x) sum(x.^2);    % Sphere function
D = 5;                         % Problem dimension
lb = -5.12;                    % Lower bound
ub = 5.12;                     % Upper bound

% Optimization settings
budget = 1201;                 % Maximum number of function evaluations
seed = 42;                     % Random seed for reproducibility

% Run EDGE-DONOR
[bestX, bestF, info] = EDGE_DONOR(objective, lb, ub, D, budget, seed);

% Display results
fprintf('Best objective value: %.12g\n', bestF);
fprintf('Function evaluations: %d\n', info.evaluations);
disp('Best solution:');
disp(bestX);