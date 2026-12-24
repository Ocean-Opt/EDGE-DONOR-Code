% Repeat a pooling trial using the built-in model.
problem = "HAVERLY1";    % HAVERLY1, HAVERLY2, HAVERLY3 or BENTAL4
runs = 1;                % Choose from 1:25

[results,events,checks] = runEngineering("pooling",problem,runs);
disp(checks)
