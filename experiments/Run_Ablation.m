% Repeat a mechanism ablation. Each selected variant runs separately.
D = 30;                  % Main study at 30, integral ablation at 10, 20, 50 or 100
functionIDs = 1;         % CEC2017 [1 3:30] or CEC2022 1:12
runs = 1;                % CEC2017 1:51 or CEC2022 1:30
variants = "NE";         % At D = 30, see the list below. Otherwise use "noI".
folder = "";             % Empty uses CEC2017_DIR or CEC2022_DIR

% NE, NG, NORM, TRIAL, NH05, NH27, SUCCESS, NoV, DE2, noP, noI, noD.
% Include "EDGE-DONOR" for a paired full run, e.g. ["EDGE-DONOR","NE"].
results = runBenchmark(D,functionIDs,runs,variants,folder);
disp(results)
