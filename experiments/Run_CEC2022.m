% Repeat a CEC2022 trial. Stop at the first error below 1e-8 or the budget.
D = 10;                  % 10 or 20
functionIDs = 1;         % Choose from 1:12
runs = 1;                % Choose from 1:30
folder = "";             % Empty uses CEC2022_DIR

mustBeMember(D,[10 20])
results = runBenchmark(D,functionIDs,runs,"EDGE-DONOR",folder);
disp(results)
