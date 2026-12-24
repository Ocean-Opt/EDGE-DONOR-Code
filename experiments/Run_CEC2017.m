% Repeat a CEC2017 trial. Edit the settings to select other trials.
D = 30;                  % 30, 50 or 100
functionIDs = 1;         % Choose from [1 3:30]
runs = 1;                % Choose from 1:51
folder = "";             % Empty uses CEC2017_DIR

mustBeMember(D,[30 50 100])
results = runBenchmark(D,functionIDs,runs,"EDGE-DONOR",folder);
disp(results)
