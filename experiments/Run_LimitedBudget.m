% Use the selected budget from initialization on RC03 or RC32.
problem = "RC03";
budget = 10000;          % 10000 or 25000
runs = 1;                % Choose from 1:25
folder = "";             % Empty uses CEC2020_DIR or the MATLAB path

[results,events,checks] = runEngineering("limited_budget",problem,runs, ...
    Budget=budget,Folder=folder);
disp(checks)
