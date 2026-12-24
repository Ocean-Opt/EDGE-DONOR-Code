% Repeat a boundary repair trial on RC03 or RC32.
problem = "RC03";
repair = "hard_clip";    % "hard_clip" or "parent_midpoint"
runs = 1;                % Choose from 1:25
folder = "";             % Empty uses CEC2020_DIR or the MATLAB path

[results,events,checks] = runEngineering("boundary",problem,runs, ...
    Repair=repair,Folder=folder);
disp(checks)
