% Repeat one of the eight CEC2020 constrained problems.
problem = "RC03";        % RC03, RC04, RC15, RC16, RC19, RC20, RC24 or RC45
runs = 1;                % Choose from 1:25
folder = "";             % Empty uses CEC2020_DIR or the MATLAB path

[results,events,checks] = runEngineering("cec2020",problem,runs,Folder=folder);
disp(checks)
