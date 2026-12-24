# EDGE-DONOR

MATLAB code and archived observations for **EDGE-DONOR: An Error-Guided Differential Greedy Evolutionary Algorithm with Dual-Representation Feedback**, by Hongyi Ren and Qingyun Yang.

Open the repository root in MATLAB. The standalone optimizer and the analyses run offline with base MATLAB. The reference environment is MATLAB R2024b on Windows.

| Goal | Where to start | What runs |
| --- | --- | --- |
| Try the optimizer | [Main.m](Main.m) | A five-variable Sphere example with 1,201 function evaluations |
| Use your own objective | [EDGE_DONOR.m](EDGE_DONOR.m) | A self-contained optimizer for box constraints |
| Rebuild the paper tables and figures | [Run_Analysis.m](analysis/Run_Analysis.m) | Statistics and plots for all archived methods, without new optimization runs |
| Repeat an experiment | [Experiment guide](experiments/README.md) | One EDGE-DONOR or ablation trial per script by default |

The repository includes results for all comparison methods. The executable experiments cover EDGE-DONOR and its ablations. The [experiment guide](experiments/README.md#comparison-methods) gives sources and settings for the other methods. The distribution excludes their source code and the official CEC software.

## Use the optimizer

Run `Main` for the example or supply a deterministic objective that maps a row vector to a finite real scalar. The following call uses vector bounds and an explicit seed for the final partial round.

```matlab
f = @(x) (1-x(1))^2 + 100*(x(2)-x(1)^2)^2;
[bestX,bestF,info] = EDGE_DONOR(f,[-2 -1],[2 3],2,1001,42,43);
disp([bestF info.evaluations])
```

The inputs after the objective are the lower and upper bounds, dimension, evaluation budget, seed and optional `tailSeed`. Scalar bounds apply to every coordinate. Initialization uses `12*D` evaluations and counts toward the budget. The standalone solver uses the full budget. The optional seed controls the order of targets in a final partial round and defaults to `mod(seed+1,2^32)`.

## Rebuild tables and figures

[Run_Analysis](analysis/Run_Analysis.m) reads the archived observations, checks run pairing and calculates the results without starting an optimizer. The default output directory is `generated/`. The commented alternatives select a subset.

```matlab
addpath('analysis')
R = Run_Analysis;               % All 26 CSV files and 12 vector PDFs
% R = Run_Analysis('tables');   % Tables only
% Run_Analysis('figures');      % Figures only
% R = Run_Analysis('cec2020');  % One study
```

The two optional directory arguments let you keep separate snapshots, for example `Run_Analysis('tables',fullfile(pwd,'data'),fullfile(pwd,'generated','check'))`. Repeating a job replaces its output files in the selected location. It leaves the input files unchanged.

### Table index

The datasets in `generated/tables/` hold the numerical results for ten main and twenty supplementary tables. Each filename takes the form `<job>_<suffix>.csv`. The same output can supply several printed tables by filtering on dimension, function, group or algorithm. For example, `cec2020_summary.csv` supplies Table 6. CSVs retain extra statistics and use full numerical columns in place of manuscript formatting.

| Job passed to `Run_Analysis` | Paper tables | Output suffixes |
| --- | --- | --- |
| `design` | 1 | settings |
| `cec2017` | 2, S1–S9 | summary, statistics, comparisons |
| `cec2017_supplementary` | S12–S14 | statistics, summary |
| `cec2022` | 3, S10–S11, S15–S16 | statistics, summary, friedman |
| `ablation` | 4, S17–S19 | statistics, summary, efficiency |
| `cec2020` | 5–6 | statistics, summary, friedman, paired |
| `boundary` | 7–8 | rc03, rc32, attainment |
| `limited_budget` | 9, S20 | statistics, endpoints, paired, targets |
| `pooling` | 10 | summary, statistics, paired |

[EdgeStats](analysis/EdgeStats.m) computes midranks, tie-corrected Friedman tests, exact two-sided Wilcoxon signed-rank tests with zero differences removed, sign tests, paired attainment tests and Holm adjustments. Comparisons use the stored precision before rounding. Positive rank-biserial effects favor EDGE-DONOR. `NaN` indicates unavailable or inapplicable statistics, including self-comparisons. `Inf` for expected running time (ERT) means that no run attained that target.

### Figure index

[Make_Figures](analysis/Make_Figures.m) draws the figures in MATLAB and writes individual PDFs to `generated/figures/`. Layout and typography can differ from the typeset manuscript.

| Files | Contents |
| --- | --- |
| F01, F02, F03 | Algorithm schematic, limited-budget attainment and Haverly 2 solution flows |
| S01, S02 | CEC2017 convergence and CEC2022 target attainment |
| S03, S04 | Candidate contributions by function and by search stage |
| S05, S06 | Rank trajectories and final-error distributions |
| S07, S08, S09 | Boundary handling, paired target times and pooling |

To inspect the quantities behind the plots, use `D = Read_Data('data','figures'); G = Make_Figures(D,'generated/figures');` with `analysis` on the path.

## Run experiments

Choose one of the [seven experiment scripts](experiments/README.md). Each script starts with editable settings for a single trial. For an example that needs no external model, run this command from the repository root.

```matlab
run(fullfile('experiments','Run_Pooling.m'))
disp(results(:,["ProblemID","RunID","Seed","Profit","BestFE"]))
disp(checks.MatchesReference)
```

This example performs 100,000 evaluations on Haverly 1. Results stay in the MATLAB workspace. CEC trials require the [official test files](experiments/README.md#official-test-files). Keep them outside the repository.

## Data guide

The seven CSV files contain run-level results and target events. All indices are one-based. FE counts objective evaluations. The full per-evaluation logs are excluded.

| File in [data/](data/) | Rows | Unit of observation |
| --- | ---: | --- |
| `cec2017.csv` | 73,950 | One method, group, dimension, function and replicate, with 51 replicates per cell |
| `cec2022.csv` | 10,800 | The corresponding CEC2022 run, with 30 replicates per cell |
| `cec2020.csv` | 1,800 | Eight RC problems × nine methods × 25 runs |
| `boundary.csv` | 200 | Two problems × two methods × two repairs × 25 runs |
| `limited_budget.csv` | 300 | Two problems × two budgets × three configurations × 25 runs |
| `pooling.csv` | 200 | Four pooling instances × two methods × 25 runs |
| `targets.csv` | 3,050 | One target for a particular study and TaskID |

**Benchmarks.** Keep `Group` when selecting observations. Main, supplementary and ablation comparisons may reuse the same run. Their competitor sets determine the ranks and scores. `FunctionID` retains the original suite numbering, including the omission of F2 in CEC2017. `RunID` and `Seed` identify paired replicates. CEC2017 records a separate `TailSeed`. `Error` is the best objective minus the known optimum. In CEC2022, `FirstHitFE` is the first evaluation with error strictly below 1e-8 and is blank for a miss.

**Engineering.** `BestX` encodes the selected decision vector as JSON. CEC2020 ranks feasible solutions by objective and infeasible solutions by mean constraint violation (`MeanCV`). `BestF` is the objective of the selected solution in either case. CEC2020 `Rank` uses the dimension-weighted `OverallScore` (lower is better). `MeanRank` averages ranks across problems with equal weight for the statistical tests. `SharedCEC2020TaskID` links 50 reused RC03 records, leaving 2,450 distinct runs across the four studies. `MonitorRole` records the source of the boundary observations. Limited budgets were initialized independently. Pooling maximizes `Profit` and uses negative profit as the minimized objective. `H2Checkpoints` contains evaluation count, minimized objective and violation at each Haverly 2 checkpoint.

**Targets.** Join on `Study` and `TaskID`. Numerical targets bound the absolute gap to `ReferenceF` or `ReferenceProfit`. RC03 also has a direct threshold of `f<=-4529`. Two Haverly 2 runs (12 and 17) each have inclusive first-hit bounds for three targets (1e-2, 1e-6 and 1e-8). The other successful observations give exact counts. Pooling records do not include first-hit objective values or violations. Blank witness fields in those rows mean unrecorded values. ERT is the sum of successful first-hit counts and full budgets for misses, divided by the number of successes. Interval observations give lower and upper ERT estimates. Conditional speed comparisons use exact paired hits.

**Search history.** Only Figures S1, S3, S4 and S5 need intermediate observations beyond the CSVs. `search_history.mat` stores numeric arrays for CEC2017 Main at D = 30. `Error` and `EarlyError` use axes run × checkpoint × algorithm × function, with coordinates in `FE`, `FunctionID`, `EarlyFE` and `EarlyFunctionID`. The algorithm order is EDGE-DONOR, DE1, PSO, HCLDMS-PSO, PSA, PID-DE, FoPSA-III, MTDE, DEPA2. `Seed` links runs to the CSV. `PairCount` and `Selected` give the number of complete pairs and the Q and U selection counts. The final axis of `Gain` and `StageGain` contains total, Q-only, U-only and shared gains. The five stages each span 20% of the budget.

## Citation

Please cite Hongyi Ren and Qingyun Yang, *EDGE-DONOR: An Error-Guided Differential Greedy Evolutionary Algorithm with Dual-Representation Feedback*, and identify the [repository](https://github.com/Ocean-Opt/EDGE-DONOR-Code) revision used for your results.
