# Repeat an EDGE-DONOR experiment

Open any `Run_*.m` script below in MATLAB R2024b. Change the settings at the top and click **Run**. Each script starts with **one trial**, using the original evaluation budget and a seed from [data](../data/). It prints the selected workload before optimization. For the paper statistics and figures alone, use [Run_Analysis](../analysis/Run_Analysis.m).

| Script | Default selection (run 1) | Function evaluations | Required files |
| --- | --- | ---: | --- |
| [Run_CEC2017.m](Run_CEC2017.m) | D = 30, F1 | 300,000 | CEC2017 |
| [Run_CEC2022.m](Run_CEC2022.m) | D = 10, F1 | At most 200,000 | CEC2022 |
| [Run_Ablation.m](Run_Ablation.m) | D = 30, F1, NE | 300,000 | CEC2017 by default |
| [Run_CEC2020.m](Run_CEC2020.m) | RC03 | 100,000 | CEC2020 |
| [Run_Boundary.m](Run_Boundary.m) | RC03, hard clipping | 100,000 | CEC2020 |
| [Run_LimitedBudget.m](Run_LimitedBudget.m) | RC03 | 10,000 | CEC2020 |
| [Run_Pooling.m](Run_Pooling.m) | Haverly 1 | 100,000 | Included model |

For a first run without external files, start in the repository root and enter `run(fullfile('experiments','Run_Pooling.m'))`. Leave the `private` folder off the MATLAB path. MATLAB resolves its functions from these scripts.

## Official test files

Use trusted local copies outside the repository. Set `folder` in the selected script or define the corresponding environment variable in MATLAB. For example, replace the paths in the following commands with your own.

```matlab
setenv('CEC2017_DIR','/path/to/cec2017')
setenv('CEC2022_DIR','/path/to/cec2022')
setenv('CEC2020_DIR','/path/to/cec2020')
```

| Suite | Source | Contents of the selected folder |
| --- | --- | --- |
| CEC2017 | [Organizers' bound-constrained suite](https://github.com/P-N-Suganthan/CEC2017-BoundContrained) | `cec17_func` MEX and its `input_data/` directory |
| CEC2022 | [Organizers' MATLAB release](https://github.com/P-N-Suganthan/2022-SO-BO/tree/de20505283b76ec6bf17a2e8fc6052e655830691) | `cec22_test_func` MEX and its `input_data/` directory |
| CEC2020 | [Real-world constrained problems, SOFTWARE.zip](https://github.com/P-N-Suganthan/2020-RW-Constrained-Optimisation/blob/a148874a233f9fb8fa82fdae3b5739d1bba7020d/SOFTWARE.zip) | `Cal_par.m` and `cec20_func.m` from the MATLAB release |

For CEC2017 and CEC2022, obtain or compile the MEX for your platform. Before the selected trials, [runBenchmark](private/runBenchmark.m) checks the suite against the [Windows R2024b SHA-256 manifest](private/ReferenceFiles.csv) and verifies which MEX MATLAB resolves. Missing files stop the run. A differing digest raises a warning because a local build can differ from the reference. Check the source, compiler and input files before interpreting numerical discrepancies.

For RC problems, [runEngineering](private/runEngineering.m) requires both official MATLAB files to match their reference digests, including line endings. If both folder settings are empty, it uses the MATLAB path. Use `which Cal_par -all` and `which cec20_func -all` to check precedence. All CEC digest checks use MATLAB's JVM.

## Benchmarks and ablations

Choose one dimension. Use a scalar or a vector of distinct IDs for `functionIDs` and `runs`. The ablation script also accepts a vector of `variants`. Each selected combination runs once. A full CEC2017 dimension has 29 × 51 = 1,479 trials per method. Start small.

| Suite | D | Function IDs | Run IDs | Evaluation budget |
| --- | --- | --- | --- | --- |
| CEC2017 | 30, 50, 100 | `[1 3:30]` | `1:51` | `10000*D` |
| CEC2022 | 10, 20 | `1:12` | `1:30` | 200,000 at D = 10 and 1,000,000 at D = 20 |

The full method always uses the `Main` record. Supplementary comparisons and ablation controls reuse the same full run. The [analysis](../analysis/) keeps their distinct comparison groups. [Read_Data](../analysis/Read_Data.m) validates the archive before execution. The solver receives no archived errors or first-hit counts. The runner compares them with the new results after each trial.

- **CEC2017** uses [EDGE_DONOR.m](../EDGE_DONOR.m) for full runs. Full and ablation trials use an independent `TailSeed` for the final partial round.
- **CEC2022** continues the main stream in the final partial round, including for the full algorithm. The local implementation in `runBenchmark.m` preserves that sequence. A trial stops at the first error strictly below `1e-8` or at its budget.

The full method starts with `12*D` individuals and reduces the population toward 4 with exponent 1.5. It uses a 10% elite fraction (at least two individuals), F = 0.7, CR = 0.9, signal weights of 1/3, gains (1, 0.5, 1.2) and displacement weight 0.7. It evaluates Q before U and keeps the earlier candidate on ties. Initialization counts toward the budget.

### Variant names

| D = 30 | Change to the full method |
| --- | --- |
| `NE`, `NG` | Remove the donor or global term, respectively |
| `NORM`, `TRIAL` | Rescale the donor direction to the trial length or use the trial direction |
| `NH05`, `NH27` | Use only the current signal with gain 0.5 or 2.7 |
| `SUCCESS` | Clear the stored current signal after an unsuccessful update |
| `NoV` | Omit the previous displacement |
| `DE2` | Evaluate a second independent differential trial in place of Q |
| `noP`, `noI`, `noD` | Remove one feedback term |

At D = 10, 20, 50 or 100, the available ablation is `"noI"`. Include `"EDGE-DONOR"` in `variants` for a paired full run. For example, `variants = ["EDGE-DONOR","NE"]` at D = 30 requests two trials for each selected function and run.

## Engineering studies

Select one `problem` and distinct `runs` from `1:25`. The runner selects EDGE-DONOR records by problem, configuration and run number. It reads the archived budget and seed before starting. [EngineeringContext](private/EngineeringContext.m) keeps the evaluations for one trial.

| Study | Problem IDs | Settings |
| --- | --- | --- |
| CEC2020 | RC03, RC04, RC15, RC16, RC19, RC20, RC24, RC45 | 200,000 evaluations for RC16 and RC45, 100,000 otherwise |
| Boundary | RC03, RC32 | `repair = "hard_clip"` or `"parent_midpoint"` |
| Limited budget | RC03, RC32 | `budget = 10000` or `25000`, hard clipping |
| Pooling | HAVERLY1, HAVERLY2, HAVERLY3, BENTAL4 | Minimize negative profit and report positive profit |

Each limited-budget trial starts from its own initialization and follows its own population schedule. Truncating a longer trial changes that schedule. The 25 RC03 hard-clipping trials for EDGE-DONOR in the boundary study also occur in CEC2020. The two scripts independently rerun only the requested records.

The solver uses the seeded global Twister stream and a separate stream with seed `Seed + 100000` for a partial final round. Each model call counts once. Valid solutions outrank invalid ones and feasible solutions outrank infeasible ones. Compare feasible solutions by objective and infeasible solutions by mean violation. Ties preserve the incumbent. The singular RC20 endpoint counts as an invalid evaluation. Equality residuals up to `1e-4` in absolute value count as zero. Mean violation sums positive inequality residuals and the full absolute equality residuals above tolerance, divided by the number of constraints.

The four built-in models follow the [GAMS POOL network](https://www.gams.com/latest/gamslib_ml/libhtml/gamslib_pool.html), including [Haverly](https://doi.org/10.1145/1111237.1111238) and [Ben-Tal, Eiger and Gershovitz](https://doi.org/10.1007/BF01582066).

## Results and checks

All scripts leave `results` in the workspace. A later script replaces that variable. Save any results you want to keep outside `data/`. The scripts leave the archives unchanged and restore the MATLAB path, working directory and random generator state.

- **Benchmarks** report `ActualFEs`, `Error` (best objective minus known optimum), `FirstHitFE` and reference columns. `MatchesReference` requires identical first-hit counts, including paired missing values, and an error difference at most `4*eps(max([1,abs(optimum),abs(best)]))`. A missing hit or inapplicable field is `NaN`.
- **Engineering** also returns `events` and `checks`. The latter checks endpoints, design vectors and target events separately. Counts and exact hit times must agree. Numeric values use `8*eps(max(1,abs(reference)))` per element. CEC2020 has no target events. For Haverly 2, six archived hits have inclusive time bounds. A newly observed exact hit must lie within the recorded interval. Haverly 2 checkpoints use the minimized objective sign.

## Comparison methods

The [archived data](../data/) cover the methods below. The settings summarize the study configurations. For the exact comparison groups, see the `Group` and `Algorithm` columns in the benchmark files and the `Algorithm` column in each engineering study. The public scripts execute only EDGE-DONOR and its variants.

| Method and source | Selected study settings |
| --- | --- |
| [DE1](https://doi.org/10.1023/A:1008202821328) | DE/rand/1/bin, N = 50, F = 0.7, CR = 0.9 |
| [PSO](https://doi.org/10.1109/4235.985692) | N = 50, inertia 0.7298, acceleration coefficients 1.49618 |
| [HCLDMS-PSO](https://doi.org/10.1016/j.ins.2020.06.027) | 20 particles at D = 10, otherwise 40 (16 + 24) |
| [PSA](https://doi.org/10.1016/j.eswa.2023.120886) | N = 50, gains (1, 0.5, 1.2) |
| [PID-DE](https://doi.org/10.1016/j.eswa.2022.117669) | Bounded B/R4 settings, initial population max(150, 5D), minimum 4 |
| [FoPSA-III](https://doi.org/10.1016/j.aei.2024.103088) | N = 50, fractional order 0.9, memory up to 10 iterations |
| [MTDE](https://doi.org/10.1016/j.asoc.2020.106761) | N = 100, window 20, minimum share 0.2 |
| [DEPA2](https://doi.org/10.1109/ACCESS.2023.3334148) | N = 50, elite fraction 0.05, threshold 1, memory length 50 |
| [JADE](https://doi.org/10.1109/TEVC.2009.2014613) | N = 400 at D = 100 on CEC2017, N = 100 for RC problems, p = 0.05, c = 0.1 |
| [L-SHADE](https://doi.org/10.1109/CEC.2014.6900380) | Population 18D to 4, memory length 5, p = 0.11, archive factor 1.4 |
| [BeSD](https://doi.org/10.1016/j.eswa.2020.113875) | 150 patterns, batch size 30 |
| [Active CMA-ES-P1](https://doi.org/10.1109/CEC.2006.1688662) | Hansen's `cmaes.m` 3.61.beta, active update, fixed restart size 4 + floor(3 ln D), initial step size 200/3 |

The references describe method families. The original experiments used study-specific budget, repair and monitoring conventions. The [analysis scripts](../analysis/) reproduce comparisons directly from the archived observations without third-party optimizers.
