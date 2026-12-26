# Huber model predictive control: simulation data and reproducibility code

Version 1.1 · Bilal Abid Butt · National Centre for Physics, Islamabad, Pakistan

ORCID https://orcid.org/0000-0001-9281-6039

Supporting Information S1 for *Recovery Regions and Control Effort Bounds for Input-Constrained Huber Model Predictive Control*.

All trial data are synthetic. No measurements, web services or external datasets are needed. Tables 1–5 report simulated reactor results. The actuator totals in Section 6.3 are computed by modal_effort.py. The nonlinear reactor has two states, concentration and temperature. The sampled controller acts on their projection onto one unstable mode.

## Model and units

The first comparison uses x(k+1) = a x(k) + u(k), with a greater than one. Huber penalizes predicted states by a quadratic loss up to threshold delta, followed by a linear penalty with slope delta. Both controllers use the same local gain and maximum available input. The matched controller clips the linear correction at that peak. For each initial state the absolute and squared input sums include the entire geometric tail after entry into the linear region.

The reactor is a 100 L continuous stirred-tank reactor with one exothermic first-order reaction. The controller sets the jacket temperature, initially 300 K. The nominal feed temperature is 350 K. The middle equilibrium is near 350.0754 K and 0.498885 mol/L. The reactor.py module contains the nonlinear balances and verifies the sampled linearization.

## Reproduce the numerical work

Use an extracted copy, with the working directory set to the folder containing this README. Python 3.12.16 on Linux was used. The dependency versions are pinned in requirements.txt. This shell example creates a new environment.

~~~bash
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python run_all.py
~~~

The program regenerates files in data/ and figures/. Preserve an untouched copy if comparing output. It runs at most four simultaneous Python jobs with one BLAS thread per job. The numerical work runs offline after package installation. Run without Python optimization flags so all assertions execute. To check the supplied outputs without repeating the long simulations, use the following command.

~~~bash
.venv/bin/python audit.py
~~~

On Windows, create the environment with Python 3.12 and use .venv/Scripts/python.exe in place of .venv/bin/python. Run commands from the extracted project folder.

To export the optional 800 dpi TIFFs to artwork/ run the command below. The six supplied PDFs in figures/ retain vector text and curves.

~~~bash
.venv/bin/python figures.py --tiff
~~~

Before a rerun, verify the supplied files on Linux with the following command.

~~~bash
sha256sum -c SHA256SUMS
~~~

Floating-point solvers, fonts and image metadata can differ across environments. Numerical checks complement the analytical proofs. Figures are drawn programmatically from the numerical outputs.

## Programs and outputs

| Program | Main outputs under data/ | Purpose |
| --- | --- | --- |
| scalar.py | facets.csv, results.json, single_spike.csv, parameter_grid.csv | Rational envelope, 5,040 configurations, independent full sequence solves, example trajectories |
| equal_radii.py | equal_radii.json | Exact first-order conditions for both two-move programs and direct numerical solutions for 40 samples |
| sharpness.py | sharpness.csv | Exact witnesses for the 1,184 cases above the gain threshold where the laws differ |
| check_tables.py | Console comparison | Recalculate Tables 1–5 from the underlying reactor trials and check the confidence intervals |
| effort.py | effort.json, effort_grid.csv, effort_boundary.csv | Rational example at 0.28, cap and gain checks, effort sums with geometric tails |
| certificates.py | certificate.json, threshold_grid.csv, deadline_traces.csv | Threshold intervals, corner solves, repeated burst examples |
| sizing.py | peak.json, design_summary.csv, design_detail.csv | Peak formulas, 3,000 randomized checks and six deterministic reactor designs |
| multi.py | range_checks.json | Exposed command directions under free and bounded inputs |
| inverse.py | inverse_tests.csv, inverse.json, modal.json | Construction of reported states for target commands, primal solves and the three-state example |
| modal_effort.py | modal_effort.json | Rational sums in three actuator channels, including the cross terms in the geometric tails, checked against the modal total |
| reactor.py | plant.json, reactor_cases.csv, reactor_trajectories.csv | Equilibria and linearization, integration of the two-state nonlinear reactor and signed examples |
| reactor_tests.py | reactor_grid.csv, paired_trials.csv, paired_summary.csv, differences.csv, integration_check.csv, sensitivity.csv | Broad tests, integration checks and alternative tunings |
| holdout.py | deadline_minimum.json, validation_trials.csv, validation_summary.csv | Scalar comparison and additional paired draws at three sampling periods |
| compare_effort.py | jacket_effort.csv | Means of untruncated jacket-offset integrals for common returns |
| figures.py | Six PDFs in figures/ | Figures 1 through 6 in the manuscript |
| check_physical.py | Console comparison | Optional direct four-move optimizations over 320 steps for the three-input example |
| audit.py | Console assertions | Exact brackets on both minimum peaks and checks on reported counts |

The main entry point run_all.py sets the working directory of each numerical script to data/. Use this entry point when reproducing the study. Seeded random numbers are regenerated by the code. The broad paired draws use 81341, the selected-range draws use 1940726 and the peak formula check uses 88919. Other seeds appear next to the solver tests.

## Interpreting the files

- Huber or H denotes the multi-step Huber law. Matched, Q or M in a controller label denotes the quadratic law with the same effective command peak, also obtainable with one Huber move and retuned weights. Physical or P denotes quadratic MPC with the full jacket limit. A numeric M is the normalized maximum command. M_for_pair applies only to Huber and Matched. The reactor uses a separate conversion coefficient b in plant.json.
- The clean scalar deadline is 60 steps from 0.25 to 0.01. Its minimum normalized peak is about 0.2250005412 for the clipped law and 0.2828013422 for the threshold-only Huber comparison. The selected nonlinear tests use the upper allowed peak, 0.231. The other main scalar and broad reactor examples use 0.334225. Do not pool these experiments.
- When the local gain fails the stability test, the flag locally_stable is 0 and the radius fields use zero to mark the absence of a positive basin. In the effort tables x1 is the sum of absolute states, u1 the sum of absolute commands and u2 the sum of squared commands. The suffixes H and Q identify the two laws. The effort_grid.csv comparisons concern strict increases in radius. The separate file sharpness.csv records one reversal of the squared-input ordering per eligible equal-radius case.
- Times are in minutes. Absolute temperatures and signed temperature changes are in K. Concentration is in mol/L. Effort integrals ia_u and iu2 use K min and K squared min. They integrate the absolute and squared jacket-temperature offset, respectively. Neither is a measure of heat energy.
- spike denotes one false temperature reading, double denotes two identical consecutive false readings, jump changes the true initial temperature, and pulse changes feed temperature for one interval. Signed amplitude draws and background noise are paired across controllers. Seeds and trial identifiers are reused within a suite across events, and across timing ratios for the selected suite. Rows across these scenarios are dependent.
- A missing exit time (nan) means no diagnostic band exit was detected by the last sample. Such a run can still miss the return criterion. For a return, neither a detected 5 K excursion nor a missed tolerance at any of the last ten samples is allowed. The 100-sample test and the modal deadline are separate endpoints. The stopping time is the first violating substep or the horizon. A reported integral or peak from a stopped trial only covers that observed portion.
- Low and high differences are fractions unless expressed as percentage points in the manuscript. Paired differences use conservative Clopper–Pearson bounds on discordant outcomes. Broad marginal success intervals in paired_summary.csv use Wilson bounds. The empirical results are conditional on the stated simulator, distributions and parameter choices.
- The chemical example uses the published Kantor exothermic CSTR model in reference 27. Its conditions were chosen for this study. No industrial safety or nonlinear stability guarantee is intended.


For a separate numerical check run the following command. This solves the full finite-horizon problem at every sample and compares the three physical command sums over 320 steps with the rational infinite sums in modal_effort.json. It runs independently of the feedback formula and is optional.

~~~bash
.venv/bin/python check_physical.py
~~~

## Finding the reported results

| Manuscript item | File under data/ or figures/ |
| --- | --- |
| Section 3.2 and the search in Section 6.2 | equal_radii.json, sharpness.csv |
| Scalar peak bounds and deadline | peak.json, deadline_minimum.json, certificate.json |
| Scalar sweep and effort comparisons | results.json, parameter_grid.csv, effort.json, effort_grid.csv |
| Coupled commands and modal example | inverse.json, modal.json, modal_effort.json |
| Table 1 | reactor_grid.csv |
| Table 2 | paired_trials.csv, paired_summary.csv, differences.csv |
| Table 3 | validation_trials.csv, validation_summary.csv |
| Table 4 | jacket_effort.csv |
| Table 5 | sensitivity.csv |
| Figures 1–6, in order | sizing.pdf, recovery.pdf, effort.pdf, range.pdf, reactor.pdf, comparisons.pdf |

In sharpness.csv the integer j in the halvings column specifies x = b + (M/K − b) / 2^j. Here b denotes the first positive breakpoint. The file records the exact fraction for x alongside decimal results. Both successors lie in the common linear segment. In all 1,184 rows the matched controller has the smaller absolute sum and the larger squared sum. These are deliberately selected starting states and do not estimate the probability of a reversal.

CSV files have a header row. JSON files give parameters, summary values or numerical checks. For the nonlinear benchmark see J. C. Kantor, [Exothermic Continuous Stirred Tank Reactor](https://jckantor.github.io/cbe30338-book/notebooks/02.07-Exothermic-CSTR.html). The 5 K band is a diagnostic cutoff in a numerical example.
