# Recovery Regions and Control Effort Bounds for Input-Constrained Huber Model Predictive Control

Bilal Abid Butt · National Centre for Physics, Islamabad, Pakistan · [ORCID](https://orcid.org/0000-0001-9281-6039)

Supporting Information S1 contains the original numerical study, analytical checks, two nonlinear reactor benchmarks, independent simulation, communication tests and timing measurements. All process observations come from software. The strongest claims concern a scalar unstable mode with exact measurements during nominal recovery. Every study below can run locally on one Ubuntu laptop.

To check the shared-budget counterexamples and Figure 5 without installing dependencies, run `python3 tests/shared_exact.py`. For the reactor study, run `python3 tests/paired_returns.py` in this directory using Python 3.8 or later. It pairs the archived trials by ID, checks the original mean differences and computes pointwise paired Fieller intervals for the percentage reductions in Section 8.2. It leaves the records unchanged. The [validation protocols](Validation.md) map the article to the data, list the scalar grids and give paired intervals for the jacket offsets. On clean jumps the comparison with Huber uses 735 common returns. The direct comparison of Retuned with Matched uses all 926 returns shared by those two laws.

## Quick start

Use a new working copy of [this repository](https://github.com/geniusontop/Huber-MPC). Check the distributed files before regenerating them. On Ubuntu 22.04 x86-64 use Python 3 with venv, curl, ca-certificates, dpkg, build-essential, cmake, zip, unzip, libexpat1-dev, liblapack-dev, libminizip1, libcurl4, libffi8 and uuid-dev. See the [compiler notes](OpenModelica_Reactor_Simulator/README.md) for local installation and troubleshooting.

~~~bash
sha256sum -c SHA256SUMS
./setup.sh
./run_tests.sh
./run_sil.sh
./run_dashboard.sh
~~~

To rebuild just the eight figures from the archived data, run `./artwork.sh` after setup in a clean working copy. The print files appear in `build/artwork`. No plant runs are needed for this step.

Setup installs uv if needed, Python 3.12.16, pinned dependencies, the local compiler and FMU. It needs Internet access on first use. Stop the local dashboard with Ctrl+C. Open http://127.0.0.1:8765 while running. Do not run overlapping reproductions in the same checkout.

| Command | Work |
|---|---|
| ./run_baseline.sh | Rebuild the original results in build/replay, then compare all data with the preserved baseline |
| ./run_openmodelica.sh | Check equilibria, Jacobians, trajectories, disturbances, solver refinement and 4,812 classifications |
| ./run_sil.sh | Execute accelerated socket trials from the schedule |
| ./run_sil.sh --wall | Six parallel loops at staggered releases over 24 holds in each of two workload conditions, about 11 minutes |
| ./run_experiments.sh | Benchmark six implementations, run sensitivity and multivariable studies, check power costs, generate Figures 5 and 8 |
| ./run_tests.sh | Check archived numbers, paired returns, controller equivalence, deterministic replay, power examples, multivariable model, dashboard and FMU |
| ./reproduce_all.sh --accelerated | All automated steps apart from paced trials |
| ./reproduce_all.sh | Also run both workload blocks and a separate 100-hold cohort, about 34 minutes of clock pacing plus computation |

To repeat just the 100-hold cohort, run PYTHONPATH=. .venv/bin/python Software_in_the_Loop_Platform/full_return.py from the repository root. Numerical and timing runs replace corresponding generated files. Times, process memory, CPU load, timestamps and some last digits will vary. Keep the original ZIP for comparison. A clean run writes generated outputs under results, shared/data and multivariable/data. A quick FMI check writes to build/quick and leaves the full sweep intact. The two paced experiments retain separate system records in results/wall. The short-run statistics exclude the 100-hold cohort. The last ten sampled endpoints and exit history of that cohort determine its return flags. To recompute those summaries from completed raw records, run PYTHONPATH=. .venv/bin/python Software_in_the_Loop_Platform/summarize_full.py. The [original baseline](baseline/README.md) includes the sources for Tables 1–5 and revised Figures 1–4, 6 and 7 (original figures 1–6). Run .venv/bin/python build/replay/figures.py --tiff after the baseline to regenerate the first six 800 dpi files. Figures 5 and 8 are under results with TIFFs in build. Use ./artwork.sh after reproduction to generate and renumber all eight print files in build/artwork. The accelerated study also runs Software_in_the_Loop_Platform/table6.py, which writes Table 6 rows to results/sensitivity/table6.tex and prints the five sets of conditional means.

## Reading the evidence

Theorem 10 gives the sharp gain criterion in Eq. (12). Corollary 10a gives the unique minimizing input sequence under both peak and gain bounds. See [the proof](powers.tex) and [the cubic counterexample](tests/cubic.py). Theorem 15 treats identical unstable modes sharing one input budget. Its [proof](shared_proof.tex) uses Lemmas 15a–15d to distinguish equal total peaks from equal attainable command sets. For the identical modes considered there, projection also gives the first move of quadratic MPC at the original horizon, weights and shared budget. The [two-input reactor](multivariable/benchmark.tex) is a separate numerical comparison. In Section 8.6 the 1,385 returns per policy include 1,356 common returns and 29 exclusive to each. The raw grid rows are the Initial experiment in [trials.csv](multivariable/data/trials.csv).

* [Analytical supplement](powers.tex) gives the gain criterion and limiting construction. The TeX fragments use the article macros, including the gaincorollary and budgetlemma environments. The numerical checks run independently of the manuscript. tests/powers.py and tests/cubic.py contain independent checks and rational examples.
* [FMI verification](OpenModelica_Reactor_Simulator/verification.md) documents why convergence tolerances matter near a delayed exit. [Protocol](Software_in_the_Loop_Platform/Protocol.md) defines the timestamps, replay model and fault response. [Dashboard](Software_in_the_Loop_Platform/Dashboard.md) explains the interactive view.
* [Sensitivity design](Software_in_the_Loop_Platform/Experiments.md) describes the paired draws, gain selection, measurement errors and failure censoring. [Two-input benchmark](multivariable/README.md) gives the source equations, design choices, alternative controllers and limitations. These are empirical tests. Jacket offsets integrate temperature deviations, with no inference about heat use.
* results/commands.json, results/benchmark.csv, results/times.csv.gz and results/system.json give numerical errors, timings and execution environment. The wall directory contains raw monotonic timestamps. Times in results/benchmark.csv are ns per evaluation averaged over 256 calls per block. The batch total is used only as an upper bound for deadline checks.
* If a port is busy, leave CTRL_PORT unset and select another dashboard port with ./run_dashboard.sh --port 8766. A missing multipliers attribute indicates an older SciPy. Check .venv/bin/python and the PYTHON environment variable, then rerun setup. Local binaries and build products are intentionally absent from the distribution.

## Shared budget and subsequent checks

The [shared constraint study](shared/README.md) tests a genuinely coupled allocation problem with a common unstable growth factor. Its main grid uses identical attainable command sets. The analytical argument is in shared_proof.tex. The model, proof and numerical checks are separate from the four-state empirical extension. The analytical fragments use notation from the parent article.

The three follow-ups on aged readings and residual correction retain both successful and failed runs. See the [sensitivity protocol](Software_in_the_Loop_Platform/Experiments.md) and the files ending in pairs.csv in results/sensitivity. These extensions use fresh seeds. The numerical experiments take several minutes in addition to the wall-clock trials.
