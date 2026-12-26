# Supporting Information S1 · Validation protocols and paired results

Bilal Abid Butt · National Centre for Physics, Islamabad, Pakistan

## Finding an experiment

The baseline directory preserves the original study and its own checksum file. Its local figure numbers and reference numbers belong to that version. In the current article the Kantor model is reference 35. Table 7 is a notation guide.

| Article | Source |
|---|---|
| Section 3, Theorem 10, Corollary 10a and counterexamples | [Power criterion](powers.tex), [cubic example](tests/cubic.py), [equal-radius example](baseline/data/equal_radii.json) |
| Section 4, Figure 1 | [Deadline bounds](baseline/data/deadline_minimum.json) and [traces](baseline/data/deadline_traces.csv) |
| Section 5, Theorem 15 and Lemmas 15a–15d | [Shared-budget proof](shared_proof.tex) and [exact checks](tests/shared_exact.py) |
| Section 6, Figures 2–4 | [Baseline data](baseline/data), original figures 2–4 |
| Section 6, Figure 5 | [Shared allocation study](shared/README.md) |
| Section 7, Tables 1–5 and Figures 6–7 | [Baseline guide](baseline/README.md), original figures 5–6 |
| Section 8, Table 6 and Figure 8a | [Trial protocol](Software_in_the_Loop_Platform/Experiments.md), [table generator](Software_in_the_Loop_Platform/table6.py) and [paired checks](tests/paired_returns.py) |
| Section 8, Figure 8b | [Two-input study](multivariable/README.md) and [grid records](multivariable/data/trials.csv) |

The TeX excerpts share the article's definitions and cross-references. Reproducing the results requires no article source or LaTeX installation.

## Sections 3.3 and 6.2 · Which effort powers are covered?

For a fixed pair of distinct laws with a−1 < K < a, the largest exponent is 1 + log(a) / (−log(a−K)). In the four-move example, a = 19/10 and β = 1/40. The gain recursion gives K = 10048727277/10369461830 and a−K = 965325020/1036946183. The critical exponent is 9.968140092898 to twelve decimal places. The [archived power tests](results/powers.json) record this as critical_p. The [power checks](tests/powers.py) also use an independent discounted moment calculation for the minimum with only a peak constraint.

Every strictly enlarged design has a critical exponent greater than two. The family in Section 3.3 approaches two from above. Thus any fixed exponent greater than two fails for some designs, even though it can hold for others.

For p > 1, Corollary 10a gives the unique input sequence minimizing total effort subject to convergence, a peak M and a gain bound K. Use the smaller of K and a − a^(−1/(p−1)) as the feedback gain. Clip the resulting negative feedback at ±M. The result assumes nominal scalar dynamics, exact measurements, a−1 < K < a and |x₀| < M/(a−1).

## Sections 5 and 6 · Shared input budget

Run `python3 tests/shared_exact.py` from the repository root. The script checks the equal-peak example and two examples with unequal thresholds. It uses fractions to check stationarity, sum the linear tails and compare total effort.

**Equal command sets (Section 5).** With a = 2, N = 1, β = 5/2, P₀ = 1 and thresholds (1, 0.411), both scalar plateaus exceed the full budget. Thus both command sets equal the unit ℓ₁ ball. Each policy recovers precisely from ‖x‖₁ < 1. At (0.55, 0.41) both absolute sums are 79/15. The squared sums are 1471853/660000 for Huber and 368/165 for projection. Projection increases the squared sum by 49/220000 despite K = 10/7 < 3/2. The basins coincide, so this example does not test strict enlargement.

**Different command sets (additional example).** With a = 2, N = 1, β = 3/2, P₀ = 1 and thresholds (1, 833/3000), the second Huber input is limited to 833/2000 in magnitude. Projection can assign the entire unit budget to that input. At (0.6, 0.3) the Huber and projected corrections are (0.681, 0.319) and (0.68, 0.32). The Huber multiplier is 39/400. Both state sequences follow the ratio 4/5 after the first move. The squared sums are 1.95881 and 1.96, respectively.

In [Figure 5](results/shared.pdf) the command sets agree. The largest open ℓ₁ ball centered at zero in the Huber basin has radius (3/2)(274360/927931), approximately 0.443503. Along the diagonal Huber recovery extends to the open boundary at norm 5/9. Of two states at norm 0.5, Huber recovers from (0.25, 0.25) and fails from (0.5, 0). Projection recovers from both. The script checks the 6,328 [grid records](shared/data/grid.csv) for the plotted design against the inner and outer bounds and checks the axes and diagonal separately.

## Section 6 · Scalar tests

The unbounded-input grid uses δ = 1, a = 1.1, 1.2, …, 1.9 and N = 1, …, 10. Each of the 90 settings uses 56 weights. One weight is 1. The other 55 are m × 10⁻ʲ for j = 1, …, 5 and m in {1, 1.5, 2, 2.5, 3, 4, 5, 6, 7, 8, 9}. Rational arithmetic classifies [5,040 configurations](baseline/data/parameter_grid.csv). Of the 2,149 locally stable cases, 1,653 have equal radii and 496 have a smaller Huber radius.

For each locally stable configuration the five physical caps are half the free plateau, (a−1)R_f, the midpoint between (a−1)R_f and the plateau, the plateau and twice the plateau. Some values coincide. The 496 strict cases all satisfy K < a−1/a. For each we computed both effort sums at 0.25, 0.50, 0.75, 0.90, 0.95, 0.99 and 0.999 times R_f without a physical cap. The [3,472 checks](baseline/data/effort_grid.csv) use relative tolerance 10⁻¹⁰ and absolute allowance 10⁻¹².

In the 1,184 equal-radius cases with distinct laws and K > a−1/a, the search starts at b + (M/K−b)/2 and halves the distance to the first Huber breakpoint b at each iteration. Within ten halvings, both successors lie in the linear region and exact summation shows a larger squared sum but a smaller absolute sum under matching. The [search records](baseline/data/sharpness.csv) retain each selected state. The deliberate choice of initial states precludes a frequency estimate for arbitrary operation.

For 300 combinations of state, multiplier, input bound, weight, threshold and horizon, L-BFGS-B with analytical gradients solved each full control sequence problem. The maximum first-command discrepancy across 600 solves was below 1.43 × 10⁻⁸. In the two-fault example, 112 threshold and uncertainty combinations gave a maximum one-step state discrepancy below 3.4 × 10⁻¹⁰. Among 3,000 random parameter sets, 2,616 passed the test on the unsaturated line alone. For these sets bisection of the iterated two-line map agreed with the calculated minimum peak to within 7 × 10⁻¹⁶ before imposing the burst ceiling.

## Sections 7 and 8 · Reactor checks

The [six deadline designs](baseline/data/design_summary.csv) use the following triples of outer radius X, inner radius X₀ and deadline d. Each has 201 amplitudes for each of three events. Totals across designs count repeated cases.

| X (K) | X₀ (K) | d (holds) |
|---:|---:|---:|
| 0.25 | 0.010 | 60 |
| 0.35 | 0.010 | 65 |
| 0.36 | 0.005 | 75 |
| 0.30 | 0.010 | 55 |
| 0.25 | 0.005 | 70 |
| 0.25 | 0.005 | 60 |

The baseline integrates with classical fourth-order Runge–Kutta and 24 substeps per hold. Repeating 4,812 deterministic runs with 48 substeps preserved all return and exit flags. With DOP853 and event detection, the [24 signed unit events](baseline/data/integration_check.csv) agreed in classification. Common-sample differences were below 3.94 × 10⁻⁶ K and 3.16 × 10⁻⁸ mol/L. Exit times differed by at most 0.00902 min. Discrete monitoring cannot certify a continuous-time bound.

The [OpenModelica comparison](OpenModelica_Reactor_Simulator/verification.md) uses an independent inventory formulation in seconds, FMI 2 and CVODE. The largest deterministic peak difference occurred after a +0.89 K feed pulse with Huber feedback. With the same 24 monitoring times per hold, increasing Runge–Kutta resolution to 96 substeps and tightening the CVODE tolerance from 10⁻¹¹ to 10⁻¹³ reduced that difference from 0.00655 K to 0.0000161 K.

For Table 6 the compiled feedback uses 48 substeps per interval, rounding up separately on each side of delayed switches. Doubling the resolution preserved [10,500 return flags](results/sensitivity/convergence.csv) from 100 draws per method and scenario. The [336 independent checks](results/sensitivity/fmi_subset.csv) compare four draws per scenario for each of four methods. The full-limit Tuned controller uses β = 0.1, selected from 0.025, 0.03, 0.04, 0.06 and 0.1 on [separate draws](results/sensitivity/tuning.csv).

## Section 8.2 · Comparing changes of shape and gain

Run `python3 tests/paired_returns.py` from the repository root with Python 3.8 or later. It reads the [compressed records](results/sensitivity/raw.csv.gz) directly, pairs by scenario and trial ID and checks the trial counts before conditioning on success. This calculation uses only the Python standard library.

The isolated jumps are uniform within ±0.4 K. Each controller has the same jacket offset ceiling of 0.504448 K. The last four columns below describe the same 735 trials, even for methods with more returns. The peak column is the mean of the maximum absolute offset used in each run. Both lower counts require a decrease exceeding 10⁻⁹ in each integral's units relative to Huber.

| Method | Returns / 1,000 | Mean I₁ (K min) | Mean I₂ (K² min) | Peak (K) | Both lower |
|---|---:|---:|---:|---:|---:|
| Huber | 735 | 0.737499 | 0.116997 | 0.211928 | Reference |
| Matched | 926 | 0.705018 | 0.105972 | 0.214855 | 123 |
| Retuned | 926 | 0.150073 | 0.039922 | 0.293350 | 735 |

For each candidate we calculate 100 × (1 − candidate mean / Huber mean) using unrounded values. The approximate 95% paired t intervals below describe differences in the original units, candidate minus Huber. The intervals apply to individual comparisons on common returns. See [Matched contrasts](results/sensitivity/paired.csv) and [Retuned contrasts](results/sensitivity/retuned.csv).

| Candidate | Mean I₁ reduction | Mean I₂ reduction | I₁ difference [95% interval] | I₂ difference [95% interval] |
|---|---:|---:|---:|---:|
| Matched | 4.4% | 9.4% | −0.0325 [−0.0417, −0.0232] | −0.0110 [−0.0141, −0.0079] |
| Retuned | 79.7% | 65.9% | −0.5874 [−0.6171, −0.5578] | −0.0771 [−0.0835, −0.0706] |

### Intervals for the percentage reductions

For each jacket integral let X and Y denote the Huber and Matched values from the same trial. The 735 trial IDs are selected by the joint return of these two laws alone. For the ratio r of conditional population means, keep all values satisfying

    |mean(Y) − r mean(X)| ≤ t × sd(Y − rX) / √735

where sd uses 734 degrees of freedom and t = 1.9632012070799254 is the 97.5th percentile of the t distribution with 734 degrees of freedom. This is [Fieller's construction](https://doi.org/10.1111/j.2517-6161.1954.tb00159.x). It retains the covariance of the two measurements on each trial. Both solutions are bounded intervals here. For endpoints L and U the percentage interval runs from 100 × (1 − U) to 100 × (1 − L). The script checks the quadratic roots separately from the intervals for differences in the original units.

| Jacket offset integral | Reduction in mean | Approximate pointwise 95% interval |
|---|---:|---:|
| Absolute | 4.40% | 3.25% to 5.50% |
| Squared | 9.42% | 7.18% to 11.47% |

The intervals rely on a large-sample approximation for paired contrasts. They quantify sampling variability under the specified simulation distribution conditional on joint return. They provide no simultaneous coverage across outcomes or scenarios. The individual percentage changes would have different denominators and are not averaged here.

The last sample outside tolerance occurred at a mean of 564, 558 and 93 seconds for Huber, Matched and Retuned, counting zero when all samples after the jump were within tolerance. Matched and Retuned returned on identical sets of 926 trials. Comparing these two methods directly isolates the gain change. Both integrals decreased on all 926 under Retuned. The 191 additional returns have no successful Huber counterpart. Under combined uncertainty Retuned retained two of the three Huber returns and added 55. These integrals measure offsets from 300 K and cannot quantify energy, cost or wear.

## Section 8.5 · Timing and implementation

The [experiment protocol](Software_in_the_Loop_Platform/Experiments.md) specifies the predictor, the residual correction with smoothing, the solver and the timing loop. The executable was compiled with GCC 11.4 at optimization level 3 on an Intel Core i7-6820HQ running Ubuntu 22.04. The [controller checks](results/commands.json) include 8,724 baseline evaluations and 1,086 independent numerical comparisons. The [timing records](results/benchmark.csv) cover 1,200 blocks after 100 warm-up blocks. All policies see the same 256 states in each block. Half the states are uniform within ±0.4 K and half within ±5 K. The policy order is randomized. The numerical solver uses a zero start and stops at a scaled projected update of 10⁻¹¹. Median times per evaluation for the full-limit quadratic optimizer and its explicit law were 1,084 and 5.66 ns. The equivalent explicit matched law is identical to saturation at the prescribed limit.

In the [paced runs](results/wall/statistics.csv), six loops completed 24 nominal periods each under ordinary background activity and another 24 each with two added CPU workers. Median controller round trips were 215 and 180 µs. Maximum time from actual release through simulator response rose from 2.31 to 7.15 ms. Workload order was fixed and background activity varied. The [100-hold replay](results/wall/full_returns.csv) monitored exits at hold endpoints and continued after an exit. Matched and Physical had maximum sampled deviations of 0.756 and 2.803 K. The replay checks one event. The timings do not establish a hard real-time guarantee.
