# Cross-platform numerical verification

OpenModelica 1.28.0 compiled the nonlinear Modelica balances into an FMI 2
co-simulation unit. The client requested CVODE tolerance 1e-11. The supplied
Python implementation used classical RK4 with 24 substeps per hold. Both
solvers used the same event amplitudes, 13.551741898311473 s holds, initial
states and return rules. In closed loop the same Python feedback function
acted on each plant's own measurements to isolate plant and solver differences.
The independent controller tests are separate.

## Tolerances and calibration

The numerical checks in `tolerances.json` were fixed before making the
cross-platform comparisons. The 0.001 K and 0.00001 mol/L errors allowed
at common samples in the principal tests are each 1% of the corresponding
return tolerance. A separate check requires identical return and band-exit
flags. The diagnostic grid and solver refinements retain deviations outside
the principal tests without redefining acceptance.

Three independent root solves using FMU derivatives gave reactor temperatures
324.4583655494077, 350.0754078282177 and 369.6728647340137 K. From each
Python equilibrium, the largest absolute drift after five holds was
5.69e-13 K or less in temperature and 3.95e-15 mol/L or less in concentration.
The middle equilibrium is unstable. A centered difference of the FMU
derivatives used increments 1e-5 mol/L and 1e-4 K for both temperatures.
After conversion back to minutes, the two continuous eigenvalues were
−0.4530163062 and 2.8417921044 per minute. The largest numerical entry
discrepancy across A, B, the zero-order-hold matrices from an augmented
matrix exponential and the two spectra was 2.39e-8 or less. The dimensioned
entries are reported individually in `linearization.json`.

## Trajectories

The open-loop profiles exercised an initial jump, a signed jacket
sequence, a feed pulse and saturation at both limits. The two saturation
requests were +7 and −9 K. Closed-loop tests used both signs of a 1 K
jump, sensor spike, consecutive error or feed pulse, each under Huber,
Matched and Physical. The following errors compare absolute temperatures
and concentrations at common post-initial sample times. Relative errors
divide by the absolute Python state, avoiding division by near-zero
deviations. RMS pools all available sample pairs.

| Comparison | Samples | Quantity | Max absolute | RMS | Max relative |
|---|---:|---|---:|---:|---:|
| Open loop | 11 | K | 1.422e-6 | 5.980e-7 | 3.988e-9 |
| Open loop | 11 | mol/L | 9.252e-9 | 4.031e-9 | 2.044e-8 |
| Closed loop | 1,181 | K | 2.898e-4 | 1.659e-5 | 8.378e-7 |
| Closed loop | 1,181 | mol/L | 2.326e-6 | 2.365e-7 | 4.276e-6 |

All 24 signed event cases agreed on returns, exits and exit-check index.
Among returns, the first sample of the final uninterrupted in-tolerance
run agreed exactly. Recovery indices start at 1 and are undefined on
failure. The endpoint requires at least ten samples in tolerance ending
at sample 100. Absolute and squared jacket offset integrals to the earlier
of the detected exit and the horizon differed by at most 1.324e-4 K min
and 3.401e-5 K² min. These integrals represent a temperature command
metric. Comparing failures with unequal observation times would confound
effort with exposure.

## Solver sensitivity and the deterministic sweep

At a fixed 24 communication checks per hold, loosening the FMU tolerance
to 1e-9 raised the largest signed-unit-case temperature discrepancy
against the 1e-13 FMU result to 0.0411 K. At 1e-11 it was 0.000284 K.
Comparing RK4 at 12, 24 and 48 substeps to the same tight FMU result
gave respective maximum common-sample differences of 6.31e-5,
5.87e-6 and 2.21e-6 K. All classifications agreed. The reference
trajectory is a computed approximation. Sensitivity to accumulated
errors was most apparent during prolonged unstable transients.

Across the 401 signed amplitudes for each event and three laws, all
4,812 comparisons agreed on return, band-exit flag and exit-check index
using 24 checks per interval. The largest difference in peak excursion
up to the stopping check was 0.006549 K, above the common-sample tolerance
specified for the smaller signed-unit tests. It occurred after a +0.89 K
feed pulse under Huber. Both plants exited at 4.225508 min. With the
monitor grid held fixed, 96 RK4 steps per hold and 1e-13 FMU tolerance
reduced the difference to 1.609e-5 K. The coarser run is retained in
`grid.csv` and the follow-up in `peak_diagnosis.csv`. Discrete monitoring
does not establish continuous-time constraint satisfaction.

## Extended dynamics

A separate three-hold DOP853 comparison used 3 s jacket and 1.5 s sensor
lags, 0.15 K/s slew limit, 1.002 kinetic and 0.999 conductance multipliers,
+0.1 K initial displacement, +0.1 K and +0.001 mol/L feed changes, and
−0.2 K and +0.0001 mol/L readout offsets. These are sensitivity assumptions.
For the jacket commands +0.7, −0.8 and 0 K, maximum discrepancies in
true and measured thermal quantities including jacket temperature were
below 7.30e-8 K. Concentration discrepancies were below 4.83e-10 mol/L.
Interleaved instances, a new-instance replay, and zero-time readout
changes also passed. These checks establish numerical consistency within
the tested implementations. They do not establish physical model fidelity.

The machine-readable evidence is in `results/openmodelica/`.
