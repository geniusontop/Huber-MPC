# Four-state reactor experiment

Run `python multivariable/study.py` from the package root using the project environment. It writes `data/trials.csv` and `data/summary.json` here. Pass `--out NEW_FOLDER` to keep separate results. Run `python multivariable/verify.py` to audit the default files, the optimizer, projections and plant integration. The numerical study uses NumPy and SciPy and restricts BLAS to one thread. It is a separate Python experiment, independent of the single-reaction SIL software.

## Source and physical units

Chen H, Kremling A, Allgöwer F. *Nonlinear predictive control of a benchmark CSTR*. 3rd European Control Conference, Rome, 1995, pp. 3247–3252. [Author-uploaded paper](https://www.researchgate.net/publication/220045343_Nonlinear_Predictive_Control_of_a_Benchmark_CSTR), Eqs. (2), (4), Tables 1–2, §3.1 and §4.2.1. [Stuttgart publication list](https://www.ist.uni-stuttgart.de/de/institut/team/PDFs_MA-Seiten/List_of_publications_Frank_Allgower.pdf#page=68), item 765, confirms attribution and pages. We followed the printed byline A. Kremling. The hosting page has a different middle initial. No DOI was verified for this proceedings paper.

We use the original benchmark formulation. The experiment concerns regulation from disturbances, with a new cost, observation model and return criterion. The paper's NMPC solution, estimator and tracking program differ from our experiment. In particular, no do-mpc software or secondary parameter variant is required.

Let A and B be reactant and product concentrations [mol/L], T and J reactor and jacket temperatures [°C]. Use hours, kJ and litres. The inputs are dilution rate D [1/h] and signed cooling duty Q [kJ/h]. The reaction rates are r1 = k A, r2 = k B and r3 = p A². The last rate uses the paper's reactant consumption convention. Here k = k0 exp(−9758.3/(T+273.15)), p = p0 exp(−8560/(T+273.15)). For wall heat transfer W = 4032 × 0.215 (T−J) [kJ/h], the equations in `plant.py` are

    dA/dt = D (5.10 − A) − r1 − r3
    dB/dt = r1 − r2 − D B
    dT/dt = D (Tf − T) − (h1 r1 + h2 r2 + h3 r3 + W/10)/(0.9342 × 3.01)
    dJ/dt = (Q + W)/(5 × 2)

The reactor volume 0.01 m³ is 10 L. The wall terms cancel after multiplying each temperature equation by its own heat capacity. Constants in columns k0, p0, h1, h2 and h3 follow Tables 1–2.

| Case | k0 [1/h] | p0 [L/(mol h)] | h1 [kJ/mol] | h2 | h3 |
|---|---:|---:|---:|---:|---:|
| Nominal | 1.287e12 | 9.043e9 | 4.20 | −11.00 | −41.85 |
| 1 | 1.327e12 | 8.773e9 | 6.56 | −9.08 | −40.44 |
| 2 | 1.247e12 | 9.313e9 | 1.84 | −12.92 | −43.26 |

Nominal Tf = 104.9 °C, D = 14.19/h, Q = −1113.5 kJ/h. Solving for equilibrium gives (2.14021053, 1.09030436, 114.19108442, 112.90659291), consistent with the original rounded values. All policies obey 3 ≤ D ≤ 35 and −9000 ≤ Q ≤ 0. The nonlinear plant is integrated with eight classical fourth-order Runge–Kutta substeps per 20 s hold. Checks compare with DOP853 and repeat selected simulations using sixteen substeps.

## Why the scalar effort proof stops here

The nominal sampled model uses a complex-step Jacobian with exact matrix-exponential discretization of the linearization. The poles are approximately 0.520, 0.812, 0.892 and 0.927. No unstable mode of the required kind exists here. In addition, the two regulated variables, B and T, depend directly on the other state deviations. Their selected output rows cannot span a left invariant subspace, as the B and T rows of the sampled matrix have nonzero entries in the A and J columns. The nonlinear equations also contain state-input products. Thus the separable unstable-mode construction is inapplicable. Theorem 1 can still be used on the linear prediction model.

Let z be the measured state deviation. Use scaled output residuals (ΔB/0.1, ΔT/2) and scaled inputs v = (ΔD/16, ΔQ/4500). Both inputs affect prediction of both outputs. The horizon is four samples, the cost is the sum of componentwise Huber losses with δ = 0.5 plus half the squared input norm at each step. With stacked output predictions Fz + Gv (local script notation), write G₀ for the first two columns of G. The unrestricted first command set is the zonotope Z = −G₀ᵀ[−δ,δ]⁸. Theorem 1 gives the exact joint image Π_U(Z) after applying the common box U, because the sampled state matrix is invertible. This applies to arbitrary reports, including physically unrealistic ones.

The first two rows K of (I+GᵀG)⁻¹GᵀF give the local gain. Both G₀ and K have rank two numerically. The comparison law projects −Kz orthogonally onto Z and then clips to U. Its image is Π_U(Z), since −Kz attains every point in Z. Its local gain agrees since both sets contain a neighborhood of zero. Projection onto Z is computed by testing polygon membership, then checking the nearest points on all edges. Thus even simultaneous, coupled input limits are respected. The local closed-loop spectral radius is approximately 0.99170, larger than its open-loop counterpart. Matching the gain and joint image alone supplies no ordering for effort, return or transient excursions. This construction is a direct benchmark application of the command-image theorem. No priority claim is made.

## Policies and numerical method

- **Huber** solves the four-step convex local prediction problem. **Projected** uses the two projections just described.
- **Quadratic** replaces the Huber loss with half the squared residual, using the same unit weights and physical input box. **Open** applies the nominal inputs throughout.
- **Scenario** is a two-stage stochastic quadratic MPC sensitivity comparator. It uses three equiprobable affine linearizations at the same nominal point, including each linearization's constant drift. The first action is common to the three scenarios and the remaining three moves are separate for each branch, allowing hypothetical model revelation after one sample. Only the shared move is applied. Every sample restarts the same optimization without learning which case occurred. The model probabilities are design assumptions. This rule can have steady-state bias, and carries no worst-case robustness guarantee. It has no access to the test realization.
- **Tuned** is a conventional quadratic controller selected separately from horizons 4 and 8 and input weights 1, 4 and 16. Tuning minimized mean 30-step realized summed squared normalized outputs plus summed squared normalized controls, using seed 61013 and 60 paired draws in each of the three joint scenarios. The winner used eight steps and input weight one. Huber, Projected, Quadratic and Scenario use fixed design weights, with no outcome-based tuning.

The online optimizations use projected gradient, cold starts and stepsize 2/(2r + ‖G‖₂²), where r is input weight and G is the corresponding stacked matrix. In Scenario the residuals and branch-specific input decisions are scaled by 1/√3. The maximum fixed-point displacement divided by stepsize must be below 10⁻¹¹ before returning. Otherwise the run fails. The common compute protocol uses no timing results from this Python study.

## Protocol and data dictionary

All cases run for 30 intervals. A return means true output errors ≤0.02 mol/L for B and ≤0.5 K for T simultaneously at all of samples 26 through 30. This is a finite-time output criterion, independent of intermediate excursions. No trial is discarded. The B tolerance follows the reference offset scale. The T tolerance, windows, grid and noise levels are sensitivity assumptions. Feed temperature and parameter endpoints come from the benchmark. Every policy receives the same complete measurement vector, with the same generated noise and disturbances on each paired trial.

- Initial is a uniform 41 × 41 grid of true (B,T) offsets spanning ±0.2 mol/L and ±6 K, at nominal A and J.
- Spike is a 41 × 41 grid of one-sample measurement errors spanning ±0.4 mol/L and ±12 K at equilibrium. There is no further noise on either grid.
- Joint0, Joint1 and Joint2 each use 1,000 independent draws. Draw initial B and T offsets independently and uniformly over the Initial rectangle, and a feed temperature uniformly over 100–115 °C. Use the stated feed and parameter case for the first 10 intervals, then restore nominal conditions. Temporary changes in kinetic and enthalpy constants are synthetic sensitivity tests. Noise at every measurement is independent uniform with half-widths (0.002 mol/L, 0.002 mol/L, 0.05 K, 0.05 K). Each case uses the same seed 20713 and trial indexing. Results across cases are therefore dependent. Recreate full realizations with `study.perturbations`.
- In trials.csv, **settled_s** is the first post-step sample after the final violating post-step sample, in seconds, for successful runs (20 s if none violate). **L1** and **L2sq** sum absolute and squared scaled input deviations over both channels and all 30 steps. **stage_sum** is the tuning criterion before averaging trials. **IAE** and **ISE** use right-endpoint rectangles in seconds, with B in mol/L and T in K deviations. Peaks use endpoints including initial states. **saturated_steps** counts samples with either input within 10⁻⁹ normalized units of a physical bound. All input limits are asserted each interval.
- Summary rows report means over all trials except settling times (returns only) and explicitly conditional common-return differences. Every contrast is against Huber, with positive effort differences indicating greater use. Higher counts require a difference above 10⁻⁸. Each stochastic return interval takes the difference between simultaneous Clopper–Pearson bounds on both discordant probabilities, with Bonferroni coverage 95% within a contrast. Continuous outcomes use approximate paired t intervals. These are descriptive pointwise intervals. There is no correction across scenarios or metrics. The Huber self-comparison is redundant.

## Findings

| Case | Huber | Projected | Quadratic | Scenario | Tuned | Open |
|---|---:|---:|---:|---:|---:|---:|
| Initial / 1681 | 1385 | 1385 | 1371 | 1369 | 1363 | 751 |
| Spike / 1681 | 1681 | 1681 | 1681 | 1681 | 1681 | 1681 |
| Joint0 / 1000 | 856 | 852 | 844 | 842 | 838 | 283 |
| Joint1 / 1000 | 805 | 796 | 791 | 788 | 788 | 359 |
| Joint2 / 1000 | 878 | 889 | 887 | 887 | 884 | 196 |

| Projected minus Huber | Return, percentage points | L1 | L2sq |
|---|---:|---:|---:|
| Joint0 | −0.4 [−2.06, 1.26] | 0.599 [0.501, 0.696] | 0.535 [0.464, 0.605] |
| Joint1 | −0.9 [−2.74, 0.96] | 0.598 [0.505, 0.691] | 0.483 [0.419, 0.546] |
| Joint2 | +1.1 [−0.43, 2.60] | 1.010 [0.874, 1.147] | 0.960 [0.840, 1.079] |

Projection lowered mean temperature IAE by 27.16, 18.29 and 57.97 K s but increased mean product IAE by 1.49, 2.10 and 1.95 mol s/L in the respective joint tests. All three return intervals span zero. On Initial, each policy in the Huber–Projected pair succeeded alone on 29 grid points. Among their 1,356 common returns, Projected used higher L1 in 749 cases and higher L2sq in 824. Spike has no true disturbance, so open loop remains exactly at the nominal solution up to numerical precision. None of the comparisons identifies a nonlinear basin or establishes a general multivariable effort guarantee.
