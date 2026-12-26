# A shared input budget

The two-coordinate experiment is a deterministic check of the shared-budget theorem. Run `python shared/study.py` and `python shared/screen.py` from the repository root using the project environment. They use no plant or controller code from the baseline. The first script checks the five grids, independent full-plan solves and a rational example. The second reproduces an exploratory search. Results in this directory are independent of the nonlinear reactor study.

## Designs and comparisons

Use x⁺ = 1.9 x + u, ‖u‖₁ ≤ 0.5 at every prediction step, N = 4. H minimizes the sum over the horizon of β times the two componentwise Huber losses on successor states plus half the squared Euclidean input norm. Q is the negative Euclidean projection of Kx onto the same budget ball. K is the common local gain from the unconstrained quadratic program. No separability of the shared constraint is assumed.

The primary choice β = 0.025, δ = 1.5 comes from the command-image and basin formulas. The scalar free plateau 0.334225 δ must be at least 0.5 to include both axis extrema in the Huber image. The free radius (274360/927931) δ must be smaller than 0.5/0.9 for strict basin enlargement. At 1.5 the plateau is 0.5013375 and the radius is 0.4435028. The full images therefore coincide with the input ball. This choice follows from the mathematics after investigating the δ = 1 example, where only the maximum aggregate expenditure agrees and Huber cannot reach the axis extrema.

The three higher-weight cases exercise competition at future prediction steps as well as at the first. At β = 0.08, the three-move local gain is approximately 0.95509, above the 0.9 threshold, so a second-stage limit can matter near the boundary. The δ = 0.75 case was selected after a small exploratory screen to show simultaneous activation of a future constraint and unequal applied sequences. We retain all candidates and outcomes in `data/screen.csv` for that screen, which used the 763 grid points with ‖x‖₁ > 0.52. Results are counts on specified grids, with no probability interpretation.

## Numerical checks

The starts are (i,j)/200 with nonnegative integers i and j satisfying i+j ≤ 111. The grid covers all lattice points in the nonnegative quadrant strictly inside the projected basin, including the origin and points on both axes. Sign reflection accounts for the other quadrants. No comparison of area can be inferred from counting points on axes with equal weights.

Write v = −u, stack the four predicted states as Fx − Gv and use corrections as decision variables. The gradient is v − β Gᵀ clip(Fx − Gv, ±δ). Each step of projected gradient uses 2/(2+β‖G‖₂²), projecting each stage separately by clipping both transformed coordinates v₁+v₂ and v₁−v₂ to ±0.5 and inverting the orthogonal transformation up to scale. The fixed-point displacement divided by step size is below 10⁻¹³ in maximum absolute component. A cap of 400 iterations triggers an error on nonconvergence. No sample required more than 119 iterations. For 36 states per design (seed 1947, including signed off-grid starts) SciPy SLSQP used a direct forward recursion with finite differences and four half-spaces per stage. Across these 180 plans the maximum component discrepancy was below 2 × 10⁻⁷. The SLSQP tolerance check is independent of the projected-gradient effort comparisons.

For each scalar initial coordinate the free quadratic plan is p times the coordinate, where p = (I+βGᵀG)⁻¹ βGᵀF and K = p₁. A sufficient linear tail condition for H is ‖x‖₁ < min(δ/‖F−Gp‖∞, 0.5/‖p‖∞). It makes the free quadratic optimizer stationary for H with a feasible plan. For Q use ‖x‖₁ < 0.5/K. Once either policy reaches its own threshold the state decays geometrically by t = 1.9−K, yielding exact tail formulas K‖x‖₁/(1−t) and K²‖x‖₂²/(1−t²) evaluated in double precision. Classification uses a 10⁻¹² margin for entering each linear region or exceeding the outer radius 0.5/0.9. The reverse triangle inequality precludes recovery beyond that radius. A 100-step cap would report unresolved cases. There were none.

`data/grid.csv` records the early stopping step and classification, budget hits, absolute and squared totals and the maximum applied command difference per common return. Nonreturning paths have undefined totals. Prefix fields are the largest Q minus H cumulative differences through the finite comparison trace, which includes the first common geometric move. Aggregate constraints count as hits within 10⁻¹⁰. The future indicators include any later stage in any plan before entry into the linear tail. The dual test compares the infinity norm of the stage objective gradient to 10⁻⁹, since this norm equals the stage multiplier for a binding budget. Every reported H hit on a common return was accompanied by a positive multiplier. The nonlinear indicator tests whether any predicted coordinate exceeded the Huber threshold by more than 10⁻¹⁰. Strict effort differences and different sequences use an absolute tolerance of 10⁻⁸. Across all common returns the two signed margins H minus Q were each bounded below numerically by −1.3 × 10⁻¹².

## Outcomes

The two local gains are 0.9690693 and 1.2436229. Both are below 1.9−1/1.9. Projected feedback returned from all 6,328 starts in every row. The other columns after H returns refer only to common returns. Both hit means each policy exhausted the common budget at least once. Future means an active constraint later than the first move in at least one H plan.

| β | δ | H returns | Both hit | Future | Different | Lower J₁ | Lower J₂ | Both lower and both hit |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| .025 | 1.5 | 5772 | 474 | 0 | 882 | 782 | 882 | 74 |
| .025 | 1 | 3558 | 34 | 0 | 1058 | 1058 | 1058 | 34 |
| .08 | 1 | 6328 | 3007 | 392 | 0 | 0 | 0 | 0 |
| .08 | .5 | 6328 | 2929 | 0 | 2852 | 650 | 2852 | 300 |
| .08 | .75 | 6328 | 3007 | 248 | 756 | 0 | 756 | 0 |

In the primary case Q increased first-move squared effort on all 882 different trajectories. It reduced total squared effort on those same trajectories. Including the 4,890 ties, the common-return means changed from 5.129484 to 5.052781 for J₁ and from 0.685807 to 0.655672 for J₂. In the final row, 148 of 248 cases with active future budgets had strictly smaller squared effort under Q. The full results are in `data/summary.json`.

## An exact tie in absolute effort

`rational_tie()` independently verifies the following two-step case with fractions and stores the results in `data/tie.json`. Choose a = 3/2, β = 2/5, δ = 11/20, P = 1/2 and x = (67/100, 2/25). The local gain is 219/286. The H correction (5699/12050, 163/6025) has first budget multiplier 421/6025 and a slack second budget. Direct two-step stationarity is checked in the script. Projection gives (27221/57200, 1379/57200). Both succeeding states have norm 5/8 and admit feasible linear plans. Consequently both absolute sums are 1399/608. Their squared sums differ, approximately 0.595569 for H and 0.594944 for Q.
