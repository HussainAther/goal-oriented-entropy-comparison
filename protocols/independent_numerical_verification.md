# Independent synthetic numerical verification

## Purpose

Independently reconstruct the numerical evidence
underlying the synthetic compartment benchmarks.

This is a retrospective numerical verification
of fixed archived configurations, not a new
statistical confirmation experiment.

## Archived inputs

- code/compartment/state_sensitivity_cases.csv
- code/compartment/target_confirmation_cases.csv

The original benchmark implementation will not
be imported by the independent reconstruction.

## Fixed configuration sets

- Original discovery: 192 configurations
- Original confirmation: 144 configurations
- Prospective confirmation: 1000 configurations

Total: 1336 configurations.

All archived parameters, initial conditions and
perturbation amplitudes will be retained.

No configuration regeneration, replacement,
exclusion or random sampling is permitted.

## Independent numerical method

Implement the compartment vector field separately
from the original benchmark.

Use scipy.integrate.solve_ivp with method Radau.

Relative integration tolerance: 1e-12.
Absolute integration tolerance: 1e-14.

Use 41 equally spaced evaluation times on [0, 5].

Require successful integration, finite outputs,
complete time grids and positive state values.

## Finite-difference sensitivities

Let X(t;s) denote the nonlinear solution with
initial condition x0 + s*e1.

Use relative shift fractions:

    0.04
    0.02
    0.01
    0.005
    0.0025

For each fraction f, set delta = f*x10.

Estimate the first variation using:

    u_delta = (X_plus - X_minus)/(2*delta)

Estimate the second-order Taylor coefficient using:

    w_delta = (X_plus - 2*X_ref + X_minus)/(2*delta**2)

The second-order coefficient includes the
Taylor-series factor of one half.

## Richardson extrapolation

For each adjacent pair of step sizes, compute:

    u_R = (4*u_fine - u_coarse)/3

    w_R = (4*w_fine - w_coarse)/3

Use the finest Richardson pair as the primary
reconstruction for every configuration.

Do not select a different step size based on
agreement with archived benchmark quantities.

Retain the preceding Richardson estimates
for convergence assessment.

## Reconstructed trajectories

Using the archived perturbation epsilon:

    p1 = X_ref + epsilon*u_R

    h = epsilon**2*w_R

    p2 = p1 + h

Independently integrate the actual nonlinear
trajectory at the archived perturbation amplitude.

Require positive and finite reconstructed states.

## Reconstructed quantities

For every configuration, independently compute:

- First-order relative divergence error
- Second-order relative divergence error
- First-order relative trajectory error
- Exact entropy diagnostic
- Goal-linear diagnostic
- Fisher-norm diagnostic
- Fisher-alignment diagnostic
- State-norm diagnostic
- Divergence warning label
- Trajectory warning label

Retain the original time masks, normalization
conventions, weights and denominator floors.

Use strict warning inequalities:

    D_error1 > 0.01

    state_error1 > 0.001

## Numerical acceptance

For the first-order and second-order divergence
errors and all five diagnostic features:

    absolute tolerance = 1e-7
    relative tolerance = 1e-5

For the first-order trajectory error:

    absolute tolerance = 1e-8
    relative tolerance = 1e-5

Require exact agreement of both warning labels.

These are numerical verification tolerances,
not certified mathematical error bounds.

## Convergence assessment

Report differences between successive Richardson
estimates for both sensitivity coefficients.

Report maximum absolute differences in the
reconstructed first-order and second-order
trajectories.

Report discrepancies in all eight continuous
case-level quantities across Richardson levels.

Compare the finest two Richardson reconstructions
using the same quantity-specific tolerances as
the archived-evidence comparison.

Report convergence failures explicitly.

Do not assume monotonic convergence because
finite-precision cancellation may dominate at
smaller finite-difference step sizes.

## Reporting requirements

For every reconstructed quantity, report:

- Number of configurations evaluated
- Maximum absolute discrepancy
- Median absolute discrepancy
- 95th percentile absolute discrepancy
- Number exceeding the acceptance tolerance

Report both warning-label disagreement counts.

Report results separately for each ensemble
and for the complete configuration set.

Record integration failures, positivity failures
and convergence failures without silently
discarding affected configurations.

## Evidence preservation

Do not overwrite any existing experimental CSV.

Verify registered archive hashes before and
after numerical reconstruction.

Save independent numerical evidence under
distinct filenames.

## Scope and limitations

This verification uses the same mathematical
model and archived configurations.

It changes the integration algorithm and
sensitivity reconstruction method.

It does not independently validate the model
against physical observations.

It does not constitute external replication,
new classifier training or new statistical
confirmation.

The original trajectory-warning threshold
retains its exploratory origin.


## Exact diagnostic conventions

Use the original initial state as the fixed
divergence weight vector.

Evaluate divergence errors only at positive
times for which true divergence exceeds 1e-10.

Evaluate all five diagnostic features at all
40 positive evaluation times.

Evaluate the trajectory error over all 41
evaluation times and both state components.

Use the following denominator floors:

- Relative trajectory error: 1e-12
- Entropy and goal-linear diagnostics: 1e-12
- Fisher norm denominator: 1e-12
- Fisher alignment denominator: 1e-12
- State norm denominator: 1e-14

Evaluate the Fisher metric at the first-order
approximation p1.

Apply the absolute value to the signed sum
S+C, rather than adding absolute values.

Require maximum absolute Bregman identity
discrepancy no greater than 1e-9.

## Initial sensitivity conditions

For every finite-difference and Richardson
sensitivity estimate, enforce the analytically
known initial conditions:

    u(0) = [1, 0]
    w(0) = [0, 0]

Record the raw finite-difference initial
residuals before enforcing these conditions.

This does not require the original analytic
Jacobian or Hessian implementation.

## Archived label conventions

For state_sensitivity_cases.csv:

    divergence_label = archived divergence label
    label = archived trajectory label

For target_confirmation_cases.csv:

    label = archived divergence label

Reconstruct its archived trajectory label
using state_error1 > 0.001.

Require exact agreement with the appropriate
archived warning labels.

## Configuration integrity

Read floating-point CSV fields using round-trip
precision.

Require unique split and case_id combinations.

Require complete identifiers:

- discovery: 0 through 191
- confirmation: 0 through 143
- prospective_confirmation: 0 through 999

Require finite archived numerical inputs,
positive model parameters and positive
initial states.

Require nonnegative archived error and
diagnostic quantities.

## Numerical comparison rule

For a reconstructed value v and comparison
reference z, require:

    abs(v-z) <= atol + rtol*abs(z)

For archive comparisons, z is the archived
value.

For convergence comparisons, z is the finest
Richardson estimate.

Require finite values before applying the
comparison rule.

Both archived-evidence agreement and finest
two-level convergence must pass for every
continuous quantity.

Exact label agreement is an additional
acceptance requirement.

No tolerance, threshold or step-size changes
are permitted after inspecting reconstruction
results.

## Observed threshold margins before execution

Original discovery minimum divergence margin:

    6.28824632039008e-05

Original discovery minimum trajectory margin:

    1.5574903573000246e-06

Prospective confirmation minimum divergence
margin, case 675:

    3.5124933999916563e-07

Prospective confirmation minimum trajectory
margin, case 748:

    4.3997324270005425e-07

These archived margins motivate explicit
label verification but are not numerical
integration error bounds.

## Additional evidence retention

Retain the finest reconstructed reference,
actual, first-order and second-order
trajectories, together with first and
second-order sensitivity coefficients.

Retain all 41 evaluation times.

These records will support subsequent
independent component-level verification
of the elementary geometric remainder bounds.

Retain all four Richardson levels of
case-level diagnostic and error quantities.

Record numerical failures by configuration
identifier and failure category.

A failed acceptance criterion must produce
a nonzero process exit status while preserving
the available numerical evidence.

## Execution environment

Record Python, NumPy and SciPy versions,
operating system, architecture and elapsed
execution time.

The primary experiment uses serial execution.

No random numbers are required.

The protocol and implementation must be
committed before the full reconstruction
experiment is executed.
