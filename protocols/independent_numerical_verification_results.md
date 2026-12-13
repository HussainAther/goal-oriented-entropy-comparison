# Independent numerical verification results

## Status

PASS under the prespecified numerical acceptance criteria.

Execution date: 2026-12-12.

## Provenance

- Protocol commitment: f39ede7.
- Implementation commitment: 4c1d5d8.
- Original configuration inventory: 1,336.
- Original discovery configurations: 192.
- Original confirmation configurations: 144.
- Prospective confirmation configurations: 1,000.
- No replacement or exclusion of configurations.
- No post-execution modification of acceptance tolerances.

## Numerical method

The independent implementation used Radau integration
with relative tolerance 1e-12 and absolute tolerance 1e-14.

First- and second-order sensitivity coefficients were
reconstructed from centered finite differences and
Richardson extrapolation, independently of the original
analytic variational equations.

Five relative perturbation fractions were used:

0.04, 0.02, 0.01, 0.005, 0.0025.

The finest prespecified Richardson level was retained.

## Execution results

| Quantity | Result |
|---|---:|
| Configurations completed | 1336 |
| ODE integrations under the specified design | 16032 |
| Archive comparisons passed | 10688 |
| Richardson convergence comparisons passed | 10688 |
| Divergence labels reproduced | 1336 |
| Trajectory labels reproduced | 1336 |
| Total acceptance comparisons passed | 24048 |
| Failed configurations | 0 |
| Missing configurations | 0 |
| Execution time in seconds | 557.860441958 |
| Protected original archive files verified | 16 |

## Archive agreement

| Quantity | Median absolute discrepancy | Maximum absolute discrepancy | Maximum tolerance ratio |
|---|---:|---:|---:|
| D_error1 | 8.796958e-12 | 3.046365e-09 | 0.011332035 |
| D_error2 | 1.526615e-10 | 1.119438e-08 | 0.108791554 |
| state_error1 | 9.079809e-13 | 3.320074e-10 | 0.008434359 |
| entropy_exact | 1.543112e-10 | 1.136056e-08 | 0.069921415 |
| goal_linear | 1.547559e-10 | 1.129845e-08 | 0.069645374 |
| fisher_norm | 1.302527e-10 | 5.507679e-09 | 0.036361656 |
| fisher_alignment | 7.943160e-11 | 5.695136e-09 | 0.043327252 |
| state_norm | 1.234788e-10 | 5.517121e-09 | 0.039143355 |

The largest archive tolerance ratio was 0.108791554,
for D_error2 in prospective confirmation case 508.

The largest final Richardson convergence tolerance
ratio was 0.082939792, for D_error2 in discovery case 82.

All ratios remained below the acceptance boundary of 1.

## Richardson-level behavior

Median maximum absolute changes between successive
Richardson levels were:

| Level | u | w | p1 | p2 |
|---|---:|---:|---:|---:|
| 2 | 2.674407e-09 | 5.302880e-10 | 3.042443e-09 | 2.814021e-09 |
| 3 | 1.721855e-10 | 6.585985e-10 | 1.949751e-10 | 8.155583e-10 |
| 4 | 3.182111e-11 | 1.616995e-09 | 3.017542e-11 | 1.732554e-09 |

First-order sensitivity differences decreased across
successive levels.

Second-order coefficient differences increased at finer
steps. This behavior is consistent with finite-difference
cancellation and amplification of numerical integration
errors, although their individual contributions were
not separately quantified.

Monotonic convergence was not a prespecified acceptance
requirement.

All final diagnostic convergence comparisons passed.

## Initial conditions and mathematical consistency

Maximum raw centered-difference initial residuals:

- First variation: 4.307665e-14.
- Second coefficient: 4.439656e-12.

The implementation enforced the exact analytical initial
conditions after recording the raw residuals.

Maximum observed Bregman identity discrepancy:

9.25502079487939e-17.

## Evidence inventory

| Evidence | Records |
|---|---:|
| Configuration comparisons | 1336 |
| Richardson-level records | 5344 |
| Reconstructed trajectory records | 54776 |
| Centered initial-condition residuals | 6680 |
| Acceptance summary records | 72 |
| Convergence summary records | 144 |
| Failure records | 0 |
| Total CSV data records | 68352 |

The execution environment is retained separately as JSON.

All eight generated evidence files are covered by
independent_numerical_SHA256SUMS.txt.

## Interpretation

The results support numerical consistency between the
original analytic sensitivity implementation and the
alternative finite-difference reconstruction across
the complete archived synthetic configuration inventory.

The findings reduce concern that the archived synthetic
diagnostics and warning labels depend on a particular
ODE solver or analytic sensitivity implementation.

## Limitations

This experiment is an independent numerical
reconstruction of the same mathematical model.

It is not external scientific replication, an independent
ecological reconstruction, or a new statistical
confirmation experiment.

Agreement between successive Richardson levels does not
constitute a certified numerical error bound.

The experiment did not establish monotonic convergence
of every sensitivity coefficient.

The original diagnostic classifiers were not independently
refitted in this experiment.

Independent post-export reconstruction of the diagnostic
quantities and acceptance summaries remains pending.
