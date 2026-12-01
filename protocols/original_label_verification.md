# Original synthetic warning-label verification

## Purpose

Resolve the archived discovery trajectory-label
verification limitation in the numerical audit.

This is a retrospective computational consistency
assessment, not a new confirmatory experiment.

## Inputs

- code/compartment/cases.csv
- code/compartment/state_sensitivity_cases.csv
- code/compartment/predictions.csv
- code/compartment/state_sensitivity_predictions.csv
- code/compartment/target_confirmation_counts.csv

## Fixed design

Original discovery configurations: 192.
Original confirmation configurations: 144.

Divergence warning:
D_error1 > 0.01.

Trajectory warning:
state_error1 > 0.001.

Both inequalities are strict.

The trajectory threshold was originally selected
after inspecting error distributions. This
verification does not change its exploratory status.

## Verification requirements

1. Validate all input schemas and record counts.
2. Require unique split and case_id combinations.
3. Require complete configuration identifiers.
4. Match archived configurations across case files.
5. Verify common parameters, errors and diagnostics.
6. Require finite, nonnegative trajectory errors.
7. Independently reconstruct both warning labels.
8. Require exact case-level label agreement.
9. Verify confirmation prediction labels for all
   five diagnostic methods and both warning targets.
10. Verify prospective discovery class counts.
11. Report configurations nearest each threshold.
12. Preserve all existing archived evidence.

## Numerical acceptance

Configuration identifiers and labels must agree
exactly.

Shared floating-point quantities must agree with
absolute tolerance 1e-10 and relative tolerance
1e-7, consistent with the existing geometry
reconstruction protocol.

No missing or nonfinite values are permitted.

No threshold changes, exclusions, substitutions
or tolerance adjustments are permitted after
inspection of the verification results.

## Expected class counts

Divergence discovery:
68 negative, 124 positive.

Divergence confirmation:
67 negative, 77 positive.

Trajectory discovery:
80 negative, 112 positive.

Trajectory confirmation:
58 negative, 86 positive.

## Scope and limitations

The audit will not import the original benchmark
or state-sensitivity implementation.

It will not regenerate configurations, integrate
ODEs, refit classifiers or resample bootstrap cases.

Agreement establishes consistency of archived
configuration-level labels and numerical records.

It does not independently establish the accuracy
of the underlying ODE solutions or sensitivities.
Those questions are reserved for subsequent
independent numerical verification.

The prospective experiment's archived discovery
counts can be checked, but its historical training
labels were not separately archived at case level.
