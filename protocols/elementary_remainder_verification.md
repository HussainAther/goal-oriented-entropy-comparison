# Independent elementary geometric remainder verification

Protocol date: 2026-12-12

## 1. Purpose

This retrospective mathematical verification addresses
the remaining component-level arithmetic verification
gap in the synthetic geometry investigation.

The original geometry audit independently verified
derived identities, sufficient conditions, combined
bounds, aggregation, and archived inequality decisions.

However, it did not independently reconstruct the
three elementary remainder bounds from their
underlying state components.

The present investigation performs that reconstruction
using the independently generated Radau and
finite-difference trajectories archived during F.2.

## 2. Scientific status

This investigation is retrospective.

The mathematical verification protocol is committed
before implementation and execution of the new
component-level arithmetic checks.

The underlying numerical trajectories and previous
geometry results already exist.

This is not a prospective statistical experiment,
a new ODE integration experiment, or an independent
scientific replication.

## 3. Baseline provenance

Baseline repository commit:

7ffe10da5b0774c06b9b202d88ee5c6e368809d4

Independent numerical protocol:

f39ede7

Independent numerical implementation:

4c1d5d8

Archived independent numerical evidence:

2487fad

Independent post-export arithmetic audit:

eab5757

Completed F.2 integration:

7ffe10d

All 24 protected experimental evidence files must
retain their existing SHA-256 hashes before and
after implementation testing and full execution.

## 4. Input evidence

Primary trajectory input:

code/compartment/independent_verification_trajectories.csv

Configuration inputs:

code/compartment/state_sensitivity_cases.csv

code/compartment/target_confirmation_cases.csv

Original geometry evidence is retained unchanged.

The original geometry archive contains derived
quantities but does not contain the complete
component-level state vectors required for exact
independent reconstruction of that experiment.

Consequently, the present verification evaluates
the mathematical inequalities on the independently
reconstructed trajectories rather than claiming
exact reproduction of the original geometry archive.

## 5. Fixed configuration inventory

Discovery: 192 configurations.

Original confirmation: 144 configurations.

Prospective confirmation: 1000 configurations.

Total: 1336 configurations.

Configuration identity is the pair:

(split, case_id)

Every configuration must contain exactly 41
trajectory records on the original time grid:

t = 0, 0.125, ..., 5.

The initial record is retained for structural and
initial-condition checks.

The elementary inequality investigation evaluates
all 40 strictly positive time points.

Expected positive-time records: 53440.

Potential elementary inequality comparisons: 160320.

No configurations or positive-time records may be
replaced or silently excluded.

## 6. Component-level reconstruction

Let X denote the reference state.

Let p denote the exported first-order approximation.

Let z denote the exported second-order approximation.

Define:

q = p - X

h = z - p

The weights are fixed at the positive initial
reference state:

omega = (x10, x20)

The primary arithmetic reconstruction obtains q
and h by subtracting the represented state
components at high precision.

The exported sensitivity-based correction is used
for a separate structural consistency check.

This distinction prevents floating-point addition
and subtraction discrepancies from mixing
inconsistent state representations within the
elementary inequality calculations.

The represented states are not claimed to be exact
solutions of the underlying differential equations.

## 7. Input validation

Require:

- Exact configuration identifier inventory.
- No duplicate configuration-time records.
- Exact expected time grid for every configuration.
- Finite component-level numerical inputs.
- Strictly positive reference states.
- Strictly positive first-order approximations.
- Strictly positive second-order approximations.
- Strictly positive initial reference weights.
- Consistency between initial reference states
  and archived configuration weights.
- Consistency between exported second-order states
  and the exported first-order states plus the
  archived sensitivity-based correction.

Structural numerical comparisons use:

absolute tolerance = 1e-12

relative tolerance = 1e-10

These tolerances apply only to structural consistency
checks, not to elementary inequality acceptance.

Invalid structural evidence constitutes failure.

## 8. Weighted divergence and Fisher quantities

Define weighted I-divergence:

D(y | x) =
    sum_i [
        y_i log(y_i / x_i) - y_i + x_i
    ] / omega_i

Define:

d1 = D(p | X)

S = sum_i h_i log(p_i / X_i) / omega_i

C = D(z | p)

Q = sum_i q_i^2 / (omega_i p_i)

H = sum_i h_i^2 / (omega_i p_i)

L = sum_i q_i h_i / (omega_i p_i)

Define relative component displacements:

a = max_i |q_i| / p_i

b = max_i |h_i| / p_i

The implementation must independently evaluate
these expressions from the component-level states.

It must not import the original geometry evaluator,
original benchmark model, or existing numerical
audit divergence implementation.

## 9. Elementary remainder terms

Define:

R_S = S - L

R_C = C - H / 2

R_D = d1 - Q / 2

The elementary remainder bounds are:

B_S =
    sum_i [
        |h_i| q_i^2 / (omega_i p_i^2)
    ] / [2 (1-a)^2]

B_C =
    sum_i [
        |h_i|^3 / (omega_i p_i^2)
    ] / [6 (1-b)^2]

B_D =
    sum_i [
        |q_i|^3 / (omega_i p_i^2)
    ] / [3 (1-a)^3]

The evaluated inequalities are:

|R_S| <= B_S

|R_C| <= B_C

|R_D| <= B_D

## 10. Bound-specific applicability

B_S is applicable when a < 1.

B_C is applicable when b < 1.

B_D is applicable when a < 1.

Positive states and weights are mandatory
structural conditions for all calculations.

The elementary bounds do not require Q > 0,
inactive diagnostic denominator floors, or
2 B_D < Q.

Those additional conditions concern the combined
normalized quadratic and alignment bounds.

A nonapplicable elementary inequality must be
recorded explicitly and must not be counted as
a successful inequality comparison.

No additional applicability restrictions may be
introduced after examining the results.

## 11. Arithmetic precision

Parse archived floating-point values using
round-trip conversion.

Convert each represented floating-point input
using Decimal.from_float.

Perform the primary component-level arithmetic
using Python Decimal with 50-digit precision.

Use natural logarithms evaluated within the
Decimal arithmetic context.

The primary arithmetic must not convert
intermediate quantities to binary floating point.

All elementary inequality decisions must be
made before any conversion for reporting.

The arithmetic is high precision but is not
interval arithmetic or formally certified
rounding-error analysis.

## 12. Inequality acceptance

For every applicable bound define:

error = absolute value of the corresponding remainder

excess = error - bound

Record the strict numerical comparison:

error <= bound

Also record the arithmetic-adjusted comparison:

error <= bound + tolerance

where:

tolerance = 1e-40 + 1e-35 * abs(bound)

The arithmetic-adjusted tolerance is fixed
before implementation and execution.

It is not an estimate of ODE integration error.

The primary numerical acceptance criterion is
zero arithmetic-adjusted violations.

All strict violations must also be reported,
including those accepted within the fixed
arithmetic tolerance.

A strict violation must not be described as
strict inequality satisfaction.

For a positive bound, report error / bound.

For a zero bound, retain the error and excess,
but report the ratio as undefined.

Zero-bound comparisons remain subject to
the same acceptance rules.

## 13. Higher-precision sensitivity check

Repeat every strict numerical violation at
80-digit Decimal precision.

Use the original represented state inputs.

Report whether the strict comparison changes
at higher precision.

Do not replace the primary 50-digit results.

Higher-precision calculations are diagnostic
and do not authorize changes to the original
acceptance tolerance or applicability criteria.

## 14. Required regression tests

Include tests for:

- Identical states and zero corrections.
- Zero first-order displacement.
- Zero second-order correction.
- Positive and negative component corrections.
- Mixed-sign component displacements.
- Nonuniform positive reference weights.
- Small component displacements.
- Applicability boundaries at a = 1 and b = 1.
- Bound-specific applicability.
- Invalid nonpositive states or weights.
- Nonfinite numerical inputs.
- Duplicate and incomplete trajectory records.
- Structural inconsistency in archived corrections.
- Strict and arithmetic-adjusted decisions.
- Zero-bound ratio handling.
- Summary count and aggregation consistency.

Regression tests must pass before full execution.

The implementation and tests must be committed
before the full investigation is executed.

## 15. Required output evidence

Retain one pointwise record for each of the
53440 positive-time trajectory records.

Each record must identify:

- Configuration split and identifier.
- Time.
- Relative displacements a and b.
- Divergence and Fisher quantities.
- Signed elementary remainders.
- Elementary bounds.
- Absolute remainder magnitudes.
- Bound-specific applicability.
- Strict comparison decisions.
- Arithmetic-adjusted decisions.
- Signed excesses.
- Defined error-to-bound ratios.
- Higher-precision diagnostic results when needed.

Retain configuration-level and pooled summaries.

Report each ensemble separately and all ensembles
combined.

For each elementary bound report:

- Potential comparisons.
- Applicable comparisons.
- Nonapplicable comparisons.
- Strict violations.
- Arithmetic-adjusted violations.
- Zero-bound comparisons.
- Defined ratio counts.
- Median, 95th percentile, and maximum ratios.
- Maximum signed excess.
- Worst applicable configuration and time.

Retain structural failure records and execution
metadata, including software versions, arithmetic
precision, tolerances, runtime, and final verdict.

## 16. Completion criteria

Successful completion requires:

- Exact configuration and trajectory inventories.
- All structural consistency checks passed.
- All applicable inequalities evaluated.
- No arithmetic-adjusted inequality violations.
- All strict violations explicitly documented.
- All output inventories internally consistent.
- Regression tests passed.
- All 24 existing evidence hashes preserved.

Nonapplicable inequalities are not failures of
the mathematical result, but their counts must
be explicitly reported.

Any unexpected structural or numerical failure
must be preserved and investigated.

No post-execution changes to the protocol,
configuration inventory, arithmetic tolerance,
or applicability criteria are permitted as a
means of obtaining a successful verdict.

## 17. Scope limitations

No new ODE integrations.

No new parameter sampling.

No classifier refitting.

No statistical threshold modifications.

No changes to the original geometry experiment.

No modification of protected experimental evidence.

No claim of exact replay of the original
component-level geometry calculations.

No claim of certified numerical error bounds.

No claim that empirical inequality checks
constitute a mathematical proof.

The investigation complements the analytical
proofs and the original numerical geometry
validation using an independently reconstructed
set of represented state trajectories.
