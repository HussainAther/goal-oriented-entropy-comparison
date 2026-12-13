# Cross-Platform Computational Reproducibility Protocol

## 1. Provenance and purpose

Protocol date: 2026-12-13.

Reference evidence commit:
248780a91a442d47d44669c2aff2e6f8855ca20b.

The original computational environment is macOS
27.2.1 on ARM64, with Python 3.11.18.

This investigation assesses computational
reproducibility on a different operating system
and processor architecture.

It is not a new scientific experiment, independent
external replication, or a new prospective sample.

The protocol must be committed before the new
cross-platform regeneration is executed.

## 2. Execution environment

The proposed execution environment is GitHub Actions
using an Ubuntu 24.04 x86-64 runner.

Reuse the existing environment.yml specification.

Preserve the pinned versions of the principal
scientific dependencies:

- NumPy 2.1.3.
- SciPy 1.15.1.
- pandas 2.2.3.
- scikit-learn 1.6.1.
- Matplotlib 3.10.0.
- pytest 9.2.0.

Python must remain within the 3.11 series.

Record the exact resolved Python version, package
versions, package builds, operating system,
architecture, numerical library configuration,
thread settings, source commit, runner identity,
execution duration, and workflow run identifier.

Use one numerical-library thread where supported.

The environment specification is not a complete
cross-platform dependency lock. Differences in
resolved transitive dependencies must be recorded.

## 3. Archive preservation

The original checkout is the immutable reference
for numerical comparisons.

All 29 protected evidence files must pass their
existing SHA-256 manifests before and after the
investigation.

All scientific regeneration must occur in disposable
execution directories separate from the reference.

Do not overwrite the reference evidence.

Do not regenerate or replace the reference checksum
manifests to accommodate Linux output.

Do not delete reference evidence to enable a runner.

Any required output cleanup must be restricted to
explicitly enumerated generated files inside the
disposable execution directory.

The untracked local main.qmd.bak file is outside
the scope of this investigation.

## 4. Track A: archived evidence verification

Execute:

1. Central archive verification.
2. Existing numerical audits.
3. Complete scientific regression suite.
4. Final archive verification.

The baseline regression suite contains 352 tests.
All existing tests and any newly introduced
cross-platform comparison tests must pass.

Track A does not establish regeneration by itself.

## 5. Track B: numerical regeneration

### 5.1 Ecological benchmark

Reuse the isolated ecological reproduction pipeline.

Regenerate the perturbation, feature, confirmation,
and matched-comparator stages.

Require exact agreement of configuration identifiers,
method identifiers, warning labels, and sample counts.

Compare all 1008 matched prediction probabilities.

Compare matched ROC AUC and Brier scores.

Require all existing ecological verification checks
to pass.

Explicitly reject nonfinite probabilities and
probabilities outside the interval [0, 1].

### 5.2 Original synthetic benchmark

Regenerate the original 192 discovery and
144 confirmation configurations using the
existing fixed seeds and generating distributions.

Compare model parameters, initial conditions,
errors, diagnostic features, warning labels,
predictions, metrics, and bootstrap contrasts.

Regenerate the exploratory trajectory-error
sensitivity analysis using its existing threshold.

Do not change either warning definition.

### 5.3 Prospective synthetic confirmation

Regenerate all 1000 prospective confirmation
configurations using the original fixed seed.

Reuse the original discovery ensemble,
classifier specification, warning thresholds,
and 5000 paired bootstrap replicates.

Compare configurations, labels, predictions,
metrics, bootstrap contrasts, and interval endpoints.

Require both prespecified reversal hypotheses
to remain supported.

### 5.4 Ecological bootstrap robustness

Regenerate the four ecological bootstrap schemes
using their existing seeds and 5000 replicates
per scheme.

Use the fixed archived matched predictions as input.

Compare all 20000 replicate records and
48 summary records.

This isolates cross-platform statistical computation
from differences in ecological ODE integration.

Require the primary entropy-minus-Fisher-norm
intervals to retain their original interpretation.

### 5.5 Geometry validation

Use the fixed archived prospective configurations.

Regenerate the original geometry validation.

Require 1000 configuration records and
40000 positive-time records.

Require the original numerical acceptance
conditions and bound-violation criteria.

Compare reconstructed diagnostic quantities
using the applicable tolerances in Section 6.

Report applicability counts, bound-violation counts,
correlations, and remainder-to-bound ratios.

Do not require exact agreement of floating-point
rounding residuals or near-zero bound ratios.

### 5.6 Independent numerical reconstruction

Use all 1336 fixed archived configurations.

Reuse the independent Radau solver, integration
tolerances, finite-difference shifts, Richardson
extrapolation, and original acceptance criteria.

Require all 16032 planned ODE integrations and
24048 numerical acceptance decisions to complete.

Require all original warning labels to agree.

Require all original numerical acceptance criteria
to pass, including the finest-level convergence
comparisons.

Retain the regenerated trajectories for the
elementary remainder verification.

The original runner verifies protected archives
internally. The cross-platform implementation must
preserve these checks without confusing regenerated
outputs with the immutable reference.

If necessary, invoke the existing computation and
export functions from an isolation wrapper rather
than modifying the scientific algorithms.

### 5.7 Elementary remainder verification

Evaluate the elementary inequalities using the
Linux-reconstructed trajectories from Section 5.6.

Reuse the original 50-digit arithmetic and
80-digit diagnostic procedure.

Preserve the original arithmetic and structural
tolerances.

Require 1336 configurations, 53440 positive-time
records, 4008 configuration-summary records,
and 12 pooled-summary records.

Require all 160320 elementary inequalities to
be applicable and to pass the adjusted criterion.

Report strict violations separately.

For exact reproduction of the macOS strict-pass
finding, require zero strict violations.

Any strict violation that passes the adjusted
criterion must be reported as a difference,
not concealed or reclassified as strict agreement.

Report all diagnostic repetitions and their outcomes.

## 6. Numerical comparison tolerances

For a finite regenerated quantity x and its
finite archived reference z, require:

    abs(x - z) <= atol + rtol * abs(z)

Use the following tolerances:

| Quantity | atol | rtol |
|---|---:|---:|
| Parameters and initial conditions | 1e-12 | 1e-10 |
| Divergence errors | 1e-7 | 1e-5 |
| Trajectory errors | 1e-8 | 1e-5 |
| Diagnostic features | 1e-7 | 1e-5 |
| Predicted probabilities | 1e-7 | 1e-6 |
| ROC AUC | 1e-6 | 0 |
| Brier scores | 1e-7 | 1e-6 |
| Bootstrap AUC contrasts and endpoints | 1e-6 | 0 |
| Bootstrap Brier contrasts and endpoints | 1e-7 | 1e-6 |

These tolerances are numerical acceptance criteria,
not statistical equivalence margins or certified
floating-point error bounds.

Require exact agreement of:

- Configuration and prediction identifiers.
- Method and target identifiers.
- Warning labels.
- Sample and replicate counts.
- Required applicability and acceptance decisions.

Match records by explicit identifiers rather than
assuming identical CSV row order.

Reject duplicate, missing, or unexpected keys.

Reject nonfinite values in required finite fields.

Where an original analysis explicitly permits
undefined quantities, require matching missingness
and report the affected record counts.

For derived geometry and convergence quantities
without a separately specified numerical comparison
tolerance, report discrepancies descriptively and
apply the original scientific acceptance criteria.

Do not require byte-identical regenerated CSVs.

## 7. Principal scientific findings

The following findings must remain supported:

1. Positive entropy-minus-Fisher-norm AUC contrast
   for prospective divergence-error warnings.

2. Negative entropy-minus-Fisher-norm AUC contrast
   for prospective trajectory-error warnings.

3. Both corresponding prospective bootstrap
   intervals exclude zero in their original directions.

4. The ecological primary comparison remains
   inconclusive regarding superiority, with its
   corresponding intervals including zero.

5. The original geometry validation satisfies
   its specified numerical acceptance criteria.

6. Independent numerical reconstruction satisfies
   its original error, convergence, and label criteria.

7. Elementary remainder verification satisfies
   its original adjusted acceptance criteria,
   with strict acceptance reported separately.

These findings do not establish universal diagnostic
superiority or statistical equivalence.

## 8. Failure handling

Do not change sample sizes, seeds, thresholds,
scientific algorithms, or numerical tolerances
in response to observed Linux discrepancies.

Preserve unsuccessful execution logs and any
partial numerical evidence.

Distinguish:

- Infrastructure or dependency failures.
- Structural evidence failures.
- Numerical comparison failures.
- Scientific acceptance failures.

A failed or incomplete stage must not be reported
as a successful reproduction.

Any implementation correction must be documented
and committed before a subsequent execution.

Do not silently discard failed runs.

## 9. Evidence and reporting

Retain:

- Exact source commit and workflow run identifier.
- Resolved execution environment.
- Per-stage execution logs and exit status.
- Regenerated numerical evidence.
- Comparison summaries and failure records.
- Maximum absolute discrepancies.
- Maximum normalized tolerance ratios.
- Counts of evaluated and failed comparisons.
- Scientific acceptance decisions.
- Before-and-after archive verification.

Upload evidence through GitHub Actions artifacts,
including diagnostic evidence from unsuccessful runs.

Preserve compact permanent summaries and checksum
manifests in the repository after evaluation.

Avoid adding duplicate large regenerated datasets
to Git history unless scientifically necessary.

## 10. Overall acceptance

Full cross-platform reproduction requires:

- Successful archive preservation.
- Passing regression tests and numerical audits.
- Completion of all specified regeneration stages.
- Satisfaction of all required numerical comparisons.
- Preservation of the principal scientific findings.
- Explicit reporting of strict elementary acceptance.

Report any partial reproduction or numerical
disagreement transparently.

Successful execution demonstrates reproducibility
within the tested software and hardware environments,
not universal platform independence.

## 11. Scope restrictions

No new parameter sampling design, warning target,
scientific hypothesis, model family, or classifier
optimization is introduced.

The existing scientific implementation remains
the reference implementation.

The investigation is restricted to computational
reproduction and verification.
