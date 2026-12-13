# Independent post-export numerical audit results

Date: 2026-12-12

## Verdict

PASS.

The complete independent post-export numerical audit
passed without detected numerical or structural failures.

## Provenance

- Experimental protocol: f39ede7
- Independent Radau implementation: 4c1d5d8
- Archived numerical evidence: 2487fad
- Post-export audit implementation:
  eab5757dbb191df5f57b14731a79c938d5e013fa

The audit implementation was committed and pushed
before execution of the complete trajectory audit.

## Regression and integrity checks

- Combined regression tests: 242 passed.
- New post-export regression tests: 45 passed.
- Combined regression runtime: 41.66 seconds.
- Protected evidence files: 24.
- Archive integrity before and after audit: PASS.
- Tracked repository integrity after audit: PASS.
- Full post-export audit runtime: 18.515 seconds.

## Verification inventory

| Verification | Count |
|---|---:|
| Synthetic configurations | 1336 |
| Finest-level trajectory records | 54776 |
| Independently reconstructed quantities | 10688 |
| Independently reconstructed warning labels | 2672 |
| Archive acceptance comparisons | 10688 |
| Richardson convergence comparisons | 10688 |
| Total acceptance decisions | 24048 |
| Richardson-level records | 5344 |
| Initial residual records | 6680 |
| Acceptance summary records | 72 |
| Convergence summary records | 144 |
| Recorded numerical failures | 0 |

All listed verification checks passed.

## Independent arithmetic reconstruction

Weighted I-divergence was independently evaluated
using Python Decimal arithmetic with 50-digit
precision. The exact entropy correction was
evaluated by subtracting independently computed
divergences rather than using the original
linear-plus-curvature implementation.

The audit did not import the original benchmark
or the independent Radau reconstruction module.

The maximum absolute discrepancies relative to
the exported Radau diagnostics were:

| Quantity | Maximum absolute discrepancy |
|---|---:|
| D_error1 | 1.637578961322e-15 |
| D_error2 | 2.594143433052e-15 |
| state_error1 | 0 |
| entropy_exact | 7.585078398709e-16 |
| goal_linear | 4.163336342344e-17 |
| fisher_norm | 0 |
| fisher_alignment | 0 |
| state_norm | 0 |

The post-export arithmetic comparison used
absolute tolerance 1e-10 and relative tolerance
1e-8, separately from the original experimental
acceptance criteria.

No experimental acceptance tolerances were changed.

## Warning-label stability

All 2672 reconstructed warning labels agreed
with their archived counterparts.

The nearest reconstructed divergence-warning
threshold occurred in prospective confirmation
case 675, with absolute margin:

3.512219194975e-07

The nearest reconstructed trajectory-warning
threshold occurred in prospective confirmation
case 748, with absolute margin:

4.399737737683e-07

## Initial-condition residuals

Maximum recorded raw first-variation residual:

4.307665335546e-14

Maximum recorded raw second-coefficient residual:

4.439655771056e-12

The residual inventory and finite-difference
displacements passed the consistency checks.

## Interpretation

The results establish numerical and arithmetic
consistency of the archived synthetic benchmark
diagnostics under the implemented checks.

They complement the independent Radau and
finite-difference reconstruction experiment.

The post-export audit is not a second ODE
integration experiment. Its near-machine-precision
agreement concerns arithmetic reconstruction from
the exported finest-level trajectories, not
agreement between independent ODE solvers.

## Limitations

- The audit does not establish independent
  scientific replication.
- Decimal arithmetic cannot recover precision
  lost during integration or trajectory export.
- Earlier Richardson trajectories were not
  retained in full. Their trajectory-level
  changes were checked through archived summaries.
- Raw shifted trajectories were not retained in
  full, preventing independent reconstruction of
  the recorded initial-condition residuals.
- No classifiers were refitted.
- No new experimental configurations were sampled.
- No certified numerical error bounds are claimed.
- No cross-platform numerical reproduction is
  established by this audit.

## Preserved execution evidence

The successful execution output is archived in:

protocols/independent_post_export_audit.log

The original experimental evidence remains
unchanged and protected by the central archive
verification infrastructure.
