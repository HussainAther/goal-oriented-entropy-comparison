# Cross-platform scientific reproducibility results

## 1. Executive summary

The prespecified cross-platform reproducibility protocol
was successfully executed on an Ubuntu 24.04 x86-64
GitHub Actions runner, reproducing scientific results
originally generated on macOS ARM64.

All eight scientific regeneration stages passed.
The central numerical audit and regression suite passed.
No scientific stages were skipped.

The reference repository remained unchanged, and all
29 protected archive files passed checksum verification
before and after execution.

## 2. Execution provenance

- Execution date: 2026-12-13.
- GitHub Actions run: 49140457450.
- Execution attempt: 1.
- Workflow source commit: 308990c.
- Infrastructure checkpoint: 17fece0.
- Execution safeguards checkpoint: b216120.
- Prespecified protocol checkpoint: 8f1b1cb.
- Controller runtime: 1256.919216 seconds.
- Linux regression tests passed: 398.
- Numerical execution: single-thread settings.

Workflow run:

https://github.com/HussainAther/goal-oriented-entropy-comparison/actions/runs/49140457450

The protocol was committed before Linux execution.
It was not registered through an independent
preregistration service.

## 3. Software environment

| Component | macOS reference | Linux reproduction |
|---|---|---|
| Architecture | ARM64 | x86-64 |
| Python | 3.11.18 | 3.11.18 |
| NumPy | 2.1.3 | 2.1.3 |
| SciPy | 1.15.1 | 1.15.1 |
| pandas | 2.2.3 | 2.2.3 |
| scikit-learn | 1.6.1 | 1.6.1 |
| Matplotlib | 3.10.0 | 3.10.0 |
| pytest | 9.2.0 | 9.2.0 |

Detailed package and execution metadata are retained in
cross_platform_evidence/environment.json.

Matching package versions do not imply identical
binary builds or floating-point execution.

## 4. Scientific regeneration

| Stage | Verdict |
|---|---|
| ecology | PASS |
| synthetic_original | PASS |
| synthetic_trajectory | PASS |
| synthetic_prospective | PASS |
| ecological_bootstrap | PASS |
| geometry | PASS |
| independent_numerical | PASS |
| elementary | PASS |

## 5. Numerical agreement

| Stage | Reported scalar comparisons | Failures |
|---|---:|---:|
| Ecology | 17030 | 0 |
| Original synthetic benchmark | 12826 | 0 |
| Trajectory sensitivity | 16498 | 0 |
| Prospective confirmation | 62055 | 0 |
| Ecological bootstrap | 240384 | 0 |
| Independent numerical levels | 58784 | 0 |
| Total | 407577 | 0 |

The table counts exact and tolerance-based comparisons
reported by the main table-comparison inventories.
It is not an exhaustive count of every validation
operation performed by the controller.

The maximum absolute discrepancy among 1008 ecological
predicted probabilities was 2.829331491316367e-10.

The ecological bootstrap comparisons reproduced the
compared numeric fields without numerical discrepancy.

These results establish agreement under the specified
acceptance criteria, not byte-identical reproduction.

## 6. Prospective target-dependent ranking reversal

The prospective synthetic confirmation reproduced
the prespecified ranking reversal.

| Comparison | Estimate | 95% interval |
|---|---:|---|
| Divergence AUC difference | 0.249664 | [0.218876, 0.281867] |
| Trajectory AUC difference | -0.156068 | [-0.183496, -0.129397] |
| Reversal contrast | 0.405732 | [0.354269, 0.459020] |

Differences are entropy minus Fisher norm.
Values are reported to six decimal places.

All 5000 prospective bootstrap replicates were valid.

The result supports target-dependent diagnostic ranking
within the specified synthetic generating distribution.
It does not establish universal diagnostic superiority.

## 7. Ecological dependence robustness

All four ecological bootstrap schemes were reproduced.

The 20000 robustness bootstrap replicates retained
the original scientific interpretation: all eight
primary entropy-minus-Fisher-norm intervals included zero.

This does not establish statistical equivalence.

The robustness analysis remains conditional on the
archived predictions and fitted calibrators.

## 8. Geometry verification

The geometry stage reproduced the original acceptance
verdict for 1000 configurations and 40000 positive-time
records.

The 8000 reconstruction quantities were verified.

The maximum reconstruction discrepancy was approximately
1.621e-13.

The double-precision geometry checks use the original
numerical acceptance tolerance. They must not be
interpreted as strict floating-point inequality tests.

## 9. Independent numerical reconstruction

- Configurations completed: 1336.
- Instrumented solver calls attempted: 16032.
- Successful solver calls: 16032.
- Recorded numerical failures: 0.
- Independent numerical acceptance decisions: 24048.
- Cross-platform level comparisons: 58784.

The Radau-based finite-difference reconstruction
provides an alternative numerical verification method.

It does not constitute a certified numerical error bound
or independent external scientific replication.

## 10. High-precision elementary remainder verification

All 160320 elementary remainder comparisons reproduced
the strict acceptance finding.

- Strict violations: 0.
- Tolerance-adjusted violations: 0.

Maximum observed error-to-bound ratios:

| Remainder | Linux maximum ratio |
|---|---:|
| S | 0.9567525771810046 |
| C | 0.9995121703116258 |
| D | 0.9588588967565018 |

These are numerical evaluations on the verified
trajectories, not substitutes for the mathematical proofs.

## 11. Evidence preservation

The downloaded artifact contained 91 manifest-listed
evidence files. Every checksum passed verification,
with complete coverage of the evidence directories.

The complete artifact contained 94 original files,
including its top-level metadata.

All 94 files were copied to a separate local evidence
archive and verified against their source hashes.

The preservation manifest SHA-256 is:

2d4481b9e101114d4515f98feecc57054acaa1d16892b799112a0f3aa33ffc74

A compact collection of 14 evidence files, totaling
206747 bytes, is retained in cross_platform_evidence/.

Its checksums are recorded in cross_platform_SHA256SUMS.txt.

The complete regenerated data are retained separately
rather than duplicated in the Git repository.

The local evidence archive is not an independent
off-site backup.

## 12. Workflow warnings

Six workflow annotations were recorded:

- Node.js 20 action runtime deprecation.
- Two auto-activate-base deprecation warnings.
- Two libmamba package-script security warnings.
- One implicit defaults-channel warning.

These annotations did not report numerical or scientific
failures. They remain relevant to future dependency and
workflow maintenance.

## 13. Scope and limitations

This execution establishes cross-platform computational
reproducibility under the prespecified comparison and
acceptance criteria.

It does not establish:

- Byte-identical regeneration.
- Independent external scientific replication.
- Generalization beyond the benchmark distributions.
- Certified numerical error bounds.
- Statistical equivalence between diagnostics.
- Identical behavior on all possible software environments.

The scientific configurations, warning thresholds,
random seeds, and acceptance criteria were not changed
in response to the Linux results.

## 14. Final verdict

PASS.

All planned cross-platform regeneration stages and
acceptance checks completed successfully.

No additional scientific experiment is required to
close the cross-platform reproducibility work package.
