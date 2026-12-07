# Original synthetic warning-label verification results

## Status

All prespecified archival consistency checks passed.

## Provenance

Protocol commit: b5ae674
Protocol count correction: 6a2141f
Implementation commit: a18528c

The protocol and implementation were committed
before execution of the verification audit.

## Configuration-level verification

- Original discovery configurations: 192
- Original confirmation configurations: 144
- Matched configurations: 336
- Shared numerical fields: 16
- Maximum shared numerical discrepancy: 0
- Reconstructed divergence labels: 336
- Reconstructed trajectory labels: 336
- Label disagreements: 0

All shared numerical fields agreed exactly at
the parsed floating-point level.

## Warning class counts

| Target | Split | Negative | Positive |
|---|---|---:|---:|
| Divergence | Discovery | 68 | 124 |
| Divergence | Confirmation | 53 | 91 |
| Trajectory | Discovery | 80 | 112 |
| Trajectory | Confirmation | 58 | 86 |

All counts agreed with the corrected protocol.

## Prediction-label verification

- Divergence prediction records: 720
- Trajectory prediction records: 720
- Total prediction records: 1440
- Prediction-label disagreements: 0

All five diagnostic methods contained the complete
original confirmation configuration set.

All archived probabilities were finite and within
the closed unit interval.

The prospective discovery class counts agreed
with the independently reconstructed original
discovery labels.

## Minimum threshold margins

| Target | Split | Case ID | Error | Margin |
|---|---|---:|---:|---:|
| Divergence | Discovery | 38 | 9.937117536796e-03 | 6.288246320390e-05 |
| Divergence | Confirmation | 33 | 1.017001210351e-02 | 1.700121035103e-04 |
| Trajectory | Discovery | 165 | 1.001557490357e-03 | 1.557490357300e-06 |
| Trajectory | Confirmation | 117 | 9.982131553263e-04 | 1.786844673700e-06 |

The smallest observed trajectory threshold margin
was approximately 1.55749e-06.

These margins describe the archived original
configurations. They do not establish numerical
integration error bounds.

## Regression testing

Targeted audit tests: 24 passed in 0.65 seconds.

Full regression suite: 146 passed in 36.50 seconds.

All 12 previously registered evidence hashes
passed before and after execution.

## Interpretation

The audit establishes archival and arithmetic
consistency of the original synthetic warning
labels, configuration parameters, shared numerical
records and confirmation prediction labels.

The previously reported discovery trajectory-label
verification limitation is resolved at the level
of archived error-to-label reconstruction.

## Remaining limitations

The archived errors were not independently
reconstructed from ODE solutions.

Historical prospective training labels were not
separately archived at configuration level.

Classifier fitting was not independently repeated.

This retrospective verification does not change
the exploratory status of the original trajectory
warning threshold.

Independent numerical integration and sensitivity
reconstruction remain subsequent verification tasks.

## Reproduction

From the repository root:

    python audit_original_labels.py

    python -m pytest tests/test_original_label_audit.py -q

    python -m pytest tests/ -q


## Archive registration and automated verification

The original label audit is integrated into
audit_numerical_results.py and is therefore
included in the existing automated verification
workflows.

The original-label SHA-256 manifest registers
five input files, four of which were not
previously registered.

The combined manifests cover 16 unique
experimental evidence files.

These checksums establish an integrity baseline
at the time of registration. They do not
independently establish historical provenance.
