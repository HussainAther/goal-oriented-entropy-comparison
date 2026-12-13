# Independent Elementary Remainder Verification: Results

## 1. Execution provenance

- Execution date: 2026-12-13.
- Verification protocol commit: ddecb47.
- Implementation commit: aa961d3.
- Prior independent numerical reconstruction: 7ffe10d.
- Protocol: elementary_remainder_verification.md.
- Primary arithmetic precision: 50 decimal digits.
- Diagnostic arithmetic precision: 80 decimal digits.
- Arithmetic absolute tolerance: 1e-40.
- Arithmetic relative tolerance: 1e-35.
- Python: 3.11.18.
- NumPy: 2.1.3.
- pandas: 2.2.3.
- Platform: macOS 27.2.1, arm64.
- Reported experiment runtime: 16.827600083 seconds.
- Runner exit code: 0.

The protocol and implementation were committed before
the full verification experiment was executed.

## 2. Verification scope

This retrospective investigation independently evaluates
the elementary remainder inequalities using trajectories
retained from the Radau and finite-difference numerical
reconstruction.

No additional ODE integrations, parameter sampling,
classifier fitting, warning-threshold changes, or
configuration exclusions were performed.

| Ensemble | Configurations | Positive-time records | Potential comparisons |
|---|---:|---:|---:|
| Discovery | 192 | 7680 | 23040 |
| Original confirmation | 144 | 5760 | 17280 |
| Prospective confirmation | 1000 | 40000 | 120000 |
| Total | 1336 | 53440 | 160320 |

The complete trajectory inventory contained 54776 records,
including initial-time records used for structural checks.

## 3. Structural validation

All structural evidence checks passed.

- Configuration inventory: 1336.
- Complete trajectory inventory: 54776.
- Positive-time inventory: 53440.
- Maximum initial-reference discrepancy: 0.
- Maximum archived-correction discrepancy: 0.
- Unexpected execution failures: 0.

The zero structural discrepancies refer to the implemented
floating-point consistency checks on the archived values.

## 4. Elementary inequality results

| Bound | Potential | Applicable | Strict violations | Adjusted violations |
|---|---:|---:|---:|---:|
| S | 53440 | 53440 | 0 | 0 |
| C | 53440 | 53440 | 0 | 0 |
| D | 53440 | 53440 | 0 | 0 |
| Total | 160320 | 160320 | 0 | 0 |

All evaluated inequalities passed the strict numerical
criterion at the primary 50-digit arithmetic precision.

There were no nonapplicable comparisons, zero bounds,
or undefined remainder-to-bound ratios.

No 80-digit diagnostic repetitions were required because
no strict numerical violations were detected.

## 5. Remainder-to-bound ratios

| Bound | Median | 95th percentile | Maximum |
|---|---:|---:|---:|
| S | 0.777203325505 | 0.871643918168 | 0.956752578178 |
| C | 0.626977346361 | 0.965397112950 | 0.999512170305 |
| D | 0.697428093687 | 0.842223426047 | 0.958858896756 |

The maximum curvature remainder ratio approached unity,
indicating that the curvature bound can be nearly attained
within the evaluated ensemble.

### Maximum-ratio configurations

| Bound | Ensemble | Case | Time |
|---|---|---:|---:|
| S | Prospective confirmation | 583 | 2.75 |
| C | Prospective confirmation | 195 | 5.00 |
| D | Prospective confirmation | 583 | 5.00 |

### Maximum signed excess

Signed excess is the absolute remainder minus its bound.

| Bound | Maximum signed excess |
|---|---:|
| S | -6.485575203810471e-10 |
| C | -6.626015163170593e-17 |
| D | -2.239694191493273e-7 |

All maximum signed excesses were negative.

## 6. Exported evidence

The following evidence files were generated:

| File suffix | Data records |
|---|---:|
| pointwise.csv | 53440 |
| cases.csv | 4008 |
| summary.csv | 12 |
| failures.csv | 0 |
| environment.json | One document |

All files use the prefix elementary_verification_ and
are stored in code/compartment/.

The SHA-256 manifest is
elementary_remainder_SHA256SUMS.txt.

All 24 previously protected evidence files passed
checksum verification before and after the experiment.

All five newly generated evidence files passed their
new checksum manifest.

## 7. Post-export consistency check

The exported evidence was reopened and checked for:

- Exact pointwise configuration and time inventory.
- Expected configuration and summary record counts.
- Finite numerical errors, bounds, ratios, and excesses.
- Applicability of all 160320 comparisons.
- Strict and adjusted numerical acceptance.
- Positive bounds and ratios between zero and one.
- Nonpositive signed excesses.
- Agreement between exported pointwise maxima and
  pooled summary maxima.
- Absence of unexpected execution failures.

All these checks passed.

This consistency check did not independently recompute
the mathematical remainder formulas from trajectories.

## 8. Scientific interpretation and limitations

The experiment provides complementary numerical evidence
for the elementary remainder inequalities used in the
local information-geometric analysis.

The absence of strict violations at 50-digit precision
strengthens confidence in their numerical implementation
over the tested configurations.

The earlier double-precision geometry investigation
reported a maximum curvature ratio near 1.000142, within
its specified numerical tolerance. The present experiment
found a maximum curvature ratio near 0.999512.

Because the present investigation uses independently
reconstructed trajectories, it is not an exact replay of
the earlier geometry calculation and does not establish
the cause of the earlier numerical excess.

The results are finite-ensemble numerical verification,
not a substitute for the analytical proofs, certified
interval-arithmetic bounds, independent external
replication, or evidence of universal finite-amplitude
diagnostic performance.

## 9. Final verdict

PASS.

All 160320 applicable elementary inequalities passed
the strict primary-precision numerical criterion.
All prespecified numerical acceptance requirements
were satisfied.
