# Relative Entropy, Fisher Geometry, and Target-Dependent Error Warnings in Nonlinear Dynamical Systems

Research and reproducibility repository for a manuscript prepared for
initial submission to Computo.

**Author:** Syed Hussain Ather

**ORCID:** [0000-0002-2691-5589](https://orcid.org/0000-0002-2691-5589)

**Affiliations:** Janus Sphere Innovations Inc.; Georgia Institute of
Technology, Online Master of Science in Analytics.

## Research overview

This study investigates how the predictive performance of approximation-error
warnings depends on the target quantity, even when competing diagnostics
use the same perturbation information.

The mathematical analysis develops an exact Bregman decomposition,
local Fisher-geometric agreement bounds, and counterexamples to
universal diagnostic ordering.

The computational analysis combines posterior-fitted ecological dynamics
with an independently generated synthetic nonlinear compartment model.

## Principal scientific findings

### Ecological benchmark

Across 144 posterior-draw confirmation configurations:

| Diagnostic | ROC AUC |
|---|---:|
| Exact entropy correction | 0.977709 |
| Fisher norm | 0.976934 |
| Component-scaled state norm | 0.896492 |

The entropy and Fisher-norm diagnostics achieve similar discrimination.
Crossed-factor bootstrap resampling more than doubles the uncertainty
interval width for their AUC difference relative to unstratified vessel
resampling.

These results establish neither superiority nor statistical equivalence.

### Prospective synthetic confirmation

A protocol committed before execution specifies a fresh confirmation
ensemble of 1,000 synthetic configurations.

| Warning target | Entropy AUC | Fisher-norm AUC |
|---|---:|---:|
| Divergence approximation error | 0.999572 | 0.749908 |
| State-trajectory approximation error | 0.810527 | 0.966595 |

Paired bootstrap intervals support the prespecified reversal in
diagnostic ordering.

The experiment supports target-dependent diagnostic evaluation within
the investigated generating distribution, not universal superiority.

## Numerical verification and reproducibility

The completed verification program includes:

- 398 previously passing regression tests.
- 43 checksum-protected evidence files across seven manifests.
- 5,000 paired prospective bootstrap replicates.
- 20,000 ecological bootstrap robustness replicates.
- Independent numerical reconstruction of 1,336 synthetic configurations.
- 16,032 alternative-solver ODE integrations.
- 160,320 high-precision elementary remainder comparisons.
- Eight scientific regeneration stages reproduced on Linux.
- 407,577 reported cross-platform scalar comparisons.

The independent numerical reconstruction uses finite differences,
Richardson extrapolation, and an alternative ODE solver.

The high-precision remainder verification evaluates the elementary
bounds at archived numerical states. It does not constitute certified
continuous-time error estimation.

Cross-platform reproduction was conducted on macOS arm64 and Linux
x86_64 using matched scientific package versions. It is author-managed
reproduction, not independent third-party replication.

## Repository organization

| Location | Purpose |
|---|---|
| main.qmd | Executable Computo manuscript |
| _quarto.yml | Article metadata and rendering configuration |
| references.bib | Bibliography |
| code/ | Scientific experiments and numerical verification |
| data/ | Archived research data |
| tests/ | Statistical and numerical regression tests |
| protocols/ | Experimental protocols and verification reports |
| cross_platform/ | Isolated cross-platform reproduction infrastructure |
| literature/ | Literature and citation audits |
| figures/ | Research figures |
| reports/ | Supporting research reports |
| manuscript/ | Earlier manuscript artifacts |
| LICENSES/ | Scoped software licensing |

Earlier manuscript artifacts are historical materials. The current
submission source is main.qmd.

## Environment setup

Install Conda or a compatible environment manager and Quarto.

From the repository root:

```bash
conda env create -f environment.yml
conda activate entropy-comparator
```

The verified scientific environment used Python 3.11.18 and
Quarto 1.11.9. See environment.yml for the dependency specification.

## Read-only verification

Run these checks before regenerating scientific outputs:

```bash
python verify_archive.py
python audit_numerical_results.py
python -m pytest -q
```

The archive verifier checks protected evidence against recorded
SHA-256 manifests. The numerical audit independently reconstructs
selected reported metrics, summaries, labels, and acceptance decisions.

These checks do not replace full scientific regeneration.

## Scientific regeneration

Use a disposable clone or isolated working directory when regenerating
scientific outputs. Preserve the original archived evidence as an
immutable comparison reference.

### Ecological benchmark

```bash
python reproduce_ecology.py
```

The isolated ecological reproduction regenerates the downstream
analysis and compares predictions with the archived reference.

### Synthetic benchmark and numerical verification

The corresponding experiment drivers are located under
code/compartment/. Their protocols specify execution order,
random seeds, acceptance tolerances, inputs, and outputs.

### Cross-platform reproduction

The cross-platform workflow and controller execute the scientific
regeneration stages in isolation and compare the resulting evidence
against the archived reference.

See the [cross-platform protocol](protocols/cross_platform_reproducibility.md)
and [results](protocols/cross_platform_reproducibility_results.md).

The compact cross-platform evidence is retained under
protocols/cross_platform_evidence/.

## Manuscript rendering

The repository uses the Computo Quarto format.

```bash
quarto render main.qmd --to computo-html --execute
quarto render main.qmd --to computo-pdf --execute
```

The official Computo publishing workflow is retained alongside
additional scientific verification workflows.

[GitHub Pages manuscript](https://hussainather.github.io/goal-oriented-entropy-comparison/)

The final submission-version deployment must be verified before
initial submission.

## Data provenance and limitations

The ecological analysis uses archived inputs derived from the
posterior objects of Wojcik et al. (2025).

[Original Dryad dataset](https://doi.org/10.5061/dryad.51c59zwj5)

The original R/Stan posterior fitting and posterior-export procedure
are not regenerated by this downstream Python repository.

The ecological confirmation configurations are not independent
biological validation. Synthetic confirmation concerns the specified
model and generating distribution.

The study does not establish certified error estimation,
universal diagnostic superiority, or computational acceleration.

See [DATA_PROVENANCE_AND_LICENSE.md](DATA_PROVENANCE_AND_LICENSE.md).

## Licensing

Original research software is licensed under MIT, subject to the
scope and ownership qualifications documented in
[LICENSE.md](LICENSE.md).

Original manuscript text and original article figures are licensed
under CC BY 4.0. Third-party materials retain their applicable terms.

## Research declarations

This research received no external funding.

The author declares no known competing interests.

AI assistance was used in numerical code development, drafting,
editing, and reproducibility audits. The author takes responsibility
for verifying the scientific content and final claims.

## Submission status

Scientific development and manuscript integration are complete.
Final publication compliance and submission-version deployment
verification remain in progress.

See [RELEASE_GATE.md](RELEASE_GATE.md) for the remaining release checks.
