# Direct dependency resolution verification

Date: 2026-12-13

## Scope

The direct dependency specification was pinned to versions
recorded in the previously verified research environment.
Conda 26.7.2 was used for dry-run dependency resolution.

No packages were installed by these validation commands.

## Direct dependencies

| Dependency | Version |
|---|---|
| python | 3.11.18 |
| numpy | 2.1.3 |
| scipy | 1.15.1 |
| pandas | 2.2.3 |
| scikit-learn | 1.6.1 |
| matplotlib | 3.10.0 |
| python-docx | 1.2.0 |
| jupyter | 1.1.1 |
| ipykernel | 7.4.0 |
| pytest | 9.2.0 |
| tabulate | 0.10.0 |
| pip | 26.2.2 |

Quarto version: 1.11.9.

## Resolution results

| Platform | Resolved packages | Exact direct versions |
|---|---:|---:|
| macOS ARM64 | 199 | 12/12 |
| Linux x86-64 | 262 | 12/12 |

The initial Linux resolution from macOS failed because
the Linux glibc virtual package was unavailable.
Resolution succeeded with CONDA_OVERRIDE_GLIBC=2.39,
matching the glibc version recorded during the earlier
Ubuntu 24.04 scientific reproduction.

## Integrity

SHA-256 of the validated environment.yml:

4bccb62316e3c7bb2d8ec7816a6f2bbe79c5625a4e0909e6fccd1c7f34a2a882

## Limitations

Successful dry-run resolution establishes dependency
resolvability under the evaluated platform constraints.
It does not establish successful installation or execution.

Direct dependency pins are not a complete transitive lock.
Future channel metadata and transitive dependency selections
may differ.

Final submission-commit installation and execution checks
remain required.
