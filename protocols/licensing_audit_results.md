# Licensing and provenance audit

Audit date: 2026-12-13

Repository baseline: 38bf290

## Scope

This audit concerns materials redistributed in the research
repository. It is a technical documentation review, not an
independent legal opinion or copyright ownership determination.

## Original research materials

- Original research software: MIT, within the inventory
  recorded in LICENSES/CODE_SCOPE.txt.
- Original manuscript text and original article figures:
  CC BY 4.0.
- Third-party materials retain their applicable licenses.

## Upstream ecological materials

Registry metadata was inspected for the following records:

| Record | DOI | Declared license |
|---|---|---|
| Dryad dataset | 10.5061/dryad.51c59zwj5 | CC0 1.0 |
| Related Zenodo software | 10.5281/zenodo.14773023 | MIT |
| Related Zenodo figures | 10.5281/zenodo.14773027 | CC BY 4.0 |

The related Zenodo archive contents were not independently
inspected during this audit. Record-level license metadata
does not establish file-level provenance for every derived
research input.

## Archived posterior inputs

Eight archived posterior CSV files were inspected across
four downstream research stages.

All four monoculture copies share SHA-256:

    5e92a47b182248f81ec4aaaec75e8418b10a517c534cc865484bc43772325ce4

All four polyculture copies share SHA-256:

    df4a25badb587888034268d6a6772d1193e5ced1ca359fa863ebaf9f92c09212

The original R/Stan fitting and R-to-CSV export procedure
were not independently reconstructed. The checksum agreement
establishes downstream input consistency, not independent
verification of the original extraction process.

## Bundled Quarto extensions

The bundled extensions were introduced in commit 415c49d
on 2026-11-18. No subsequent changes were detected through
the audit baseline.

Five version-specific upstream MIT license texts were
retrieved from resolved upstream commits and preserved
without modification.

See LICENSES/third-party/PROVENANCE.json for source URLs,
versions, commit identifiers and SHA-256 checksums.

The preserved license texts are verified by
LICENSES/third-party/SHA256SUMS.txt.

## Upstream file comparison

| Component | Version | Exact matches | Inspected |
|---|---|---:|---:|
| Computo | 1.1.1 | 18 | 18 |
| Pseudocode | 1.2.0 | 3 | 4 |
| Abstract-section | 1.2.0 | 2 | 2 |
| Diagram | 1.2.0 | 1 | 2 |
| List-table | 1.0.0 | 2 | 2 |
| Total | | 26 | 28 |

The comparison used Git blob identifiers against the
corresponding version-specific upstream Git trees.

Two nested Lua files differed from their tagged upstream
sources. Direct source comparison established the following:

- pseudocode.lua: KaTeX 0.16.7 loading and asynchronous
  MathJax initialization compatibility changes.
- diagram.lua: hash-based temporary PDF filename replacing
  os.tmpname(), with comments identifying Windows and
  WebAssembly compatibility concerns.

Neither difference is attributable solely to line endings.
Neither file has changed in this repository since its
introduction. The original authorship and exact historical
origin of the compatibility patches were not independently
established.

The files are retained unchanged, with the corresponding
upstream MIT license notices preserved.

## Citation Style Language file

The bundled computo.csl file matches the official Computo
v1.1.1 upstream Git blob.

Its embedded metadata identifies Andrew Dunning as author
and declares Creative Commons Attribution-ShareAlike 3.0.

License:
https://creativecommons.org/licenses/by-sa/3.0/

The original attribution and license metadata are retained.
The repository's original software MIT grant does not
supersede this separate CSL license.

## External runtime dependencies

The pseudocode compatibility patch references KaTeX 0.16.7
through a CDN. This is an external runtime reference rather
than a separately vendored KaTeX distribution in the
inspected extension directory.

This audit does not independently certify all transitive
dependencies, external services, trademarks or assets.

## Conclusion

The identified version-specific extension license notices
have been preserved, the CSL license has been documented,
and the two nonmatching Lua files have been inspected.

Remaining provenance limitations are disclosed rather
than represented as independently verified.

No scientific results, research software, manuscript
content or bundled extension files were changed by this
licensing documentation exercise.
