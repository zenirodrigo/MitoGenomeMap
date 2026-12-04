# Changelog

## 4.1.0 — 2026-12-03

- Added explicit GetOrganelle FASTA/output-directory input with ambiguity checks.
- Added external GFF3 annotation support for simple mitochondrial features, with sequence-ID, coordinate and strand checks.
- Preserved GenBank and TSV workflows and v4 plotting geometry.
- Added GetOrganelle documentation and synthetic integration tests; no gene prediction is performed.

## 4.0.0 — 2026-11-27

- Redesigned circular map with thick, curved, strand-directed gene arrows and radial color-coded labels.
- Added filled GC composition tracks, internal coordinate scale and compact legend.
- Preserved GenBank and FASTA + TSV interfaces, coordinates, and output formats.

## 3.0.0 — initial repository release candidate

- Generalized the version 3 visualization script for arbitrary input filenames and species.
- Added direct annotated GenBank input, optional FASTA verification and FASTA/TSV support.
- Added curved label leaders, configurable output location and PNG resolution.
- Added a synthetic example, documentation, citation metadata and smoke tests.
- No gene annotation or assembly changes are performed.
