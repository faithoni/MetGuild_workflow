# Release notes

## 0.1.1 — Symbolic-link provenance fix

- Preserve user-readable matrix and taxonomy filenames in the
  SQLite provenance database and HTML workflow report.
- Fix Galaxy compatibility when inputs are provided through symbolic links.
- Keep clustering, statistical analysis, and network construction unchanged.


## 0.1.0 — stable release
Prepared 2026-11-19.

- Promotes rc.2; analysis algorithms, statistical defaults, and output formats are unchanged.
- Relative input, taxonomy, and output paths now resolve from the invocation directory; default output folders are created there. Bundled scripts remain relative to the launcher.

## 0.1.0-rc.2
Prepared 2026-11-16.

- Restored hierarchical candidate-k links and filter-driven details-panel updates.
- Corrected HTML text encoding.

## 0.1.0-rc.1
Prepared 2026-11-13.

- Introduced the complete binary/proportional workflow, optional taxonomy, network exports, SQLite/SQL provenance, HTML map, and bundled examples.
- Included pandas 3 compatibility and identifier-preservation fixes.

See [README](README.md) for usage and [release checklist](RELEASE_CHECKLIST.md) for validation status. Keep complete run directories when sharing HTML reports.
