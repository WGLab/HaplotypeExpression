# Release verification

Checked on 2026-11-27 in the standalone checkout:

- Python syntax: 131 source files parsed successfully.
- R syntax: 11 scripts parsed successfully.
- Unit/synthetic tests: 80 discovered, 78 passed, 2 skipped. The skips are an optional legacy parity reference and the external native gene-assignment integration (SCOTCH_ROOT not set).
- CLI smoke checks: sequence preparation, all four prediction wrappers, the four held-out linear scripts and three sequence-arm builders returned help successfully.

GPU inference and the full biological figure workflow were not rerun for this code release. Their inputs and checkpoints are not part of the repository.
