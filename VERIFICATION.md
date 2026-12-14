# Computational verification

Reference environment: Linux, Python 3.13.5. Source archive checksums and dependency versions are recorded in `provenance/` and `requirements-verified.txt`.

| Check | Result |
|---|---|
| Source-data reconstruction | Both source archives processed; all 10 result tables generated |
| Numerical table comparison | 10/10 tables matched (absolute and relative tolerance 1e-9) |
| Graph metric comparison | 960/960 image–radius records; maximum absolute O/E difference 1.11e-16 |
| Package installation | Wheel built and installed |
| Unit tests | 12/12 passed |
| CLI example | Two images, six records |
| Figure generation | Six figure sets exported in PDF, SVG and PNG |
| Atlas | 800 tissue–radius combinations evaluated in Chromium; tissue selection, filters, neighbourhood inspection, pan/zoom, theme, scale playback and CSV export tested |
| Offline browser operation | No network requests or JavaScript exceptions during testing |
| Responsive layout | Desktop and 390-pixel mobile viewport evaluated |
| Distribution integrity | SHA-256 manifest and staged Git payload checked |

The source-data workflow and asset generation were executed separately following the final figure-layout adjustments. The numerical tables were compared again without changing the analysis parameters. Windows execution and hosted CI/Pages were not evaluated for this version in the recorded tests.

The test suite is in `tests/`. See [REPRODUCIBILITY.md](REPRODUCIBILITY.md) for execution commands and [METHODS.md](METHODS.md) for analytical assumptions.
