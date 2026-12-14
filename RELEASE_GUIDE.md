# Release procedure

## Local checks

From the repository root, verify the manifest and run the test suite using the installed package:

```sh
python workflows/verify_package.py
python -m unittest discover -s tests -v
python -m tumourimmune data/example.csv --radii 1 5 10 --unit px --permutations 99 --out local_results/example.csv
```

The example produces six image–radius records from two images. See [REPRODUCIBILITY.md](REPRODUCIBILITY.md) for the cohort workflows.

## Version control

The SHA-256 manifest (`provenance/release_sha256.txt`) enumerates the distributed files. Before tagging a release, stage the manifest and its listed files and check the Git index:

```sh
python workflows/verify_package.py --staged
```

Source datasets, local analysis outputs and virtual environments are excluded from version control.

## Atlas deployment

The `docs/` directory contains the static site. GitHub Pages can serve this directory from the main branch; no external assets or backend are required. The continuous integration workflow is defined in `.github/workflows/ci.yml`.
