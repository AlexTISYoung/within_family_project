# Manuscript release packaging

Run `python scripts/release/build_release.py --check` to classify and audit the current release files. Run the same command without `--check` to build the deterministic archive and its SHA256 checksum under ignored `dist/`. The archive includes `_release/manifest.json`, a per-file `SHA256SUMS`, and an audit report. It captures the current curated files, including uncommitted changes.

The builder includes only the source, configuration, documentation, tests and manuscript-result classes defined in its policy. Unknown paths or file types fail the build. Working inputs, GWAS summary-statistic files, processed directories, third-party checkouts, caches, nested archives and Git metadata are excluded or rejected. Every staged file, including Office metadata and generated release records, is audited before packaging.

The TSV inputs and JSON validation receipt in `results/manuscript/cohort_aggregates/` are classified as manuscript results under these existing rules. They contain only the submitted cohort aggregates for Supplementary Tables 1–2 and Figure 7; no variant-level or participant records are included. Their guide and verification tests are packaged as documentation and validation source.

Verify the locally available SNIPar checkout with `python scripts/release/bootstrap_snipar.py`. This default command checks the exact dependency commit and a clean working tree without accessing the network. To obtain and install the pinned checkout explicitly, use `python scripts/release/bootstrap_snipar.py --install --python /path/to/environment/python` after installing the build dependencies described in `environments/README.md`. Install mode clones only when the checkout is missing and uses `pip --no-deps --no-build-isolation`; it never resets or overwrites an existing dirty or mismatched checkout.

The release archive contains no Git history. Building it leaves all existing branches, commits and remotes unchanged. Any old repository history remains separate from this audited archive and may contain files excluded from the release.
