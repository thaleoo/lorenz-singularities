# Lorenz complex-time singularities: reproduction package (version 2.0)

Juan J. Osorio-Díaz and Johan Ceballos, Universidad Nacional de Colombia, Sede de La Paz.

This version assembles the original Git commit `724c98dc72b531e099ac853fd335910c32095965` and the additional audit work supporting the manuscript. It is a technically checked **version 2.0 prepared for author approval and repository deposit**, not yet a published release or a new DOI. Original material and licence are preserved under `upstream/`; the audit overlay contains derived scripts, execution logs and results. Confirm redistribution terms for the new material before publication. The DOI declared by the authors for the original archive is `10.5281/zenodo.25265937`; exact correspondence with that archive remains unverified. The original catalogue hash is recorded in `ASSEMBLY.json`.

## Contents

- `upstream/`: byte-verified original tracked files, including Rust source, raw catalogue, figures, licence and original reproduction scripts.
- `reproduction/ab/`: original/hardened/alternate AB certificates and negative control; original manifests.
- `reproduction/aabb/`: the two executed AABB certificate configurations and symbolic-word check. Some inherited docstrings refer to AB; the executable equations, phase, and matching times are AABB as recorded in `seed.json` and the logs.
- `reproduction/catalogue/`: matched grouped-validation results and fold predictions.
- `reproduction/independent/`: exact symbolic and high-precision floating-point cross-checks, which are not interval certificates.
- `SHA256.json`: hashes of all packaged files other than the manifest itself; `UPSTREAM_SHA256.json` covers the original source.

No manuscript, cover letter, login credentials, or new DOI is included. Archived execution logs are retained; local account paths in two overlay files have been replaced with <LOCAL_RUN_ROOT>. The original upstream files are unchanged.

## Replay

Use a new environment (the recorded run used Python 3.12.10 and python-flint 0.9.0). Install `reproduction/requirements-audit.txt` with pip. For the original full survey, follow `upstream/README.md` and `upstream/reproduce.sh` (requires Rust and its pinned dependencies). To replay the four hardened interval configurations, negative control and matched grouped validation, run from the package root:

```sh
python replay.py /path/to/new_replay_directory
```

The script executes in a fresh directory; it does not overwrite archived evidence. The replay verifies the archive hashes first and uses the exact archived fold assignments in `reproduction/catalogue/folds.csv`. It writes `cv_comparison.json` with all 112 archived and replayed metrics. Numerical regression metrics may vary with BLAS/library versions; review the differences rather than demanding identical floating-point bytes. The `--catalogue-only` flag skips interval executions. `python verify_certificates.py` checks the saved decimal enclosures without rerunning Arb. The successful F004 and F006 records are reproducible-execution evidence, not formal verification of the software. The AABB certificate proves existence of a selected singularity, not that it is the nearest singularity. No new interval experiments are implied by assembly alone. F007R also includes a recorded independent cross-platform catalogue replay and regenerated exact symbolic check. See `AUDIT_F007R.md`.

## Version 2.0 release preparation

The complete replay of the F007R release candidate was executed on 17 December 2026: four interval configurations, the negative control, the saved-enclosure audit and the catalogue checks passed. All 112 grouped-validation metrics and numerical ranks matched the archived values in that environment. See `reproduction/final_replay/`. The executable proof and analysis sources, scientific data and archived numerical results are unchanged from the replayed candidate. Only release metadata and documentation were updated and the replay reports added. The SHA-256 manifest was regenerated and verified. The Rust survey was not rerun from scratch. Equivalence with the earlier Zenodo archive remains unverified. Approval of redistribution terms for new material and assignment of the version-specific DOI are pending.
