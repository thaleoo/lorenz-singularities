# F007R release-candidate audit (2026-12-17)

- Original package: all 150 manifest entries and 44 upstream entries matched. Upstream is byte-preserved.
- The original archive DOI 10.5281/zenodo.25265937 is author-reported; the GitHub README identifies 10.5281/zenodo.25265936 as the concept DOI. The Zenodo bytes were not retrieved (HTTP 429 on the prior run); no new DOI is assigned.
- Recomputed catalogue summary and Table S1 (both CSV and LaTeX) match exactly. Regenerated figures reproduce the printed statistics; rendering can differ with Matplotlib. All three original figure PDFs render pixel-identically to the F006 manuscript figure sources at 144 dpi.
- The archived GroupKFold partition was not stable across environments (766 row fold labels changed, not just a permutation). F007R fixes the archived row-to-fold mapping, checks identity and group separation, and recomputes all 112 models. With fixed folds all ranks match; maximum relative RMSE difference 0.0003081372 (0.030814%); maximum absolute RMSE difference 8.1825e-12. No manuscript table replacement needed. See `reproduction/f007_replay/cv_comparison.json`.
- The exact low-order SymPy recurrence check was rerun and its JSON is byte-identical. The archived decimal AABB audit was rerun; a reused variable in its output-only norm reporting was corrected (the actual contraction check used the correct radius). The corrected saved upper bounds are approximately 8.8762e-32 and 2.0006e-31.
- F007R replay verifies manifests and frozen folds, records archived versus replayed metrics, checks saved enclosures after full replay and keeps the negative control. Two overlay log/summary path strings were anonymized; no numeric content changed. No upstream source modified.
- Arb unavailable in this audit environment; interval certificates are the prior executed F004/F006 evidence. Full replay of the final package is still requested. The Rust survey was not rerun from scratch. The revised replay code has been tested in catalogue-only mode, not in the full interval mode here.
- Both authors must approve the new material and redistribution licence (upstream MIT is preserved); the candidate root citation has no DOI. Author approval and actual deposit are not implied by this audit.

## Final replay and version 2.0 update (2026-12-17)

The earlier request for a complete replay was fulfilled on the author's Mac: four interval configurations, the negative control, saved-enclosure audit and catalogue all passed. All 112 model metrics and ranks matched. Machine-readable results are in `reproduction/final_replay/`. The release changes are limited to metadata, documentation, addition of replay reports and the regenerated manifest; no executable source or scientific data were changed. This release is not yet deposited.
