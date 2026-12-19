# Supplementary tables: orbit catalogue and Table S1

These files are the supplementary material of the preprint. They were produced
by regenerating the whole survey from scratch at 192 bits (Lorenz system with
sigma = 10, rho = 28, beta = 8/3). The regenerated values agree with
`results/singularities_up_to_10_symbols.csv` to at least 25 significant digits
in T, t0 and D for all 957 singularities.

| File | Contents |
|---|---|
| `orbit_catalog.csv` | the 116 periodic orbits: initial condition on z = 27, period, symbolic word, Newton residual |
| `table_s1.csv` | Table S1: the 957 singularities, with both psi-series fits |
| `counts_by_length.csv` | counts by word length: enumeration, catalogue, Barrio–Dena–Tucker (2015) |
| `bdt_comparison.csv` | orbit-by-orbit comparison with the Barrio–Dena–Tucker database |
| `dedup_log.csv` | candidates dropped as duplicates (none in this run) |
| `summary.json` | residuals and agreement with the original survey file |
| `code/` | the `full` command (patch), run script, assembler and comparison scripts |

## orbit_catalog.csv
- `orbit_id`, `word` (least rotation; one representative per A<->B mirror pair), `length`
- `word_LR`: the same word with A = L, B = R (the notation of Barrio, Dena and Tucker)
- `symmetry`: `self-mirror`, or `mirror` and the mirror word (mirror orbit under (x,y,z) -> (-x,-y,z), same singularity parameters)
- `detected_word`: word read from the converged orbit (upward crossings of z = 27; A if x < 0)
- `bits`, `x0`, `y0`, `z0` = 27, `T`: section point and period (40 digits)
- `newton_residual`: final |F| of Newton's method in (x0, y0, T)
- `n_candidates`, `n_singularities`: radius minima below 0.215 and singularities kept

## table_s1.csv
- `sing_id`, `orbit_id`, `word`, `k` (index within the orbit), `bits`
- `start_time`, `scan_radius`: real starting time and estimated radius of convergence there
- `residue_sign`: +1 if x has residue +2i; -1 if the fit was done on the mirror image (-x,-y,z)
- `Re_t0` … `Im_D`: main fit, at |t - t0| near 1e-5 (convention Im t0 > 0, eta = log(i(t - t0)))
- `x_real`, `y_real`, `z_real`: real point of the orbit at t = Re t0
- `fit1_log10_dist`, `fit1_log10_resid`: distance and relative residual of the main fit
- `fit2_*`: the same fit at distance near 1e-7, with its t0, C, D and residual
- `log10_reldiff_t0`, `_C`, `_D`: relative difference between the two fits

The paper uses Im t0 < 0; there t0, C and D are the complex conjugates of the values in this table.

Summary: largest Newton residual 1.1e-52; largest fit residual 1e-51.8 (1e-5) and 1e-49.8 (1e-7);
the two fits agree to at least 57 digits in t0, 43 in C and 31.7 in D; Im t0 in [0.1427, 0.2195];
Im D in [178.20, 648.22]. Two candidates are merged if their t0 differ by less than e^-10; no pair
came that close (the smallest distance between two singularities of one orbit, modulo the period, is 0.64).

## Counts
Primitive binary words with both symbols, up to rotation: 1, 2, 3, 6, 9, 18, 30, 56, 99 for lengths
2 to 10 (224). Up to rotation and A<->B exchange: 1, 1, 2, 3, 5, 9, 16, 28, 51 (116), the same as the
multiplicity counts of Barrio, Dena and Tucker. Through length six there are 21 words without the
exchange and 12 classes with it (21 = 2·12 − 3, since AB, AABB and AAABBB are self-mirror).

## Comparison with Barrio, Dena and Tucker (2015)
R. Barrio, A. Dena, W. Tucker, Comput. Phys. Commun. 194 (2015) 76–83, doi:10.1016/j.cpc.2015.04.007.
Data: Mendeley Data, doi:10.17632/2js7x48ryy.1 (CPC program AEWM_v1_0). The database itself is not
redistributed here; download it from Mendeley Data to rerun the comparison.

Newton's method at 192 bits was started from each of their 116 initial conditions on z = 27:
- their 116 orbits correspond one to one to the 116 classes of the catalogue, with the same representative of each mirror pair;
- the word our code reads on the converged orbit equals their symbolic name (L = A, R = B) in all 116 cases;
- Newton returns their point and period to within 5e-39 (the rounding of our 40-digit output), and the catalogue period agrees to the same accuracy.

Their points are the downward crossings of z = 27, ours the upward ones, so the initial conditions in
the two tables differ. In the archive, `lor_10_LLLLLLLLLR.txt` is a Word document with a .txt name, the
files use CR line endings and both `X`/`x` spellings; `code/bdt_run.py` handles these cases.

## Reproducing
1. `git apply supplementary/code/main_rs_full_command.patch` and `(cd rust && cargo build --release --locked)`.
2. `bash supplementary/code/run_survey_full.sh 4` (about 15 minutes with 4 cores). In this run no orbit needed `scripts/refine.py`.
3. Comparison: unpack the Mendeley archive, then
   `python3 supplementary/code/bdt_run.py <Lorenz_InitialConditions folder> rust/target/release/lorenz-singularities bdt_newton.tsv` and
   `python3 supplementary/code/bdt_compare.py bdt_newton.tsv supplementary/orbit_catalog.csv bdt_comparison.csv`.
