# Complex-time singularities of Lorenz periodic orbits: code and data

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25265936.svg)](https://doi.org/10.5281/zenodo.25265936)
[![Open in GitHub Codespaces](https://github.com/codespaces/badge.svg)](https://codespaces.new/thaleoo/lorenz-singularities?quickstart=1)

Code and data for the preprint *A computer-assisted counterexample to the reality of the
psi-series constant in the Lorenz system* (J. J. Osorio-Díaz and J. Ceballos,
in preparation).
Version 1.0, the one used in the preprint, is archived on Zenodo as
[10.5281/zenodo.25265937](https://doi.org/10.5281/zenodo.25265937); the DOI
[10.5281/zenodo.25265936](https://doi.org/10.5281/zenodo.25265936) always
points to the latest version.
Version 2.0 adds, in the folder [`v2.0/`](v2.0/), the validated reproduction
package assembled by J. Ceballos: interval certificates for the orbits AB and
AABB, a negative control, independent checks, grouped cross-validation and
SHA-256 manifests. Its own `v2.0/README.md` explains how to replay it
(`python replay.py /path/to/new_directory`, run from inside `v2.0/`).
The folder is kept exactly as assembled; `v2.0/upstream/` is a byte-identical
copy of the version 1.0 code at commit `724c98d`.
It computes the singularities in complex time of the 116 periodic orbits of the
Lorenz system (σ = 10, ρ = 28, β = 8/3) with up to 10 symbols, fits the psi
series of Viswanath and Şahutoğlu at each one, and checks whether its constant
D is real. It also contains a computer-assisted proof that Im D ≠ 0 for the
singularity of the orbit AB.

**Status:** the preprint is in preparation. The code and data are released
under the MIT licence (see `LICENSE`).

## Results in brief

- 957 singularities on 116 orbits. Im D ≠ 0 in every one: |Im D| between 178.2
  and 648.2, and at least 0.59% of |D|. D agrees between the two fitting
  distances to at least 31 digits.
- For AB, Im D ≠ 0 is proved with ball arithmetic (`proof/`):
  Im D = −472.38841387248544… (Viswanath–Şahutoğlu convention), error below 4e-17.
- For AABB we get Im t0 = 0.16459969729303, not the published 0.1636066901.
  An independent Fourier fit gives 0.16448 to 0.16477.
- C, D and Im t0 are smooth functions of (|x|, z) at the real point below the
  singularity. With one parameter they only look like a curve, because the
  points lie on a sheet of the attractor 1.8e-3 thick.

## Layout

| Path | Contents |
|---|---|
| `rust/` | Taylor series and psi-series code in Rust, arbitrary precision with `rug` (MPFR/MPC). Modes: `check`, `batch`, `sample`, `orbit`, `conv`; run the binary with no arguments to see their usage. |
| `scripts/guesses10.py` | Starting points for every orbit up to 10 symbols, from close returns to the section z = 27. |
| `scripts/run10.sh`, `scripts/refine.py` | Run one orbit; refine the starting point when Newton lands on the wrong orbit. |
| `scripts/an2.py` | One-parameter fit against the fit in (\|x\|, z), with 5-fold cross-validation by orbit (Table 3 of the preprint). |
| `scripts/figures.py` | Figures 1 to 3 and the dz analysis. |
| `scripts/table_s1.py` | Table S1 (CSV and LaTeX rows). |
| `scripts/fourier.py` | Fourier check of Im t0 for one orbit. |
| `proof/` | Computer-assisted proof for AB (Python, python-flint). See `proof/README_proof.md`. |
| `results/` | The data: `singularities_up_to_10_symbols.csv` (957 rows), `table_s1.csv`, and the output of each script. |
| `figures/` | Figures 1 to 3 as PDF. |
| `supplementary/` | Supplementary tables: orbit catalogue (116 orbits), full Table S1 (957 singularities, both fits) and the orbit-by-orbit comparison with the Barrio–Dena–Tucker database. See `supplementary/README.md`. |
| `v2.0/` | Version 2.0 reproduction package (certificates for AB and AABB, replay scripts, logs, manifests). See `v2.0/README.md`. |
| `docs/formalizacion_lean.md` | Notes, in Spanish, on formalizing the AB proof in Lean. |

## How to reproduce

### In GitHub Codespaces

The button above opens the repository in a codespace that already has Rust,
Python and the packages below; `.devcontainer/` describes it. The Rust code is
compiled while the codespace is created, which takes a few minutes the first
time. Then, in the terminal:

```
sh reproduce.sh 4
```

Use the number of cores of the codespace as the argument (`nproc` prints it).
With fewer cores the script takes longer than the 11 minutes given below.

### On your own machine

Requirements:

- Rust through rustup. `rust-toolchain.toml` pins 1.97.0, which rustup
  installs on the first build; Cargo.lock pins `rug` 1.30.0.
- A C compiler, make and m4. `rug` builds GMP, MPFR and MPC from source.
  On Fedora: `sudo dnf install gcc make m4`.
  On Debian or Ubuntu: `sudo apt install build-essential m4`.
  On macOS: `xcode-select --install`.
- Python 3.13 and the packages in `requirements.txt` (numpy 2.5.3,
  matplotlib 3.11.2, python-flint 0.9.0).
- A Unix shell with bash, awk, xargs and sort (Linux, macOS, or WSL on Windows).

```
python3 -m pip install -r requirements.txt
sh reproduce.sh 4
```

If pip says that site-packages is not writeable, add `--user` or use a
virtual environment. reproduce.sh checks these requirements before it starts,
and if any step fails it stops and names the step.

The argument is the number of parallel jobs. On a 4-core machine the whole script
took about 11 minutes, almost all of it in the 116 orbits; the proof takes under
a minute. The first build adds a few minutes to compile GMP and MPFR.
The script:

1. builds the Rust code;
2. checks the psi recursion against Table 1 of Viswanath and Şahutoğlu
   (`results/check_table1.txt`);
3. finds starting points for the 116 orbits;
4. computes t0, C and D for every singularity at 192 bits and writes
   `results/singularities_up_to_10_symbols.csv`;
5. runs the analysis, the figures, Table S1 and the Fourier check of AABB;
6. runs the proof for AB.

## Data columns

`results/singularities_up_to_10_symbols.csv`, one row per singularity, sorted by
orbit and then by Re t0:

- `word`, `found_word`: requested orbit and orbit actually found (always equal).
- `T`: period.
- `Re_t0`, `Im_t0`: position of the singularity. Re t0 is measured from the
  starting point of the orbit on z = 27.
- `Re_C`, `Im_C`, `Re_D`, `Im_D`: psi-series constants.
- `scan_radius`: radius of convergence estimated during the scan.
- `sign`: +1 if the psi series was fitted to (x, y, z), −1 if to its mirror
  image (−x, −y, z) under the symmetry of the Lorenz system.
- `fit_resid_log10`: log10 of the relative residual of the psi fit.
- `D_agreement_log10`: log10 of the relative difference in D between fits at
  |t − t0| ≈ 1e-5 and 1e-7.
- `x_at_Re_t0`, `y_at_Re_t0`, `z_at_Re_t0`: real point below the singularity.

Convention in this file: Im t0 > 0 and η = log(i(t − t0)). The convention of
Viswanath and Şahutoğlu (Im t0 < 0, η = log(−i(t − t0))) gives the complex
conjugate values. Changes of branch only conjugate D or add a real number to it,
so they do not affect whether D is real.

## Caveats

- The proof for AB rests on Lemma 3.1 and Theorem 4.6 of Viswanath and
  Şahutoğlu (SIAM Review 2010, doi 10.1137/090753474).
- The code has not been reviewed by anyone outside the authors.
- For the other 956 singularities, Im D ≠ 0 is numerical evidence, not a proof.
- Re t0 depends on where the orbit starts, so a recomputation can shift it for
  some orbits. t0's imaginary part, C and D do not depend on this.

## Reference

D. Viswanath and S. Şahutoğlu, Complex singularities and the Lorenz attractor,
SIAM Review 52 (2010) 294–314. arXiv:0901.4968.

## Licence

MIT, see `LICENSE`. To cite the code and data, see `CITATION.cff`.
