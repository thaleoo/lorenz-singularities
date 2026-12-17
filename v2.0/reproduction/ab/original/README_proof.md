# Computer-assisted proof: Im D != 0 for the AB singularity

Run: `sh run_all.sh` (python-flint 0.9.0, i.e. FLINT/Arb ball arithmetic; about 45 s in total).

Convention: Viswanath & Sahutoglu (2010). Lower singularity (Im t0 < 0), eta = log(-i (t - t0)),
P_{-1} = 2i, C fixed by "constant term of P_1 is 0", D fixed by "constant term of P_3 is iD".
The upper singularity is the complex conjugate (D -> conj D).

## Steps
1. `orbit_proof.py`: Krawczyk test on G(x0,y0,T) = Phi_T(x0,y0,27) - (x0,y0,27), polydisc radius 2^-120.
   Validated Taylor steps of order 70, 512 steps. Truncation error bounded with the scalar majorant
   W' = 29W + W^2 (|state coefficients| <= w_k), variational equations with U' = (29 + 2W) U,
   U = U0 (W/W0)^2 e^{-29t}. Result: unique zero, ||I - Y J(B)|| <= 1.0e-14 (all tests in ball arithmetic). The zero is real
   (G is real on real arguments and the zero is unique in a conjugation-symmetric box).
2. `cont_proof.py`: validated continuation in complex time from the orbit box along
   [0, 0.5857551] then vertically to t* = 0.5857551 - 0.1614501 i (147 + 92 = 239 steps). x(t*) enclosed to 4.5e-24;
   the enclosure is passed to step 4 as Arb strings, which round radii outward.
3. `psi.py`: psi coefficients X_m = (P_{m+1}, Q_m, R_m) as polynomials in u = eta + C, with D a ball
   and dX/dD by dual numbers. Reproduces Table 1 of V&S exactly.
   `psi_tail.py`: tail bound. With A_m = A_0 - mI, A_0 = V diag(2,0,-3) V^{-1}, the polynomial
   solution satisfies |xi_k| <= |g_k| / (|lambda_k - m| - n_m), n_m = floor((m+2)/2) (V&S Lemma 3.1,
   and |p'| <= n|p| for the l1 norm of coefficients). So |X_m| <= gamma_m Phi_m with
   Phi_m = max(10|X_{m-1}|, 28|X_{m-2}| + |X_{m-1}| + S_m, (8/3)|X_{m-1}| + S_m),
   S_m = 2|X_{-1}||X_{m-1}| + sum_{j=1}^{m-1} |X_{j-1}||X_{m-j-1}|.
   Exact (ball) norms for m <= 60, majorant recursion up to M = 1500, then induction
   |X_m| <= K1 K2^m with K2 = 60 (condition checked using monotonicity of gamma_m and (m-1) gamma_m).
   Terms: |P_{k+1}(u) tau^{k+1}| etc. <= |X_k| max(1,|u|)^{n_k} |tau|^k.
   Checked: the majorant dominates the true norms for m = 61..110; coefficients above degree n_m contain 0.
4. `match_proof.py`: Krawczyk test on (t0, C, D) -> Psi(t* - t0; C, D) - x(t*), truncation N = 60,
   tail sup 1.8e-49; Jacobian of the tail by Cauchy estimates on an enlarged polydisc
   (radii 2e-4, 0.01, 10; tail sup there 2.9e-42). Scaled ||I - Y J(B)|| <= 3.9e-24.
   match.log prints the certificate: centers, radii r_i = 100 |(Y G(p~))_i|, |G(p~)|, |Y G(p~)|, sup |K_i - p~_i| < r_i,
   and the tail constants K1 = 121.98, gamma_1501 <= 0.01556, sup (m-1) gamma_m <= 23.37, induction lhs 2867.7 < 3600, q <= 0.861.

## Result
t0 = 0.5857551471708783857878653 - 0.1714501006368200053339477 i  (+- 2e-26)
C  = 3.5030086391716099625964 - 1.5896821381802275234509 i        (+- 6e-23)
D  = 29634.4219800576027068 - 472.3884138724854433 i              (+- 4.2e-17 real, 3.1e-17 imaginary)
Time measured from the orbit point x0 = -2.14736763191811612564765799483442636453918,
y0 = 2.07804821146124940031747857976581235243248, z0 = 27 (radius 7.6e-37);
T = 1.55865221071617472756787020921269607052848.

Independent repeat: matching point t* = 0.5857551 - 0.1624501 i (|tau| about 0.009) and N = 70
gives the same enclosure (alt scripts in the working copy).

## What the proof relies on
- Ball arithmetic of Arb (FLINT) via python-flint; correctness of these scripts.
- V&S 2010: Lemma 3.1 (degree bound) and the argument of Thm 4.6 (a uniformly convergent psi series
  solves the system). The convergence itself is proved here by the explicit tail bound.
- D does not depend on the branch of the logarithm (another branch shifts C by 2 pi i k).
Not independently reviewed yet.
