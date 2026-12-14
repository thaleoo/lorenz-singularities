//! Complex-time singularities of the Lorenz periodic orbits (sigma = 10,
//! rho = 28, beta = 8/3), computed with arbitrary-precision Taylor series.
//!
//! For each periodic orbit we scan one period for complex singularities close
//! to the real axis, walk to each one in complex time and fit the psi series of
//! Viswanath and Sahutoglu there, which gives t0, C and D.
//!
//! Modes:
//!   check                                        psi recursion against Table 1 of the paper
//!   batch  <bits> <rmax> <word> <x0> <y0> <T>    one CSV line per singularity of an orbit
//!   sample <bits> <x0> <y0> <T> <N>              x(t) at N equally spaced times (Fourier check)
//!   orbit  <bits> <label> <x0> <y0> <T> [rmax] [log10 distances...]
//!   conv   <bits> <x0> <y0> <T>                  D for different branches of the logarithm
mod psi;
mod taylor;
use rug::{Complex, Float};
use std::f64::consts::{LN_10, LN_2};
use taylor::*;

/// Section used for the periodic orbits: z = rho - 1, the height of the two
/// nontrivial fixed points.
const SECTION_Z: f64 = 27.0;

/// log of the absolute truncation tolerance at the working precision.
fn ln_tol(ctx: &Ctx) -> f64 {
    -(ctx.prec as f64) * LN_2 + 3.0
}

/// Taylor order for real-time integration. With this order a step is
/// about e^-2 times the radius of convergence.
fn taylor_order(bits: u32) -> usize {
    ((bits as f64) * LN_2 / 2.0) as usize + 2
}

/// The point (x0, y0, 27) on the section, as a complex state.
fn section_state(ctx: &Ctx, x0: &Float, y0: &Float) -> State {
    [
        Complex::with_val(ctx.prec, (x0, 0)),
        Complex::with_val(ctx.prec, (y0, 0)),
        ctx.c(SECTION_Z),
    ]
}

/// Largest step such that the last two terms of every series stay below the tolerance.
fn step_len(ctx: &Ctx, series: &[&Vec<Complex>]) -> f64 {
    let lt = ln_tol(ctx);
    let mut best = f64::INFINITY;
    for c in series {
        let n = c.len() - 1;
        for m in [n, n - 1] {
            let l = ln_abs(&c[m]);
            if l.is_finite() {
                best = best.min(((lt - l) / m as f64).exp());
            }
        }
    }
    best
}

/// Integrate the state, and optionally columns of the variational equation,
/// over real time t_end.
fn flow(ctx: &Ctx, s0: &State, cols0: &[State], t_end: &Float, order: usize) -> (State, Vec<State>) {
    let mut s = s0.clone();
    let mut cols = cols0.to_vec();
    let mut t = Float::new(ctx.prec);
    loop {
        let rem = Float::with_val(ctx.prec, t_end - &t);
        if rem <= 1e-300 {
            break;
        }
        let b = lorenz_coeffs(ctx, &s, order);
        let vs: Vec<_> = cols.iter().map(|c| var_coeffs(ctx, &b, c, order)).collect();
        let h_f = step_len(ctx, &[&b[0], &b[1], &b[2]]);
        let mut h = Float::with_val(ctx.prec, h_f);
        let last = h >= rem;
        if last {
            h = rem.clone();
        }
        let hc = Complex::with_val(ctx.prec, (&h, 0));
        s = [eval(ctx, &b[0], &hc), eval(ctx, &b[1], &hc), eval(ctx, &b[2], &hc)];
        for (c, v) in cols.iter_mut().zip(vs.iter()) {
            *c = [eval(ctx, &v[0], &hc), eval(ctx, &v[1], &hc), eval(ctx, &v[2], &hc)];
        }
        t += &h;
        if last {
            break;
        }
    }
    (s, cols)
}

fn re(c: &Complex) -> Float {
    c.real().clone()
}

/// Solve a real 3x3 system, Gaussian elimination with partial pivoting.
fn solve3(mut a: [[Float; 3]; 3], mut b: [Float; 3]) -> [Float; 3] {
    for i in 0..3 {
        let p = (i..3)
            .max_by(|&r, &s| a[r][i].clone().abs().partial_cmp(&a[s][i].clone().abs()).unwrap())
            .unwrap();
        a.swap(i, p);
        b.swap(i, p);
        for r in i + 1..3 {
            let f = Float::with_val(a[i][i].prec(), &a[r][i] / &a[i][i]);
            for c in i..3 {
                let t = Float::with_val(f.prec(), &f * &a[i][c]);
                a[r][c] -= t;
            }
            let t = Float::with_val(f.prec(), &f * &b[i]);
            b[r] -= t;
        }
    }
    let mut x = [b[0].clone(), b[1].clone(), b[2].clone()];
    for i in (0..3).rev() {
        for c in i + 1..3 {
            let t = Float::with_val(x[c].prec(), &a[i][c] * &x[c]);
            x[i] -= t;
        }
        x[i] /= &a[i][i];
    }
    x
}

/// Same as solve3 for complex matrices (pivot on the largest modulus).
fn solve3c(ctx: &Ctx, mut a: [[Complex; 3]; 3], mut b: [Complex; 3]) -> [Complex; 3] {
    let p = ctx.prec;
    for i in 0..3 {
        let piv = (i..3).max_by(|&r, &s| ln_abs(&a[r][i]).partial_cmp(&ln_abs(&a[s][i])).unwrap()).unwrap();
        a.swap(i, piv);
        b.swap(i, piv);
        for r in i + 1..3 {
            let f = Complex::with_val(p, &a[r][i] / &a[i][i]);
            for c in i..3 {
                let t = Complex::with_val(p, &f * &a[i][c]);
                a[r][c] -= t;
            }
            let t = Complex::with_val(p, &f * &b[i]);
            b[r] -= t;
        }
    }
    let mut x = b.clone();
    for i in (0..3).rev() {
        for c in i + 1..3 {
            let t = Complex::with_val(p, &a[i][c] * &x[c]);
            x[i] -= t;
        }
        x[i] /= &a[i][i];
    }
    x
}

/// Newton shooting for a periodic orbit through z = 27.
/// Unknowns are (x0, y0, T); returns them with the final residual.
fn periodic_orbit(ctx: &Ctx, guess: [Float; 3], order: usize, iters: usize) -> ([Float; 3], f64) {
    let mut g = guess;
    let mut res = f64::INFINITY;
    for it in 0..iters {
        let s0 = section_state(ctx, &g[0], &g[1]);
        let e1: State = [ctx.c(1.0), ctx.zero(), ctx.zero()];
        let e2: State = [ctx.zero(), ctx.c(1.0), ctx.zero()];
        let (s, cols) = flow(ctx, &s0, &[e1, e2], &g[2], order);
        let f = vector_field(ctx, &s);
        let r = [
            Float::with_val(ctx.prec, re(&s[0]) - &g[0]),
            Float::with_val(ctx.prec, re(&s[1]) - &g[1]),
            Float::with_val(ctx.prec, re(&s[2]) - 27u32),
        ];
        res = r.iter().map(|v| v.to_f64().abs()).fold(0.0, f64::max);
        eprintln!("  newton {it:2}  |F| = {res:.3e}");
        if res < (ln_tol(ctx) + 6.0).exp() {
            break;
        }
        // Jacobian of F(x0, y0, T) = Phi_T(x0, y0, 27) - (x0, y0, 27).
        // Its last column is the vector field at the end point.
        let one = Float::with_val(ctx.prec, 1);
        let a = [
            [re(&cols[0][0]) - one.clone(), re(&cols[1][0]), re(&f[0])],
            [re(&cols[0][1]), re(&cols[1][1]) - one.clone(), re(&f[1])],
            [re(&cols[0][2]), re(&cols[1][2]), re(&f[2])],
        ];
        let neg = [-r[0].clone(), -r[1].clone(), -r[2].clone()];
        let d = solve3(a, neg);
        for i in 0..3 {
            g[i] += &d[i];
        }
    }
    (g, res)
}

/// Rough radius of convergence of a Taylor series. Fits a line to the
/// largest log|c_k| in blocks of 6 over the upper half of the coefficients;
/// block maxima skip coefficients that happen to be close to zero.
fn radius(c: &[Complex]) -> f64 {
    let (mut sx, mut sy, mut sxx, mut sxy, mut m) = (0.0, 0.0, 0.0, 0.0, 0.0);
    let n = c.len() - 1;
    let mut k = n / 2;
    while k + 6 <= n + 1 {
        let (mut bn, mut bl) = (0usize, f64::NEG_INFINITY);
        for j in k..k + 6 {
            let l = ln_abs(&c[j]);
            if l > bl {
                bl = l;
                bn = j;
            }
        }
        let xx = bn as f64;
        sx += xx;
        sy += bl;
        sxx += xx * xx;
        sxy += xx * bl;
        m += 1.0;
        k += 6;
    }
    let slope = (m * sxy - sx * sy) / (m * sxx - sx * sx);
    (-slope).exp()
}

/// Float in scientific notation with d significant digits.
fn fs(f: &Float, d: usize) -> String {
    format!("{:.*e}", d.saturating_sub(1), f)
}

/// Complex number as "a + b i".
fn fmt(c: &Complex, d: usize) -> String {
    let im = c.imag();
    let sign = if im.is_sign_negative() { "-" } else { "+" };
    format!("{} {} {} i", fs(c.real(), d), sign, fs(&Float::with_val(im.prec(), im.abs_ref()), d))
}

/// Smallest rotation of a cyclic word, so each orbit has a single name.
fn least_rotation(word: &str) -> String {
    (0..word.len()).map(|k| format!("{}{}", &word[k..], &word[..k])).min().unwrap_or_default()
}

/// A point on the path toward t0, with the state there.
struct Snap {
    p: Complex,
    st: State,
    /// log10 |t0 - p|
    lt: f64,
}

/// The snapshot whose distance to t0 is closest to 10^target.
fn nearest_snap(snaps: &[Snap], target: f64) -> Option<&Snap> {
    snaps.iter().min_by(|a, b| (a.lt - target).abs().partial_cmp(&(b.lt - target).abs()).unwrap())
}

/// A periodic orbit, and the real times where a singularity comes close to
/// the real axis.
struct OrbitResult {
    /// x0, y0 and the period T
    g: [Float; 3],
    /// Newton residual
    res: f64,
    /// (real time, estimated radius, state) at each local minimum of the radius
    cands: Vec<(Float, f64, State)>,
    /// symbols of the upward crossings of z = 27 (A: x < 0, B: x > 0)
    word: String,
}

/// Find the periodic orbit near `guess` and scan one period for singularities.
///
/// The radius of convergence is estimated at 1200 equally spaced times. Its
/// local minima, over a window of 0.08 time units, mark the singularities.
/// A `rmax` below 1 is an absolute cutoff on the radius; otherwise the cutoff
/// is `rmax` times the smallest radius found.
fn compute_orbit(ctx: &Ctx, guess: [f64; 3], rmax: f64) -> Option<OrbitResult> {
    let bits = ctx.prec;
    let order = taylor_order(bits);

    // Newton at 64 bits first, then at full precision.
    let lo = Ctx::new(64);
    let g0 = guess.map(|v| Float::with_val(64, v));
    let (g, r0) = periodic_orbit(&lo, g0, 24, 20);
    // Newton can drift to T <= 0, where the flow is the identity and the
    // residual is exactly zero. That is not an orbit.
    if !(r0 < 1e-12) || g[2] <= 0 {
        return None;
    }
    let gh = [Float::with_val(bits, &g[0]), Float::with_val(bits, &g[1]), Float::with_val(bits, &g[2])];
    let (g, res) = periodic_orbit(ctx, gh, order, 10);
    if !(res < 1e-20) {
        return None;
    }

    let m = 1200;
    let dt = Float::with_val(bits, &g[2] / m as u32);
    let mut s = section_state(ctx, &g[0], &g[1]);
    let mut radii = Vec::with_capacity(m);
    let mut states = Vec::with_capacity(m);
    for _ in 0..m {
        let c = lorenz_coeffs(ctx, &s, 80);
        radii.push(radius(&c[0]));
        states.push(s.clone());
        s = flow(ctx, &s, &[], &dt, order).0;
    }
    let rmin = radii.iter().cloned().fold(f64::INFINITY, f64::min);

    let mut word = String::new();
    for j in 0..m {
        let (a, b) = (&states[j], &states[(j + 1) % m]);
        let (za, zb) = (a[2].real().to_f64(), b[2].real().to_f64());
        if za < SECTION_Z && zb >= SECTION_Z {
            word.push(if a[0].real().to_f64() < 0.0 { 'A' } else { 'B' });
        }
    }
    let word = least_rotation(&word);

    let cutoff = if rmax < 1.0 { rmax } else { rmin * rmax };
    let w = ((0.08 / g[2].to_f64()) * m as f64).ceil() as usize;
    let mut cands = vec![];
    for j in 0..m {
        let is_min = (1..=w).all(|k| radii[j] <= radii[(j + m - k) % m] && radii[j] < radii[(j + k) % m]);
        if is_min && radii[j] < cutoff {
            cands.push((Float::with_val(bits, &dt * j as u32), radii[j], states[j].clone()));
        }
    }
    Some(OrbitResult { g, res, cands, word })
}

/// Walk from the real time t_star toward the singularity above it (below it
/// if r < 0). The first step goes up by r/2. After that the ratio of the last
/// two Taylor coefficients of x estimates t0 - p, since x has a simple pole
/// at t0, and each step covers 40% of that distance.
/// Returns the final estimate of t0 and every point visited.
fn continue_to(ctx: &Ctx, t_star: &Float, r: f64, st0: &State) -> (Complex, Vec<Snap>) {
    let bits = ctx.prec;
    let digits = bits as f64 * 0.30103;
    let ratio: f64 = 0.4;
    // enough terms for ratio^n to fall below the working precision
    let n_c = ((bits as f64) * LN_2 / (1.0 / ratio).ln()) as usize + 12;
    let mut p = Complex::with_val(bits, (t_star, 0));
    let mut st = st0.clone();
    {
        let n0 = bits as usize + 12;
        let b = lorenz_coeffs(ctx, &st, n0);
        let h = Complex::with_val(bits, (0, r * 0.5));
        st = [eval(ctx, &b[0], &h), eval(ctx, &b[1], &h), eval(ctx, &b[2], &h)];
        p += &h;
    }
    let mut est = p.clone();
    let mut snaps = vec![];
    for _ in 0..600 {
        let b = lorenz_coeffs(ctx, &st, n_c);
        let q = Complex::with_val(bits, &b[0][n_c - 1] / &b[0][n_c]);
        est = Complex::with_val(bits, &p + &q);
        let lt = ln_abs(&q) / LN_10;
        snaps.push(Snap { p: p.clone(), st: st.clone(), lt });
        if lt < -digits / 3.0 {
            break;
        }
        let h = Complex::with_val(bits, &q * ratio);
        st = [eval(ctx, &b[0], &h), eval(ctx, &b[1], &h), eval(ctx, &b[2], &h)];
        p += &h;
    }
    (est, snaps)
}

/// Fit (t0, C, D) of the psi series to the state at one snapshot, by Newton
/// with a central-difference Jacobian.
///
/// The fit uses eta = log(b (t - t0)) with b = i above the axis and b = -i
/// below it, unless `b_override` is given. When x has residue -2i instead of
/// 2i, the fit is done on the mirror image (-x, -y, z) and the sign is returned.
///
/// Returns (t0, C, D, log10 of the relative residual, sign).
fn fit_psi(ctx: &Ctx, snap: &Snap, t0_guess: &Complex, b_override: Option<Complex>) -> (Complex, Complex, Complex, f64, i32) {
    let bits = ctx.prec;
    let digits = bits as f64 * 0.30103;
    // number of psi terms for this distance to t0
    let mmax = ((digits + 5.0) / (-snap.lt - 2.0)).ceil() as i64 + 4;
    let tau0 = Complex::with_val(bits, &snap.p - t0_guess);
    let ax = Complex::with_val(bits, &snap.st[0] * &tau0);
    let s: i32 = if ax.imag().is_sign_negative() { -1 } else { 1 };
    let target = [
        Complex::with_val(bits, &snap.st[0] * s),
        Complex::with_val(bits, &snap.st[1] * s),
        snap.st[2].clone(),
    ];
    let b = if let Some(bo) = b_override {
        bo
    } else if t0_guess.imag().is_sign_negative() {
        Complex::with_val(bits, (0, -1))
    } else {
        Complex::with_val(bits, (0, 1))
    };
    let wfun = |tau: &Complex, c: &Complex| {
        let bt = Complex::with_val(bits, b.clone() * tau);
        Complex::with_val(bits, bt.ln_ref()) + c
    };

    // Starting value for C: x ~ 2i/tau + 71i/9 + P_1(w) tau, with
    // P_1 = -9880i/81 w, solved for w.
    let i = Complex::with_val(bits, (0, 1));
    let mut lead = Complex::with_val(bits, &target[0] - Complex::with_val(bits, &i * 2u32) / &tau0);
    lead -= Complex::with_val(bits, &i * 71u32) / 9u32;
    let p1 = Complex::with_val(bits, &i * -9880i32) / 81u32;
    let w0 = Complex::with_val(bits, &lead / Complex::with_val(bits, &p1 * &tau0));
    let c0 = Complex::with_val(bits, &w0 - wfun(&tau0, &ctx.zero()));
    let mut u = [t0_guess.clone(), c0, ctx.zero()];

    let resid = |u: &[Complex; 3]| -> [Complex; 3] {
        let psi = psi::Psi::new(ctx, &u[2], mmax);
        let tau = Complex::with_val(bits, &snap.p - &u[0]);
        let w = wfun(&tau, &u[1]);
        let v = psi.eval(ctx, &tau, &w, mmax);
        std::array::from_fn(|k| Complex::with_val(bits, &v[k] - &target[k]))
    };
    let mut rn = f64::INFINITY;
    for _ in 0..12 {
        let r = resid(&u);
        let scale = [ln_abs(&target[0]), ln_abs(&target[1]), ln_abs(&target[2])];
        rn = (0..3).map(|k| ln_abs(&r[k]) - scale[k]).fold(f64::NEG_INFINITY, f64::max) / LN_10;
        if rn < -digits + 8.0 {
            break;
        }
        let tau_abs = 10f64.powf(snap.lt);
        let del = 2f64.powf(-(bits as f64) / 3.0);
        let steps = [del * tau_abs, del, del];
        let mut jac: [[Complex; 3]; 3] = std::array::from_fn(|_| std::array::from_fn(|_| ctx.zero()));
        for j in 0..3 {
            let h = Complex::with_val(bits, (steps[j], 0));
            let mut up = u.clone();
            up[j] += &h;
            let mut dn = u.clone();
            dn[j] -= &h;
            let (rp, rm) = (resid(&up), resid(&dn));
            for k in 0..3 {
                let d = Complex::with_val(bits, &rp[k] - &rm[k]);
                jac[k][j] = d / Complex::with_val(bits, &h * 2u32);
            }
        }
        let d = solve3c(ctx, jac, r);
        for j in 0..3 {
            u[j] -= &d[j];
        }
    }
    let [t0, c, d] = u;
    (t0, c, d, rn, s)
}

/// Compare the psi recursion with Table 1 of Viswanath and Sahutoglu.
fn check_table(ctx: &Ctx) {
    println!("Psi recursion against Table 1 of Viswanath and Sahutoglu");
    println!("(coefficients of w = eta + C, lowest degree first)");
    for dval in [0.0, 1.0] {
        let d = ctx.c(dval);
        let s = psi::Psi::new(ctx, &d, 3);
        println!();
        println!("D = {dval}");
        println!("  residual of X_0 {:.1e}, X_1 {:.1e}, X_2 {:.1e}, X_3 {:.1e}",
            s.residual(ctx, 0), s.residual(ctx, 1), s.residual(ctx, 2), s.residual(ctx, 3));
        let show = |name: &str, p: &psi::Poly| {
            let v: Vec<String> = p.iter().map(|c| fmt(c, 14)).collect();
            println!("  {name} = [{}]", v.join(", "));
        };
        show("P2", s.pm(2)); show("Q1", s.qm(1)); show("R1", s.rm(1));
        show("P4", s.pm(4)); show("Q3", s.qm(3)); show("R3", s.rm(3));
    }
    println!();
    println!("Table 1:");
    println!("  P2 = [-2108195/972 i = {:.14e} i, 469300/243 i = {:.14e} i]", -2108195.0/972.0, 469300.0/243.0);
    println!("  Q1 = [{:.14e} i, {:.14e} i]", -25991.0/108.0, 64220.0/243.0);
    println!("  R1 = [{:.14e}, {:.14e}]", -211189.0/972.0, 167960.0/729.0);
    println!("  P4 = [25/54 iD + {:.14e} i, {:.14e} i, {:.14e} i]", -64653009635.0/708588.0, -107735075.0/118098.0, 206615500.0/6561.0);
    println!("  Q3 = [32/27 iD + {:.14e} i, {:.14e} i, {:.14e} i]", -25925844899.0/708588.0, -516846814.0/59049.0, 26636480.0/2187.0);
    println!("  R3 = [-55/27 D + {:.14e}, {:.14e}, {:.14e}]", 64036692917.0/3542940.0, -2458513.0/2187.0, 813193160.0/59049.0);
}

fn usage(msg: &str) -> ! {
    if !msg.is_empty() {
        eprintln!("error: {msg}");
    }
    eprintln!("usage:");
    eprintln!("  lorenz-singularities check");
    eprintln!("  lorenz-singularities batch  <bits> <rmax> <word> <x0> <y0> <T>");
    eprintln!("  lorenz-singularities sample <bits> <x0> <y0> <T> <N>");
    eprintln!("  lorenz-singularities orbit  <bits> <label> <x0> <y0> <T> [rmax] [log10 distances...]");
    eprintln!("  lorenz-singularities conv   <bits> <x0> <y0> <T>");
    std::process::exit(2);
}

/// Parse args[i], or stop with the usage message.
fn arg<T: std::str::FromStr>(args: &[String], i: usize, name: &str) -> T {
    let Some(v) = args.get(i) else { usage(&format!("missing <{name}>")) };
    match v.parse() {
        Ok(x) => x,
        Err(_) => usage(&format!("bad value for <{name}>: {v}")),
    }
}

/// One CSV line per singularity (columns in the README). Each singularity is
/// fitted at |t - t0| ~ 1e-5 and again at 1e-7; the second fit is only used
/// to measure how well the two values of D agree.
fn run_batch(args: &[String]) {
    let bits: u32 = arg(args, 2, "bits");
    let rmax: f64 = arg(args, 3, "rmax");
    let word: String = arg(args, 4, "word");
    let guess = [arg(args, 5, "x0"), arg(args, 6, "y0"), arg(args, 7, "T")];
    let ctx = Ctx::new(bits);
    let Some(o) = compute_orbit(&ctx, guess, rmax) else {
        eprintln!("{word}: Newton did not converge");
        return;
    };
    let mut seen: Vec<Complex> = vec![];
    for (ts, r, st) in o.cands.iter() {
        let (t0, snaps) = continue_to(&ctx, ts, *r, st);
        // two starting times can lead to the same singularity
        if seen.iter().any(|q| ln_abs(&Complex::with_val(bits, q - &t0)) < -10.0) {
            continue;
        }
        seen.push(t0.clone());
        let fits: Vec<_> = [-5.0, -7.0]
            .iter()
            .filter_map(|&target| nearest_snap(&snaps, target))
            .map(|sn| fit_psi(&ctx, sn, &t0, None))
            .collect();
        if fits.len() < 2 {
            continue;
        }
        let (t0f, c, d, rn, sgn) = &fits[0];
        let agree = ln_abs(&Complex::with_val(bits, d - &fits[1].2)) / LN_10 - ln_abs(d) / LN_10;
        // the real point under the singularity
        let s0 = section_state(&ctx, &o.g[0], &o.g[1]);
        let sr = flow(&ctx, &s0, &[], t0f.real(), taylor_order(bits)).0;
        println!("{word},{},{},{},{},{},{},{},{},{},{sgn},{rn:.1},{agree:.1},{},{},{}",
            o.word, fs(&o.g[2], 30), fs(t0f.real(), 30), fs(t0f.imag(), 30),
            fs(c.real(), 30), fs(c.imag(), 30), fs(d.real(), 30), fs(d.imag(), 30), r,
            fs(sr[0].real(), 20), fs(sr[1].real(), 20), fs(sr[2].real(), 20));
    }
}

/// The period T on the first line, then x(t) at N equally spaced times.
fn run_sample(args: &[String]) {
    let bits: u32 = arg(args, 2, "bits");
    let guess = [arg(args, 3, "x0"), arg(args, 4, "y0"), arg(args, 5, "T")];
    let n: usize = arg(args, 6, "N");
    let ctx = Ctx::new(bits);
    let Some(o) = compute_orbit(&ctx, guess, 0.0) else { return };
    let dt = Float::with_val(bits, &o.g[2] / n as u32);
    let mut s = section_state(&ctx, &o.g[0], &o.g[1]);
    println!("{}", o.g[2].to_f64());
    for _ in 0..n {
        println!("{:e}", s[0].real().to_f64());
        s = flow(&ctx, &s, &[], &dt, taylor_order(bits)).0;
    }
}

/// Readable report for one orbit, with fits at the given distances to t0.
fn run_orbit(args: &[String]) {
    let bits: u32 = arg(args, 2, "bits");
    let label: String = arg(args, 3, "label");
    let guess = [arg(args, 4, "x0"), arg(args, 5, "y0"), arg(args, 6, "T")];
    let rmax: f64 = if args.len() > 7 { arg(args, 7, "rmax") } else { 1.08 };
    let targets: Vec<f64> = if args.len() > 8 { (8..args.len()).map(|i| arg(args, i, "log10 distance")).collect() } else { vec![-6.0] };
    let ctx = Ctx::new(bits);
    let Some(o) = compute_orbit(&ctx, guess, rmax) else {
        println!("{label}: Newton did not converge");
        return;
    };
    println!("orbit {label} ({})", o.word);
    println!("  T  = {}   (Newton residual {:.1e})", fs(&o.g[2], 40), o.res);
    println!("  x0 = {}", fs(&o.g[0], 30));
    println!("  y0 = {}", fs(&o.g[1], 30));
    println!("  {} candidate singularities", o.cands.len());
    for (k, (ts, r, st)) in o.cands.iter().enumerate() {
        let (t0, snaps) = continue_to(&ctx, ts, *r, st);
        println!();
        println!("singularity {k} (scan radius {r:.5})");
        println!("  t0 from the coefficient ratio = {}", fmt(&t0, 40));
        for &target in &targets {
            let Some(sn) = nearest_snap(&snaps, target) else { continue };
            let (t0f, c, d, rn, s) = fit_psi(&ctx, sn, &t0, None);
            println!("  fit at |t - t0| = 1e{:.1}, sign {s:+}, relative residual 1e{rn:.1}", sn.lt);
            println!("    t0 = {}", fmt(&t0f, 40));
            println!("    C  = {}", fmt(&c, 40));
            println!("    D  = {}", fmt(&d, 40));
        }
    }
}

/// D of the first singularity above and below the axis, for several choices
/// of b in eta = log(b (t - t0)). A change of branch only conjugates D or
/// adds a real number to it.
fn run_conv(args: &[String]) {
    let bits: u32 = arg(args, 2, "bits");
    let guess = [arg(args, 3, "x0"), arg(args, 4, "y0"), arg(args, 5, "T")];
    let ctx = Ctx::new(bits);
    let Some(o) = compute_orbit(&ctx, guess, 1.0001) else {
        println!("Newton did not converge");
        return;
    };
    let (ts, r, st) = &o.cands[0];
    for (side, rr) in [("above (Im t0 > 0)", *r), ("below (Im t0 < 0)", -*r)] {
        let (t0, snaps) = continue_to(&ctx, ts, rr, st);
        println!("singularity {side}: t0 = {}", fmt(&t0, 25));
        let sn = nearest_snap(&snaps, -6.0).unwrap();
        for (name, bv) in [("i", (0, 1)), ("-i", (0, -1)), ("1", (1, 0)), ("-1", (-1, 0))] {
            let b = Complex::with_val(bits, bv);
            let (_, c, d, rn, sgn) = fit_psi(&ctx, sn, &t0, Some(b));
            println!("  b = {name:>2}: P_-1 = {}2i, residual 1e{rn:.0}", if sgn > 0 { "+" } else { "-" });
            println!("     C = {}", fmt(&c, 25));
            println!("     D = {}", fmt(&d, 25));
        }
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    match args.get(1).map(|s| s.as_str()) {
        Some("check") => check_table(&Ctx::new(256)),
        Some("batch") => run_batch(&args),
        Some("sample") => run_sample(&args),
        Some("orbit") => run_orbit(&args),
        Some("conv") => run_conv(&args),
        _ => usage(""),
    }
}
