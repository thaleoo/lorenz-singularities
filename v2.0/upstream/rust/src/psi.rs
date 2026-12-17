//! Psi series of Viswanath & Sahutoglu (2009), eq. (1.2) and (3.5)-(3.8):
//!   x = sum_{m>=-1} P_m(w) tau^m,  y = sum_{m>=-2} Q_m(w) tau^m,  z = sum R_m(w) tau^m,
//! with tau = t - t0, w = eta + C, eta = log(b tau), |b| = 1.
//! Coefficients are polynomials in w (Vec, lowest degree first). This is the
//! solution with P_{-1} = +2i; the other one flips the signs of all P and Q.
//! X_0 and X_2 (where the constants C and D enter) are taken from Table 1 of
//! the paper, so C and D follow the paper's normalization.
use crate::taylor::Ctx;
use rug::{Complex, Float};

pub type Poly = Vec<Complex>;

fn padd(ctx: &Ctx, a: &Poly, b: &Poly) -> Poly {
    let n = a.len().max(b.len());
    (0..n)
        .map(|k| {
            let mut s = ctx.zero();
            if k < a.len() {
                s += &a[k];
            }
            if k < b.len() {
                s += &b[k];
            }
            s
        })
        .collect()
}
fn pscale(ctx: &Ctx, a: &Poly, s: &Complex) -> Poly {
    a.iter().map(|c| Complex::with_val(ctx.prec, c * s)).collect()
}
fn pmul(ctx: &Ctx, a: &Poly, b: &Poly) -> Poly {
    if a.is_empty() || b.is_empty() {
        return vec![];
    }
    let mut r = vec![ctx.zero(); a.len() + b.len() - 1];
    for (i, ai) in a.iter().enumerate() {
        for (j, bj) in b.iter().enumerate() {
            r[i + j] += Complex::with_val(ctx.prec, ai * bj);
        }
    }
    r
}
fn pderiv(ctx: &Ctx, a: &Poly) -> Poly {
    (1..a.len()).map(|k| Complex::with_val(ctx.prec, &a[k] * k as u32)).collect()
}
pub fn peval(ctx: &Ctx, a: &Poly, w: &Complex) -> Complex {
    let mut acc = ctx.zero();
    for c in a.iter().rev() {
        acc *= w;
        acc += c;
    }
    acc
}
fn trim(mut a: Poly) -> Poly {
    while a.len() > 1 && a.last().unwrap().is_zero() {
        a.pop();
    }
    a
}

/// Rational times i^k as a complex number.
fn q(ctx: &Ctx, num: i64, den: i64, imag: bool) -> Complex {
    let f = Float::with_val(ctx.prec, num) / Float::with_val(ctx.prec, den);
    if imag {
        Complex::with_val(ctx.prec, (0, f))
    } else {
        Complex::with_val(ctx.prec, (f, 0))
    }
}

type M3 = [[Complex; 3]; 3];

fn a_m(ctx: &Ctx, m: i64) -> M3 {
    let mm = ctx.c(m as f64);
    [
        [ctx.c(-(m as f64) - 1.0), ctx.c(10.0), ctx.zero()],
        [q(ctx, 1, 5, false), Complex::with_val(ctx.prec, -&mm), q(ctx, -2, 1, true)],
        [q(ctx, -1, 5, true), q(ctx, 2, 1, true), Complex::with_val(ctx.prec, -&mm)],
    ]
}

fn inv3(ctx: &Ctx, a: &M3) -> M3 {
    let p = ctx.prec;
    let cof = |i: usize, j: usize| {
        let (r0, r1) = ((i + 1) % 3, (i + 2) % 3);
        let (c0, c1) = ((j + 1) % 3, (j + 2) % 3);
        Complex::with_val(p, &a[r0][c0] * &a[r1][c1]) - Complex::with_val(p, &a[r0][c1] * &a[r1][c0])
    };
    let mut det = ctx.zero();
    for j in 0..3 {
        det += Complex::with_val(p, &a[0][j] * &cof(0, j));
    }
    let mut r: M3 = std::array::from_fn(|_| std::array::from_fn(|_| ctx.zero()));
    for i in 0..3 {
        for j in 0..3 {
            r[j][i] = Complex::with_val(p, &cof(i, j) / &det);
        }
    }
    r
}

fn matvec(ctx: &Ctx, a: &M3, v: &[Poly; 3]) -> [Poly; 3] {
    std::array::from_fn(|i| {
        let mut s: Poly = vec![];
        for j in 0..3 {
            s = padd(ctx, &s, &pscale(ctx, &v[j], &a[i][j]));
        }
        s
    })
}

pub struct Psi {
    /// p[m+1] = P_m, qq[m+2] = Q_m, r[m+2] = R_m
    pub p: Vec<Poly>,
    pub qq: Vec<Poly>,
    pub r: Vec<Poly>,
}

impl Psi {
    pub fn pm(&self, m: i64) -> &Poly {
        &self.p[(m + 1) as usize]
    }
    pub fn qm(&self, m: i64) -> &Poly {
        &self.qq[(m + 2) as usize]
    }
    pub fn rm(&self, m: i64) -> &Poly {
        &self.r[(m + 2) as usize]
    }

    /// F_m of eq. (3.6), needs P_j for j <= m and Q, R up to m-1.
    pub fn f_m(&self, ctx: &Ctx, m: i64) -> [Poly; 3] {
        let f0 = pscale(ctx, self.pm(m), &ctx.c(-10.0));
        let mut f1 = padd(ctx, &pscale(ctx, self.pm(m - 1), &ctx.c(28.0)), &pscale(ctx, self.qm(m - 1), &ctx.c(-1.0)));
        let mut f2 = pscale(ctx, self.rm(m - 1), &Complex::with_val(ctx.prec, -&ctx.beta));
        for j in 0..=m {
            let pr = pmul(ctx, self.pm(j), self.rm(m - j - 1));
            f1 = padd(ctx, &f1, &pscale(ctx, &pr, &ctx.c(-1.0)));
            let pq = pmul(ctx, self.pm(j), self.qm(m - j - 1));
            f2 = padd(ctx, &f2, &pq);
        }
        [trim(f0), trim(f1), trim(f2)]
    }

    /// Build the series up to X_mmax (i.e. P up to mmax+1, Q and R up to mmax).
    pub fn new(ctx: &Ctx, d: &Complex, mmax: i64) -> Psi {
        let i = |n, dd| q(ctx, n, dd, true);
        let r = |n, dd| q(ctx, n, dd, false);
        let mut s = Psi {
            p: vec![vec![i(2, 1)], vec![i(71, 9)], vec![ctx.zero(), i(-9880, 81)]],
            qq: vec![vec![i(-1, 5)], vec![i(2, 1)], vec![i(-349, 81), i(-988, 81)]],
            r: vec![vec![r(-1, 5)], vec![r(17, 9)], vec![r(1385, 54), r(-988, 81)]],
        };
        let iv = Complex::with_val(ctx.prec, (0, 1));
        for m in 1..=mmax {
            let x: [Poly; 3] = if m == 2 {
                // X_2 holds the free constant D; taken from Table 1.
                let id = Complex::with_val(ctx.prec, d * &iv);
                let p3 = vec![id.clone(), i(-96356411, 6561), i(-2736760, 6561)];
                let mut q2 = vec![Complex::with_val(ctx.prec, &id * 3u32) / 10u32, i(-167831753, 65610), i(-273676, 2187)];
                q2[0] += i(-477319147, 131220);
                let mut r2 = vec![Complex::with_val(ctx.prec, -d) / 5u32, r(-58846039, 32805), r(-1444456, 2187)];
                r2[0] += r(138959125, 17496);
                [trim(p3), trim(q2), trim(r2)]
            } else {
                // X_m' = A_m X_m + F_m has the polynomial solution
                // X_m = -sum_k A_m^-(k+1) F_m^(k).
                let f = s.f_m(ctx, m);
                let ainv = inv3(ctx, &a_m(ctx, m));
                let deg = f.iter().map(|v| v.len()).max().unwrap_or(0);
                let mut der = f.clone();
                let mut pw = ainv.clone();
                let mut x: [Poly; 3] = [vec![], vec![], vec![]];
                for _ in 0..deg {
                    let t = matvec(ctx, &pw, &der);
                    for k in 0..3 {
                        x[k] = padd(ctx, &x[k], &pscale(ctx, &t[k], &ctx.c(-1.0)));
                    }
                    der = std::array::from_fn(|k| pderiv(ctx, &der[k]));
                    pw = mat_mul(ctx, &pw, &ainv);
                }
                [trim(x[0].clone()), trim(x[1].clone()), trim(x[2].clone())]
            };
            let [a, b, c] = x;
            s.p.push(a);
            s.qq.push(b);
            s.r.push(c);
        }
        s
    }

    /// Largest coefficient of X_m' - A_m X_m - F_m. Used to check X_2 from the table.
    pub fn residual(&self, ctx: &Ctx, m: i64) -> f64 {
        let x = [self.pm(m + 1).clone(), self.qm(m).clone(), self.rm(m).clone()];
        let ax = matvec(ctx, &a_m(ctx, m), &x);
        let f = self.f_m(ctx, m);
        let mut worst: f64 = 0.0;
        for k in 0..3 {
            let lhs = pderiv(ctx, &x[k]);
            let rhs = padd(ctx, &ax[k], &f[k]);
            let diff = padd(ctx, &lhs, &pscale(ctx, &rhs, &ctx.c(-1.0)));
            for c in diff {
                worst = worst.max(Float::with_val(ctx.prec, c.abs_ref()).to_f64());
            }
        }
        worst
    }

    /// Evaluate (x, y, z) at tau with w = log(b tau) + C, summing m <= mmax.
    pub fn eval(&self, ctx: &Ctx, tau: &Complex, w: &Complex, mmax: i64) -> [Complex; 3] {
        let mut out = [ctx.zero(), ctx.zero(), ctx.zero()];
        let inv = Complex::with_val(ctx.prec, tau.recip_ref());
        let mut tp = Complex::with_val(ctx.prec, &inv * &inv); // tau^-2
        for m in -2..=mmax {
            if m >= -1 {
                out[0] += Complex::with_val(ctx.prec, &peval(ctx, self.pm(m), w) * &tp);
            }
            out[1] += Complex::with_val(ctx.prec, &peval(ctx, self.qm(m), w) * &tp);
            out[2] += Complex::with_val(ctx.prec, &peval(ctx, self.rm(m), w) * &tp);
            tp *= tau;
        }
        out
    }
}

fn mat_mul(ctx: &Ctx, a: &M3, b: &M3) -> M3 {
    std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            let mut s = ctx.zero();
            for k in 0..3 {
                s += Complex::with_val(ctx.prec, &a[i][k] * &b[k][j]);
            }
            s
        })
    })
}
