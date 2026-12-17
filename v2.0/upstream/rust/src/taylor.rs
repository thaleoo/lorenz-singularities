//! Taylor series of the Lorenz system (sigma=10, rho=28, beta=8/3) in arbitrary
//! precision, with complex time allowed. The recursion is exact because the
//! vector field is quadratic.
use rug::{Assign, Complex, Float};

pub struct Ctx {
    pub prec: u32,
    pub beta: Complex, // 8/3
}

impl Ctx {
    pub fn new(prec: u32) -> Self {
        let b = Float::with_val(prec, 8) / 3u32;
        Ctx { prec, beta: Complex::with_val(prec, (b, 0)) }
    }
    pub fn c(&self, re: f64) -> Complex {
        Complex::with_val(self.prec, (re, 0))
    }
    pub fn zero(&self) -> Complex {
        Complex::new(self.prec)
    }
}

pub type State = [Complex; 3];

/// Taylor coefficients x_k, y_k, z_k for k = 0..=n around a point with value s0.
pub fn lorenz_coeffs(ctx: &Ctx, s0: &State, n: usize) -> [Vec<Complex>; 3] {
    let mut x = Vec::with_capacity(n + 1);
    let mut y = Vec::with_capacity(n + 1);
    let mut z = Vec::with_capacity(n + 1);
    x.push(s0[0].clone());
    y.push(s0[1].clone());
    z.push(s0[2].clone());
    let mut sxz = ctx.zero();
    let mut sxy = ctx.zero();
    let mut tmp = ctx.zero();
    for k in 0..n {
        sxz.assign(0);
        sxy.assign(0);
        for j in 0..=k {
            tmp.assign(&x[j] * &z[k - j]);
            sxz += &tmp;
            tmp.assign(&x[j] * &y[k - j]);
            sxy += &tmp;
        }
        let kp1 = (k + 1) as u32;
        let mut xn = Complex::with_val(ctx.prec, &y[k] - &x[k]);
        xn *= 10u32;
        xn /= kp1;
        let mut yn = Complex::with_val(ctx.prec, &x[k] * 28u32);
        yn -= &y[k];
        yn -= &sxz;
        yn /= kp1;
        let mut zn = Complex::with_val(ctx.prec, &z[k] * &ctx.beta);
        zn = Complex::with_val(ctx.prec, &sxy - &zn);
        zn /= kp1;
        x.push(xn);
        y.push(yn);
        z.push(zn);
    }
    [x, y, z]
}

/// Taylor coefficients of one column (u,v,w) of the variational equation along
/// the base series `b`.
pub fn var_coeffs(ctx: &Ctx, b: &[Vec<Complex>; 3], v0: &State, n: usize) -> [Vec<Complex>; 3] {
    let (x, y, z) = (&b[0], &b[1], &b[2]);
    let mut u = vec![v0[0].clone()];
    let mut v = vec![v0[1].clone()];
    let mut w = vec![v0[2].clone()];
    let mut s1 = ctx.zero();
    let mut s2 = ctx.zero();
    let mut tmp = ctx.zero();
    for k in 0..n {
        s1.assign(0);
        s2.assign(0);
        for j in 0..=k {
            tmp.assign(&x[j] * &w[k - j]);
            s1 += &tmp;
            tmp.assign(&u[j] * &z[k - j]);
            s1 += &tmp;
            tmp.assign(&x[j] * &v[k - j]);
            s2 += &tmp;
            tmp.assign(&u[j] * &y[k - j]);
            s2 += &tmp;
        }
        let kp1 = (k + 1) as u32;
        let mut un = Complex::with_val(ctx.prec, &v[k] - &u[k]);
        un *= 10u32;
        un /= kp1;
        let mut vn = Complex::with_val(ctx.prec, &u[k] * 28u32);
        vn -= &v[k];
        vn -= &s1;
        vn /= kp1;
        let mut wn = Complex::with_val(ctx.prec, &w[k] * &ctx.beta);
        wn = Complex::with_val(ctx.prec, &s2 - &wn);
        wn /= kp1;
        u.push(un);
        v.push(vn);
        w.push(wn);
    }
    [u, v, w]
}

/// Horner evaluation of sum c_k h^k.
pub fn eval(ctx: &Ctx, c: &[Complex], h: &Complex) -> Complex {
    let mut acc = ctx.zero();
    for ck in c.iter().rev() {
        acc *= h;
        acc += ck;
    }
    acc
}

/// ln|c| as f64, computed in MPFR so that it works for huge or tiny values.
pub fn ln_abs(c: &Complex) -> f64 {
    let a = Float::with_val(c.prec().0, c.abs_ref());
    if a.is_zero() {
        f64::NEG_INFINITY
    } else {
        a.ln().to_f64()
    }
}

/// Lorenz vector field at a state.
pub fn vector_field(ctx: &Ctx, s: &State) -> State {
    let p = ctx.prec;
    let mut fx = Complex::with_val(p, &s[1] - &s[0]);
    fx *= 10u32;
    let mut fy = Complex::with_val(p, &s[0] * 28u32);
    fy -= &s[1];
    fy -= Complex::with_val(p, &s[0] * &s[2]);
    let mut fz = Complex::with_val(p, &s[0] * &s[1]);
    fz -= Complex::with_val(p, &s[2] * &ctx.beta);
    [fx, fy, fz]
}
