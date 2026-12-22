#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <fenv.h>

#ifdef _OPENMP
#include <omp.h>
#endif

#pragma STDC FENV_ACCESS ON

typedef struct { double lo; double hi; } Interval;
typedef struct { Interval re; Interval im; } CInterval;

static inline Interval iv_make(double lo, double hi) { Interval r = { lo, hi }; return r; }

static inline Interval iv_add(Interval a, Interval b) {
    Interval r;
    fesetround(FE_DOWNWARD); r.lo = a.lo + b.lo;
    fesetround(FE_UPWARD);   r.hi = a.hi + b.hi;
    fesetround(FE_TONEAREST);
    return r;
}

static inline Interval iv_sub(Interval a, Interval b) {
    Interval r;
    fesetround(FE_DOWNWARD); r.lo = a.lo - b.hi;
    fesetround(FE_UPWARD);   r.hi = a.hi - b.lo;
    fesetround(FE_TONEAREST);
    return r;
}

static inline Interval iv_mul(Interval a, Interval b) {
    double p_lo[4], p_hi[4];
    fesetround(FE_DOWNWARD);
    p_lo[0] = a.lo * b.lo; p_lo[1] = a.lo * b.hi;
    p_lo[2] = a.hi * b.lo; p_lo[3] = a.hi * b.hi;
    fesetround(FE_UPWARD);
    p_hi[0] = a.lo * b.lo; p_hi[1] = a.lo * b.hi;
    p_hi[2] = a.hi * b.lo; p_hi[3] = a.hi * b.hi;
    fesetround(FE_TONEAREST);
    double lo = p_lo[0], hi = p_hi[0];
    for (int i = 1; i < 4; ++i) {
        if (p_lo[i] < lo) lo = p_lo[i];
        if (p_hi[i] > hi) hi = p_hi[i];
    }
    return iv_make(lo, hi);
}

static inline double iv_abs_max(Interval a) {
    double al = fabs(a.lo), ah = fabs(a.hi);
    return (al > ah) ? al : ah;
}

static inline double iv_abs_min(Interval a) {
    if (a.lo <= 0.0 && a.hi >= 0.0) return 0.0;
    double al = fabs(a.lo), ah = fabs(a.hi);
    return (al < ah) ? al : ah;
}

static inline CInterval civ_add(CInterval a, CInterval b) {
    CInterval r = { iv_add(a.re, b.re), iv_add(a.im, b.im) };
    return r;
}

static inline CInterval civ_mul(CInterval a, CInterval b) {
    CInterval r;
    r.re = iv_sub(iv_mul(a.re, b.re), iv_mul(a.im, b.im));
    r.im = iv_add(iv_mul(a.re, b.im), iv_mul(a.im, b.re));
    return r;
}

static inline double civ_abs_hi(CInterval z) {
    double rx = iv_abs_max(z.re), ix = iv_abs_max(z.im);
    fesetround(FE_UPWARD);
    double res = hypot(rx, ix);
    res = nextafter(res, INFINITY);
    fesetround(FE_TONEAREST);
    return res;
}

static inline double civ_abs_lo(CInterval z) {
    double rn = iv_abs_min(z.re), in = iv_abs_min(z.im);
    fesetround(FE_DOWNWARD);
    double res = sqrt(rn * rn + in * in);
    res = nextafter(res, -INFINITY);
    fesetround(FE_TONEAREST);
    return (res > 0.0) ? res : 0.0;
}

int solve_aberth_c99(const double *P_in, int deg, double *out_re, double *out_im, int max_iter, double tol) {
    if (deg <= 0 || fabs(P_in[0]) < 1e-300) return -1;
    double *P = (double *)malloc((size_t)(deg + 1) * sizeof(double));
    if (!P) return -1;
    for (int k = 0; k <= deg; ++k) P[k] = P_in[k] / P_in[0];

    double rho = 1.0;
    if (fabs(P[deg]) > 0.0) {
        rho = pow(fabs(P[deg]), 1.0 / (double)deg);
        if (!isfinite(rho) || rho <= 0.0) rho = 1.0;
    }
    double rho_pow = 1.0;
    for (int k = 0; k <= deg; ++k) {
        P[k] /= rho_pow;
        rho_pow *= rho;
    }

    const double pi2 = 6.28318530717958647692;
    for (int j = 0; j < deg; ++j) {
        double r = 0.85 + 0.3 * ((double)((j * 7) % 11) / 11.0);
        double theta = pi2 * ((double)j + 0.137) / (double)deg;
        out_re[j] = r * cos(theta);
        out_im[j] = r * sin(theta);
    }

    double *step_re = (double *)malloc((size_t)deg * sizeof(double));
    double *step_im = (double *)malloc((size_t)deg * sizeof(double));
    if (!step_re || !step_im) { free(P); free(step_re); free(step_im); return -1; }

    int iter = 0;
    for (iter = 0; iter < max_iter; ++iter) {
        double max_step = 0.0;
        #pragma omp parallel for reduction(max:max_step) schedule(static)
        for (int j = 0; j < deg; ++j) {
            double zr = out_re[j], zi = out_im[j];
            double pr = P[0], pi_v = 0.0, dpr = 0.0, dpi = 0.0;
            for (int k = 1; k <= deg; ++k) {
                double ndpr = dpr * zr - dpi * zi + pr;
                double ndpi = dpr * zi + dpi * zr + pi_v;
                dpr = ndpr; dpi = ndpi;
                double npr = pr * zr - pi_v * zi + P[k];
                double npi = pr * zi + pi_v * zr;
                pr = npr; pi_v = npi;
            }
            double dp_norm2 = dpr * dpr + dpi * dpi;
            if (dp_norm2 < 1e-60) {
                step_re[j] = 1e-7 * cos((double)(j + iter));
                step_im[j] = 1e-7 * sin((double)(j + iter));
                continue;
            }
            double wr = (pr * dpr + pi_v * dpi) / dp_norm2;
            double wi = (pi_v * dpr - pr * dpi) / dp_norm2;
            double sr = 0.0, si = 0.0;
            for (int k = 0; k < deg; ++k) {
                if (k == j) continue;
                double dr = zr - out_re[k], di = zi - out_im[k];
                double d2 = dr * dr + di * di;
                if (d2 > 1e-60) { sr += dr / d2; si -= di / d2; }
            }
            double denom_r = 1.0 - (wr * sr - wi * si);
            double denom_i = -(wr * si + wi * sr);
            double den_norm2 = denom_r * denom_r + denom_i * denom_i;
            if (den_norm2 < 1e-60) {
                step_re[j] = wr; step_im[j] = wi;
            } else {
                step_re[j] = (wr * denom_r + wi * denom_i) / den_norm2;
                step_im[j] = (wi * denom_r - wr * denom_i) / den_norm2;
            }
            double st = hypot(step_re[j], step_im[j]);
            if (st > max_step) max_step = st;
        }
        for (int j = 0; j < deg; ++j) {
            out_re[j] -= step_re[j];
            out_im[j] -= step_im[j];
        }
        if (max_step < tol) { ++iter; break; }
    }

    for (int j = 0; j < deg; ++j) {
        out_re[j] *= rho;
        out_im[j] *= rho;
    }
    free(P); free(step_re); free(step_im);
    return iter;
}

int certify_root_disks(const double *P, int deg, const double *z_re, const double *z_im, double *out_radii) {
    int all_disjoint = 1;
    #pragma omp parallel for schedule(static)
    for (int j = 0; j < deg; ++j) {
        CInterval z = { iv_make(z_re[j], z_re[j]), iv_make(z_im[j], z_im[j]) };
        CInterval p = { iv_make(P[0], P[0]), iv_make(0.0, 0.0) };
        CInterval dp = { iv_make(0.0, 0.0), iv_make(0.0, 0.0) };
        for (int k = 1; k <= deg; ++k) {
            dp = civ_add(civ_mul(dp, z), p);
            CInterval ck = { iv_make(P[k], P[k]), iv_make(0.0, 0.0) };
            p = civ_add(civ_mul(p, z), ck);
        }
        double p_hi = civ_abs_hi(p);
        double dp_lo = civ_abs_lo(dp);
        fesetround(FE_UPWARD);
        if (dp_lo <= 0.0) {
            out_radii[j] = INFINITY;
        } else {
            out_radii[j] = ((double)deg * p_hi) / dp_lo;
            out_radii[j] = nextafter(out_radii[j], INFINITY);
        }
        fesetround(FE_TONEAREST);
    }

    for (int i = 0; i < deg; ++i) {
        if (!isfinite(out_radii[i])) { all_disjoint = 0; continue; }
        for (int j = i + 1; j < deg; ++j) {
            if (!isfinite(out_radii[j])) { all_disjoint = 0; continue; }
            fesetround(FE_DOWNWARD);
            double dist_lo = hypot(z_re[i] - z_re[j], z_im[i] - z_im[j]);
            fesetround(FE_UPWARD);
            double sum_r = out_radii[i] + out_radii[j];
            fesetround(FE_TONEAREST);
            if (dist_lo <= sum_r) all_disjoint = 0;
        }
    }
    return all_disjoint;
}
