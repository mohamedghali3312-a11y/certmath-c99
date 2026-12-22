#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <fenv.h>

#ifdef _OPENMP
#include <omp.h>
#endif

#pragma STDC FENV_ACCESS ON

typedef struct { double lo; double hi; } Interval;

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

static inline void two_sum(double a, double b, double *x, double *y) {
    *x = a + b;
    double z = *x - a;
    *y = (a - (*x - z)) + (b - z);
}

static inline void two_prod(double a, double b, double *x, double *y) {
    *x = a * b;
    const double c = 134217729.0;
    double ac = c * a, a_hi = ac - (ac - a), a_lo = a - a_hi;
    double bc = c * b, b_hi = bc - (bc - b), b_lo = b - b_hi;
    *y = a_lo * b_lo - (((*x - a_hi * b_hi) - a_lo * b_hi) - a_hi * b_lo);
}

static double dot_compensated(const double *a, const double *b, int n, double c_init) {
    double s = c_init, e = 0.0;
    for (int i = 0; i < n; ++i) {
        double p, ep, ns, es;
        two_prod(a[i], b[i], &p, &ep);
        two_sum(s, p, &ns, &es);
        s = ns;
        e += ep + es;
    }
    return s + e;
}

static int approx_inverse(const double *A, double *R, int n) {
    double *M = (double *)malloc((size_t)n * (size_t)(2 * n) * sizeof(double));
    if (!M) return -1;
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            M[i * 2 * n + j] = A[i * n + j];
            M[i * 2 * n + (n + j)] = (i == j) ? 1.0 : 0.0;
        }
    }
    for (int k = 0; k < n; ++k) {
        int piv = k;
        double max_v = fabs(M[k * 2 * n + k]);
        for (int i = k + 1; i < n; ++i) {
            double v = fabs(M[i * 2 * n + k]);
            if (v > max_v) { max_v = v; piv = i; }
        }
        if (max_v < 1e-300) { free(M); return -1; }
        if (piv != k) {
            for (int j = 0; j < 2 * n; ++j) {
                double tmp = M[k * 2 * n + j];
                M[k * 2 * n + j] = M[piv * 2 * n + j];
                M[piv * 2 * n + j] = tmp;
            }
        }
        double diag = M[k * 2 * n + k];
        for (int j = 0; j < 2 * n; ++j) M[k * 2 * n + j] /= diag;
        for (int i = 0; i < n; ++i) {
            if (i == k) continue;
            double f = M[i * 2 * n + k];
            for (int j = 0; j < 2 * n; ++j) M[i * 2 * n + j] -= f * M[k * 2 * n + j];
        }
    }
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            R[i * n + j] = M[i * 2 * n + (n + j)];
    free(M);
    return 0;
}

int solve_and_certify_linear(const double *A, const double *b, int n, Interval *x_cert) {
    double *R = (double *)malloc((size_t)n * (size_t)n * sizeof(double));
    double *x = (double *)calloc((size_t)n, sizeof(double));
    double *res = (double *)malloc((size_t)n * sizeof(double));
    if (!R || !x || !res) { free(R); free(x); free(res); return 0; }

    if (approx_inverse(A, R, n) != 0) { free(R); free(x); free(res); return 0; }

    for (int i = 0; i < n; ++i) x[i] = dot_compensated(&R[i * n], b, n, 0.0);
    for (int it = 0; it < 5; ++it) {
        for (int i = 0; i < n; ++i) res[i] = dot_compensated(&A[i * n], x, n, -b[i]);
        for (int i = 0; i < n; ++i) x[i] -= dot_compensated(&R[i * n], res, n, 0.0);
    }

    Interval *z_iv = (Interval *)malloc((size_t)n * sizeof(Interval));
    Interval *r_iv = (Interval *)malloc((size_t)n * sizeof(Interval));
    for (int i = 0; i < n; ++i) {
        Interval acc = iv_make(b[i], b[i]);
        for (int j = 0; j < n; ++j)
            acc = iv_sub(acc, iv_mul(iv_make(A[i * n + j], A[i * n + j]), iv_make(x[j], x[j])));
        r_iv[i] = acc;
    }
    for (int i = 0; i < n; ++i) {
        Interval acc = iv_make(0.0, 0.0);
        for (int j = 0; j < n; ++j)
            acc = iv_add(acc, iv_mul(iv_make(R[i * n + j], R[i * n + j]), r_iv[j]));
        z_iv[i] = acc;
    }

    double c_norm_inf = 0.0;
    for (int i = 0; i < n; ++i) {
        double row_sum = 0.0;
        for (int j = 0; j < n; ++j) {
            Interval acc = iv_make((i == j) ? 1.0 : 0.0, (i == j) ? 1.0 : 0.0);
            for (int k = 0; k < n; ++k)
                acc = iv_sub(acc, iv_mul(iv_make(R[i * n + k], R[i * n + k]), iv_make(A[k * n + j], A[k * n + j])));
            fesetround(FE_UPWARD);
            row_sum += iv_abs_max(acc);
            fesetround(FE_TONEAREST);
        }
        if (row_sum > c_norm_inf) c_norm_inf = row_sum;
    }

    int certified = 0;
    if (c_norm_inf < 0.99) {
        double z_norm = 0.0;
        for (int i = 0; i < n; ++i) {
            double v = iv_abs_max(z_iv[i]);
            if (v > z_norm) z_norm = v;
        }
        fesetround(FE_UPWARD);
        double rad = (z_norm / (1.0 - c_norm_inf)) * 1.05 + 1e-16;
        rad = nextafter(rad, INFINITY);
        fesetround(FE_TONEAREST);

        for (int i = 0; i < n; ++i) {
            fesetround(FE_DOWNWARD); double lo = x[i] - rad;
            fesetround(FE_UPWARD);   double hi = x[i] + rad;
            fesetround(FE_TONEAREST);
            x_cert[i] = iv_make(lo, hi);
        }
        certified = 1;
    }

    free(R); free(x); free(res); free(z_iv); free(r_iv);
    return certified;
}
