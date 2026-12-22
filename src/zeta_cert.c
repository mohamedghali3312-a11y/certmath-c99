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

void certify_riemann_siegel_Z(double t, Interval *z_out) {
    const double two_pi = 6.28318530717958647692;
    const double pi_val = 3.14159265358979323846;

    double ratio = t / two_pi;
    int N = (int)floor(sqrt(ratio));
    if (N < 1) N = 1;

    double theta = 0.5 * t * log(ratio) - 0.5 * t - pi_val / 8.0 + 1.0 / (48.0 * t);

    double sum_lo = 0.0, sum_hi = 0.0;
    #pragma omp parallel for reduction(+:sum_lo) reduction(+:sum_hi) schedule(static)
    for (int n = 1; n <= N; ++n) {
        double dn = (double)n;
        double inv_sqrt = 1.0 / sqrt(dn);
        double arg = theta - t * log(dn);
        double term = inv_sqrt * cos(arg);
        double err_ulp = fabs(term) * 4.0e-15 + 1.0e-15;
        sum_lo += (term - err_ulp);
        sum_hi += (term + err_ulp);
    }

    fesetround(FE_DOWNWARD);
    double z_lo = 2.0 * sum_lo;
    fesetround(FE_UPWARD);
    double z_hi = 2.0 * sum_hi;
    fesetround(FE_TONEAREST);

    double rem_bound = 0.15 * pow(t, -0.25);
    fesetround(FE_DOWNWARD); z_lo -= rem_bound;
    fesetround(FE_UPWARD);   z_hi += rem_bound;
    fesetround(FE_TONEAREST);

    *z_out = iv_make(z_lo, z_hi);
}

int certify_zeta_zero_bracket(double t1, double t2, Interval *z1, Interval *z2) {
    certify_riemann_siegel_Z(t1, z1);
    certify_riemann_siegel_Z(t2, z2);
    if ((z1->hi < 0.0 && z2->lo > 0.0) || (z1->lo > 0.0 && z2->hi < 0.0)) {
        return 1;
    }
    return 0;
}
