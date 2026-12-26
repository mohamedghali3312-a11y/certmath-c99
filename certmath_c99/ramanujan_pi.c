#include <stdio.h>
#include <math.h>
#include <fenv.h>

#if defined(_MSC_VER)
  #define CERTMATH_EXPORT __declspec(dllexport)
#else
  #define CERTMATH_EXPORT __attribute__((visibility("default")))
  #pragma STDC FENV_ACCESS ON
#endif

typedef struct {
    double lo;
    double hi;
} CertInterval;

CERTMATH_EXPORT CertInterval certmath_pi_ramanujan(int terms) {
    if (terms < 1) terms = 1;
    if (terms > 10) terms = 10;

    const double C396_4 = 24591257856.0;
    double coeff_lo = 1.0, coeff_hi = 1.0;
    double sum_lo = 1103.0, sum_hi = 1103.0;
    double last_hi = 1103.0;

    for (int k = 0; k < terms - 1; ++k) {
        double dk = (double)k;
        double num = (4.0 * dk + 1.0) * (4.0 * dk + 2.0) * (4.0 * dk + 3.0) * (4.0 * dk + 4.0);
        double kp1 = dk + 1.0;
        double den = kp1 * kp1 * kp1 * kp1 * C396_4;

        fesetround(FE_DOWNWARD);
        coeff_lo = (coeff_lo * num) / den;
        double term_lo = coeff_lo * (1103.0 + 26390.0 * kp1);
        sum_lo += term_lo;

        fesetround(FE_UPWARD);
        coeff_hi = (coeff_hi * num) / den;
        double term_hi = coeff_hi * (1103.0 + 26390.0 * kp1);
        sum_hi += term_hi;
        last_hi = term_hi;
    }

    fesetround(FE_UPWARD);
    sum_hi += last_hi * 1e-7;
    double denom_hi = 2.0 * sqrt(2.0) * sum_hi;

    fesetround(FE_DOWNWARD);
    double denom_lo = 2.0 * sqrt(2.0) * sum_lo;
    double pi_lo = 9801.0 / denom_hi;

    fesetround(FE_UPWARD);
    double pi_hi = 9801.0 / denom_lo;

    fesetround(FE_TONEAREST);
    CertInterval out = { pi_lo, pi_hi };
    return out;
}

int main(void) {
    CertInterval res = certmath_pi_ramanujan(3);
    printf("Certified Pi Enclosure [lo, hi]: [%.17g, %.17g] (width=%.3e)\n",
           res.lo, res.hi, res.hi - res.lo);
    return 0;
}
