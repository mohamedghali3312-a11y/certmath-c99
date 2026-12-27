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

static double eval_rr_cf_directed(double q, int N, int round_mode) {
    fesetround(round_mode);
    double acc = 1.0;
    for (int k = N; k >= 1; --k) {
        double q_pow = pow(q, (double)k);
        int inv_mode = (round_mode == FE_DOWNWARD) ? FE_UPWARD : FE_DOWNWARD;
        fesetround(inv_mode);
        double denom = 1.0 + (q_pow / acc);
        fesetround(round_mode);
        acc = 1.0 / denom;
    }
    return acc;
}

CERTMATH_EXPORT CertInterval certmath_rr_continued_fraction(double q, int M) {
    if (q <= 0.0 || q >= 1.0) {
        CertInterval err = { NAN, NAN };
        return err;
    }
    if (M < 2) M = 2;
    if (M > 30) M = 30;

    /* N impair -> borne inférieure ; N pair -> borne supérieure */
    double lo = eval_rr_cf_directed(q, 2 * M + 1, FE_DOWNWARD);
    double hi = eval_rr_cf_directed(q, 2 * M,     FE_UPWARD);

    fesetround(FE_TONEAREST);
    CertInterval out = { lo, hi };
    return out;
}

int main(void) {
    CertInterval res = certmath_rr_continued_fraction(0.5, 12);
    printf("Rogers-Ramanujan Continued Fraction K(1/2): [%.17g, %.17g] (width=%.3e)\n",
           res.lo, res.hi, res.hi - res.lo);
    return 0;
}
