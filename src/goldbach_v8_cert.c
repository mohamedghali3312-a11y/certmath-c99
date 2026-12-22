#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>

#ifdef _OPENMP
#include <omp.h>
#endif

/* Parallel segmented sieve & Goldbach partition certificate on [N_start, N_end] */
uint64_t certify_goldbach_range(uint64_t n_start, uint64_t n_end, uint64_t *first_counterexample) {
    if (n_start < 4) n_start = 4;
    if (n_start % 2 != 0) n_start++;
    if (n_end < n_start) return 0;

    uint64_t limit = n_end;
    uint8_t *is_prime = (uint8_t *)malloc((size_t)(limit + 1));
    if (!is_prime) return 0;

    for (uint64_t i = 0; i <= limit; ++i) is_prime[i] = 1;
    is_prime[0] = 0;
    if (limit >= 1) is_prime[1] = 0;

    uint64_t sq = (uint64_t)sqrt((double)limit);
    for (uint64_t p = 2; p <= sq; ++p) {
        if (is_prime[p]) {
            for (uint64_t m = p * p; m <= limit; m += p) {
                is_prime[m] = 0;
            }
        }
    }

    uint64_t verified_count = 0;
    uint64_t fail_n = 0;

    #pragma omp parallel for reduction(+:verified_count) schedule(dynamic, 256)
    for (uint64_t n = n_start; n <= n_end; n += 2) {
        int found = 0;
        for (uint64_t p = 2; p <= n / 2; ++p) {
            if (is_prime[p] && is_prime[n - p]) {
                found = 1;
                break;
            }
        }
        if (found) {
            verified_count++;
        } else {
            #pragma omp critical
            {
                if (fail_n == 0 || n < fail_n) fail_n = n;
            }
        }
    }

    if (first_counterexample) *first_counterexample = fail_n;
    free(is_prime);
    return verified_count;
}
