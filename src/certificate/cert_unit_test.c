/* Check interval primitives against 256-bit MPFR at endpoints and interior points. */
#define main cert_main
#include <stdint.h>
#include "cert_brackets.c"
#undef main
static uint64_t st = 88172645463325252ULL;
static double rnd(void) {
    st ^= st << 13;
    st ^= st >> 7;
    st ^= st << 17;
    return (st >> 11) * 0x1.0p-53;
}
static int exact_binom_ok(int n, int i, double p, double lo, double hi) {
    mpfr_t c, x, y;
    mpfr_inits2(256, c, x, y, (mpfr_ptr)0);
    mpfr_set_ui(x, n + 1, MPFR_RNDN);
    mpfr_lngamma(c, x, MPFR_RNDN);
    mpfr_set_ui(x, i + 1, MPFR_RNDN);
    mpfr_lngamma(y, x, MPFR_RNDN);
    mpfr_sub(c, c, y, MPFR_RNDN);
    mpfr_set_ui(x, n - i + 1, MPFR_RNDN);
    mpfr_lngamma(y, x, MPFR_RNDN);
    mpfr_sub(c, c, y, MPFR_RNDN);
    mpfr_set_d(x, p, MPFR_RNDN);
    mpfr_log(y, x, MPFR_RNDN);
    mpfr_mul_ui(y, y, i, MPFR_RNDN);
    mpfr_add(c, c, y, MPFR_RNDN);
    mpfr_set_d(x, -p, MPFR_RNDN);
    mpfr_log1p(y, x, MPFR_RNDN);
    mpfr_mul_ui(y, y, n - i, MPFR_RNDN);
    mpfr_add(c, c, y, MPFR_RNDN);
    mpfr_exp(c, c, MPFR_RNDN);
    int ok = mpfr_cmp_d(c, lo) >= 0 && mpfr_cmp_d(c, hi) <= 0;
    mpfr_clears(c, x, y, (mpfr_ptr)0);
    return ok;
}
static int exact_pois_ok(int i, double lam, double lo, double hi) {
    mpfr_t c, x, y;
    mpfr_inits2(256, c, x, y, (mpfr_ptr)0);
    mpfr_set_d(x, lam, MPFR_RNDN);
    mpfr_log(c, x, MPFR_RNDN);
    mpfr_mul_ui(c, c, i, MPFR_RNDN);
    mpfr_sub(c, c, x, MPFR_RNDN);
    mpfr_set_ui(x, i + 1, MPFR_RNDN);
    mpfr_lngamma(y, x, MPFR_RNDN);
    mpfr_sub(c, c, y, MPFR_RNDN);
    mpfr_exp(c, c, MPFR_RNDN);
    int ok = mpfr_cmp_d(c, lo) >= 0 && mpfr_cmp_d(c, hi) <= 0;
    mpfr_clears(c, x, y, (mpfr_ptr)0);
    return ok;
}
int main(void) {
    mp_init(1200);
    long checks = 0, fails = 0;
    double lo[1300], hi[1300];
    for (int t = 0; t < 400; t++) {
        int n = 1 + (int)(rnd() * 1000);
        double p = 1e-4 + rnd() * 0.98, w = (t % 3 == 0) ? 0 : rnd() * 1e-3 * p;
        double plo = p, phi = p + w;
        if (phi >= 1)
            phi = p;
        binom_pmf(n, plo, phi, 0, lo);
        binom_pmf(n, plo, phi, 1, hi);
        fesetround(FE_TONEAREST);
        for (int k = 0; k < 5; k++) {
            double pp = k == 0 ? plo : k == 1 ? phi : plo + (phi - plo) * rnd();
            for (int i = 0; i <= n; i += 1 + n / 60) {
                checks++;
                if (!exact_binom_ok(n, i, pp, lo[i], hi[i])) {
                    fails++;
                    if (fails < 5)
                        printf("binom FAIL n=%d i=%d p=%.17g\n", n, i, pp);
                }
            }
        }
    }
    for (int t = 0; t < 400; t++) {
        double lam = 0.01 + rnd() * 900, w = (t % 3 == 0) ? 0 : rnd() * 1e-6 * lam;
        int J = (int)(lam + 40 * sqrt(lam) + 50);
        if (J > 1250)
            J = 1250;
        pois_pmf(lam, lam + w, J, 0, lo);
        pois_pmf(lam, lam + w, J, 1, hi);
        fesetround(FE_TONEAREST);
        for (int k = 0; k < 4; k++) {
            double ll = k == 0 ? lam : k == 1 ? lam + w : lam + w * rnd();
            for (int i = 0; i <= J; i += 1 + J / 60) {
                checks++;
                if (!exact_pois_ok(i, ll, lo[i], hi[i])) {
                    fails++;
                    if (fails < 5)
                        printf("pois FAIL i=%d lam=%.17g\n", i, ll);
                }
            }
        }
    }
    for (int t = 0; t < 2000; t++) {
        double x = -745 * rnd() + (t % 2 ? 5 * rnd() : 0);
        double a = exp_lo(x), b = exp_hi(x);
        mpfr_t e;
        mpfr_init2(e, 256);
        mpfr_set_d(e, x, MPFR_RNDN);
        mpfr_exp(e, e, MPFR_RNDN);
        checks++;
        if (!(mpfr_cmp_d(e, a) >= 0 && mpfr_cmp_d(e, b) <= 0 && a <= b)) {
            fails++;
            printf("exp FAIL x=%.17g\n", x);
        }
        mpfr_clear(e);
    }
    printf("unit checks %ld failures %ld\n", checks, fails);
    return fails != 0;
}
