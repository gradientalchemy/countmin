/*
 * Directed-rounding enclosure of L_N <= UE <= U_SK <= U_CMS (Supplement S7–S8).
 * Decimal inputs are exact GMP rationals; MPFR bounds transcendental evaluations.
 * The integration time is tau = d(1-beta)Lambda * u. Time monotonicity permits
 * shorter lower steps and longer upper steps. See ROUNDING.md for build requirements.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <fenv.h>
#include <gmp.h>
#include <mpfr.h>
#pragma STDC FENV_ACCESS ON

#define THR 1e-30
#define PREC 128
#define REQUIRE(cond, msg)                                                                              \
    do {                                                                                                \
        if (!(cond)) {                                                                                  \
            fprintf(stderr, "PRECONDITION FAILED: %s\n", msg);                                          \
            exit(3);                                                                                    \
        }                                                                                               \
    } while (0)
static void DN(void) {
    REQUIRE(fesetround(FE_DOWNWARD) == 0 && fegetround() == FE_DOWNWARD, "fesetround(FE_DOWNWARD)");
}
static void UP(void) {
    REQUIRE(fesetround(FE_UPWARD) == 0 && fegetround() == FE_UPWARD, "fesetround(FE_UPWARD)");
}
static mpfr_t A_, B_, C_, D_;
static mpfr_t *LGlo, *LGhi;
static int LGn = -1; /* bounds on lngamma(n+1) = ln n! */
static int saved_mode;
static void mp_enter(void) {
    saved_mode = fegetround();
    REQUIRE(fesetround(FE_TONEAREST) == 0, "fesetround(FE_TONEAREST)");
}
static void mp_leave(void) { REQUIRE(fesetround(saved_mode) == 0, "fesetround(restore)"); }
static void mp_init(int nmax) {
    mpfr_inits2(PREC, A_, B_, C_, D_, (mpfr_ptr)0);
    LGn = nmax;
    LGlo = malloc(sizeof(mpfr_t) * (nmax + 1));
    LGhi = malloc(sizeof(mpfr_t) * (nmax + 1));
    for (int n = 0; n <= nmax; n++) {
        mpfr_init2(LGlo[n], PREC);
        mpfr_init2(LGhi[n], PREC);
        mpfr_set_ui(A_, (unsigned long)n + 1, MPFR_RNDN); /* exact */
        mpfr_lngamma(LGlo[n], A_, MPFR_RNDD);
        mpfr_lngamma(LGhi[n], A_, MPFR_RNDU);
    }
}
/* rigorous exp of an exact double argument, result rounded down / up to double */
static double exp_lo(double x) {
    mp_enter();
    mpfr_set_d(A_, x, MPFR_RNDN);
    mpfr_exp(B_, A_, MPFR_RNDD);
    double v = mpfr_get_d(B_, MPFR_RNDD);
    mp_leave();
    return v;
}
static double exp_hi(double x) {
    mp_enter();
    mpfr_set_d(A_, x, MPFR_RNDN);
    mpfr_exp(B_, A_, MPFR_RNDU);
    double v = mpfr_get_d(B_, MPFR_RNDU);
    mp_leave();
    return v;
}
/* rigorous bounds for C(n,i) p^i (1-p)^(n-i) over p in [plo,phi] (0<plo<=phi<1) */
static double binom_anchor(int n, int i, double plo, double phi, int hi) {
    REQUIRE(0 <= i && i <= n && n <= LGn, "binom_anchor index within lngamma table");
    REQUIRE(0 < plo && plo <= phi && phi < 1, "binom_anchor 0 < p_lo <= p_hi < 1");
    mp_enter();
    mpfr_rnd_t r = hi ? MPFR_RNDU : MPFR_RNDD;
    if (hi) {
        mpfr_sub(A_, LGhi[n], LGlo[i], r);
        mpfr_sub(A_, A_, LGlo[n - i], r);
    } else {
        mpfr_sub(A_, LGlo[n], LGhi[i], r);
        mpfr_sub(A_, A_, LGhi[n - i], r);
    }
    mpfr_set_d(B_, hi ? phi : plo, MPFR_RNDN);
    mpfr_log(B_, B_, r);
    mpfr_mul_ui(B_, B_, (unsigned long)i, r);
    mpfr_add(A_, A_, B_, r);
    mpfr_set_d(B_, hi ? -plo : -phi, MPFR_RNDN);
    mpfr_log1p(B_, B_, r);
    mpfr_mul_ui(B_, B_, (unsigned long)(n - i), r);
    mpfr_add(A_, A_, B_, r);
    mpfr_exp(A_, A_, r);
    double v = mpfr_get_d(A_, r);
    mp_leave();
    return v;
}
/* rigorous bounds for e^{-lam} lam^i / i! over lam in [llo,lhi] */
static double pois_anchor(int i, double llo, double lhi, int hi) {
    REQUIRE(0 <= i && i <= LGn, "pois_anchor index within lngamma table");
    REQUIRE(0 < llo && llo <= lhi, "pois_anchor 0 < lam_lo <= lam_hi");
    mp_enter();
    mpfr_rnd_t r = hi ? MPFR_RNDU : MPFR_RNDD;
    mpfr_set_d(A_, hi ? -llo : -lhi, MPFR_RNDN);
    mpfr_set_d(B_, hi ? lhi : llo, MPFR_RNDN);
    mpfr_log(B_, B_, r);
    mpfr_mul_ui(B_, B_, (unsigned long)i, r);
    mpfr_add(A_, A_, B_, r);
    mpfr_sub(A_, A_, hi ? LGlo[i] : LGhi[i], r);
    mpfr_exp(A_, A_, r);
    double v = mpfr_get_d(A_, r);
    mp_leave();
    return v;
}
/* exact decimal string -> rational (digits with optional single '.'; no exponent) */
static void dec2q(mpq_t q, const char *s) {
    char buf[256];
    int k = 0, frac = -1;
    REQUIRE(strlen(s) < 200, "decimal input length");
    for (const char *p = s; *p; p++) {
        if (*p == '.') {
            REQUIRE(frac < 0, "one decimal point");
            frac = 0;
            continue;
        }
        REQUIRE(*p >= '0' && *p <= '9', "decimal digits only");
        buf[k++] = *p;
        if (frac >= 0)
            frac++;
    }
    buf[k] = 0;
    REQUIRE(k > 0, "nonempty decimal");
    mpz_t num, den;
    mpz_init_set_str(num, buf, 10);
    mpz_init(den);
    mpz_ui_pow_ui(den, 10, frac < 0 ? 0 : (unsigned long)frac);
    mpq_set_num(q, num);
    mpq_set_den(q, den);
    mpq_canonicalize(q);
    mpz_clear(num);
    mpz_clear(den);
}
/* outward rounding of an exact rational to double */
static double q2d(const mpq_t q, mpfr_rnd_t r) {
    mpfr_t x;
    mpfr_init2(x, 53);
    mpfr_set_q(x, q, r);
    double v = mpfr_get_d(x, r);
    mpfr_clear(x);
    return v;
}
static double powi(double b, int e) {
    double r = 1;
    for (int i = 0; i < e; i++)
        r *= b;
    return r;
} /* current mode */

/* binomial pmf bounds for Bin(n,p) at all i (lo or hi), p given as [p_lo,p_hi] */
static void binom_pmf(int n, double p_lo, double p_hi, int hi, double *out) {
    if (n == 0) {
        out[0] = 1;
        return;
    }
    if (p_hi <= 0) {
        for (int i = 0; i <= n; i++)
            out[i] = i == 0;
        return;
    }
    double pm = hi ? p_hi : p_lo; /* mode location: any index works */
    int i0 = (int)floor((n + 1) * pm);
    if (i0 > n)
        i0 = n;
    if (i0 < 0)
        i0 = 0;
    out[i0] = binom_anchor(n, i0, p_lo, p_hi, hi); /* rigorous over p in [p_lo,p_hi] (MPFR) */
    if (hi)
        UP();
    else
        DN();
    for (int i = i0; i < n; i++) { /* pmf_{i+1} = pmf_i (n-i)/(i+1) p/(1-p) */
        double num, den;
        if (hi) {
            UP();
            num = (double)(n - i) * p_hi;
            DN();
            den = (double)(i + 1) * (1.0 - p_hi);
            UP();
            out[i + 1] = out[i] * (num / den);
        } else {
            DN();
            num = (double)(n - i) * p_lo;
            UP();
            den = (double)(i + 1) * (1.0 - p_lo);
            DN();
            out[i + 1] = out[i] * (num / den);
        }
    }
    for (int i = i0; i > 0; i--) { /* pmf_{i-1} = pmf_i i/(n-i+1) (1-p)/p */
        double num, den;
        if (hi) {
            UP();
            num = (double)i * (1.0 - p_lo);
            DN();
            den = (double)(n - i + 1) * p_lo;
            UP();
            out[i - 1] = out[i] * (num / den);
        } else {
            DN();
            num = (double)i * (1.0 - p_hi);
            UP();
            den = (double)(n - i + 1) * p_hi;
            DN();
            out[i - 1] = out[i] * (num / den);
        }
    }
}
/* Poisson(lam) pmf bounds for i=0..J (lam in [lam_lo,lam_hi]) */
static void pois_pmf(double lam_lo, double lam_hi, int J, int hi, double *out) {
    double lam = hi ? lam_hi : lam_lo;
    int i0 = (int)floor(lam);
    if (i0 > J)
        i0 = J;
    /* bound exp(-lam) lam^i0 / i0! by evaluating at the endpoint of lam that is extremal:
       f(l)=e^{-l} l^i0 is unimodal with max at l=i0; evaluate at both ends and take max/min */
    out[i0] = pois_anchor(i0, lam_lo, lam_hi, hi); /* rigorous over lam in [lam_lo,lam_hi] (MPFR) */
    for (int i = i0; i < J; i++) {
        if (hi) {
            UP();
            out[i + 1] = out[i] * lam_hi / (i + 1);
        } else {
            DN();
            out[i + 1] = out[i] * lam_lo / (i + 1);
        }
    }
    for (int i = i0; i > 0; i--) {
        if (hi) {
            UP();
            out[i - 1] = out[i] * i / lam_lo;
        } else {
            DN();
            out[i - 1] = out[i] * i / lam_hi;
        }
    }
}

int main(int argc, char **argv) {
    if (argc < 9) {
        fprintf(stderr, "usage: cert_brackets d alpha beta Lambda dt Ku KE N\n");
        return 1;
    }
    int d = atoi(argv[1]);
    int Ku = atoi(argv[6]), KE = atoi(argv[7]), N = atoi(argv[8]);
    REQUIRE(d >= 2 && d <= 16 && Ku >= 2 && KE >= 1 && N >= 1, "integer arguments in range");
    /* decimal parameters parsed EXACTLY as rationals; derived quantities exact; outward rounding once */
    mpq_t qa, qb, qL, qdt, qch, qlam, qda, qK, t1;
    mpq_inits(qa, qb, qL, qdt, qch, qlam, qda, qK, t1, (mpq_ptr)0);
    dec2q(qa, argv[2]);
    dec2q(qb, argv[3]);
    dec2q(qL, argv[4]);
    dec2q(qdt, argv[5]);
    REQUIRE(mpq_sgn(qa) > 0 && mpq_sgn(qL) > 0 && mpq_sgn(qdt) > 0 && mpq_sgn(qb) > 0,
            "alpha, beta, Lambda, dt > 0");
    mpq_set_ui(t1, 1, 1);
    REQUIRE(mpq_cmp(qb, t1) < 0, "beta < 1");
    mpq_mul(qch, qb, qL);
    mpq_div(qch, qch, qa); /* c_h = beta Lambda / alpha */
    REQUIRE(mpz_cmp_ui(mpq_denref(qch), 1) == 0, "c_h = beta*Lambda/alpha is an exact integer");
    REQUIRE(mpz_cmp_ui(mpq_numref(qch), 1) > 0 && mpz_cmp_ui(mpq_numref(qch), 100000) < 0,
            "2 <= c_h < 1e5");
    int ch = (int)mpz_get_ui(mpq_numref(qch));
    mpq_sub(qlam, t1, qb);
    mpq_mul(qlam, qlam, qL);
    mpq_set_ui(t1, (unsigned long)d, 1);
    mpq_mul(qlam, qlam, t1); /* lambda = d(1-beta)Lambda */
    mpq_mul(qda, qa, t1);    /* d alpha */
    mpq_div(qK, qlam, qdt);
    REQUIRE(mpz_cmp_ui(mpq_denref(qK), 1) == 0, "K = lambda/dt is an exact integer");
    REQUIRE(mpz_fits_slong_p(mpq_numref(qK)), "K fits");
    long long K = mpz_get_si(mpq_numref(qK));
    REQUIRE(K % KE == 0 && K % Ku == 0, "KE and Ku divide K");
    REQUIRE(ch <= N, "c_h <= N (floor DP reads psi+_r for r <= c_h)");
    double lam_lo = q2d(qlam, MPFR_RNDD), lam_hi = q2d(qlam, MPFR_RNDU), a_lo = q2d(qda, MPFR_RNDD),
           a_hi = q2d(qda, MPFR_RNDU);
    REQUIRE(lam_lo > 0 && a_lo > 0, "lambda, d alpha > 0");
    mp_init((ch > (int)lam_hi + 2 ? ch : (int)lam_hi + 2) + 2);
    double q_lo = exp_lo(-a_hi), q_hi = exp_hi(-a_lo);
    DN();
    double phi_lo = 1.0 - q_hi;
    UP();
    double phi_hi = 1.0 - q_lo;
    REQUIRE(K < (1LL << 52), "K exactly representable");
    DN();
    double h_lo = lam_lo / (double)K;
    UP();
    double h_hi = lam_hi / (double)K; /* h_lo <= lambda/K <= h_hi */
    int Lv = N + 1;
    double *aU = calloc(Lv, sizeof(double)), *aL = calloc(Lv, sizeof(double)),
           *aLL = calloc(Lv, sizeof(double));
    double *eta = calloc(ch + 2, sizeof(double)), *bin = malloc(sizeof(double) * (ch + 2));
    double *psiDP = calloc((size_t)(Ku + 1) * (ch + 1), sizeof(double));
    aU[0] = aL[0] = aLL[0] = 1.0;
    for (int r = 0; r <= ch; r++)
        psiDP[r] = r == 0 ? 1.0 : 0.0;
    double den_hi;
    {
        double e = exp_lo(-a_hi);
        UP();
        den_hi = 1.0 - e;
    } /* e <= e^{-d alpha}  =>  den_hi >= 1 - e^{-d alpha} */
    long long stepsPerBlk = K / KE, stepsPerDP = K / Ku;
    int curblk = -1;
    for (long long k = 0; k < K; k++) {
        /* forcing block j = floor(k/stepsPerBlk). Lower step k covers tau in [k h_lo,(k+1) h_lo]; its true forcing
           time is u_true = k h_lo / lambda_true. u is computed as
           DN( DN(k0 * h_lo) / lam_hi ) with k0 = j*stepsPerBlk <= k, hence u <= k0 h_lo / lam_hi <= k h_lo / lambda_true. */
        int j = (int)(k / stepsPerBlk);
        if (j != curblk) {
            curblk = j;
            DN();
            double u = ((double)((long long)j * stepsPerBlk) * h_lo) / lam_hi;
            eta[0] = 1.0;
            if (j == 0 || u <= 0) {
                for (int n = 1; n <= ch + 1; n++)
                    eta[n] = 0;
            } else {
                REQUIRE(u < 1, "forcing time u < 1");
                binom_pmf(ch, u, u, 0,
                          bin); /* lower pmf bounds of Bin(c_h,u); tail increasing in u, u <= u_true */
                DN();
                double T = 0;
                for (int n = ch; n >= 1; n--) {
                    DN();
                    T += bin[n];
                    double x = a_lo * T; /* lower of d*alpha*P */
                    double E = exp_hi(-x);
                    DN();
                    double num = 1.0 - E;
                    if (num < 0)
                        num = 0;
                    eta[n] = num / den_hi;
                }
                eta[ch + 1] = 0;
            }
        }
        /* upper psi+ (in place, ascending: uses new n-1, old n). */
        UP();
        for (int n = 1; n < Lv; n++) {
            double x = aU[n - 1];
            double s = q_hi * x + phi_hi;
            double c = powi(s, d - 1);
            double hc = h_hi * c; /* z >= h c_hi */
            REQUIRE(hc <= 1.0, "upper Euler step z = h*c_hi <= 1 (monotonicity of a + z(x-a) in a)");
            double b = aU[n] + hc * (x - aU[n]); /* rounded up; >= exact a + z(x-a) since z >= 0 */
            if (b > x)
                b = x; /* sound: psi_n(t+h) <= psi_{n-1}(t+h) <= x */
            aU[n] = b;
        }
        /* lower psi- and psiL (descending: uses old n-1). */
        DN();
        for (int n = Lv - 1; n >= 1; n--) {
            double x = aL[n - 1];
            double et = (n - 1 <= ch + 1) ? eta[n - 1] : 0.0;
            double s = q_lo * x + phi_lo * et;
            double c = powi(s, d - 1);
            double hc = h_lo * c;
            double num = aL[n] + hc * x; /* DN: <= a + z x */
            UP();
            double den = 1.0 + hc;
            DN();              /* UP: >= 1 + z */
            aL[n] = num / den; /* DN; num >= 0 => <= (a + z x)/(1 + z) */
            double xl = aLL[n - 1];
            double cl = powi(xl, d - 1);
            double hcl = h_lo * cl;
            double numl = aLL[n] + hcl * xl;
            UP();
            double denl = 1.0 + hcl;
            DN();
            aLL[n] = numl / denl;
        }
        if ((k + 1) % stepsPerDP == 0) {
            long long jj = (k + 1) / stepsPerDP;
            for (int r = 0; r <= ch; r++)
                psiDP[jj * (ch + 1) + r] = aU[r];
        }
    }
    /* L_N. */
    DN();
    double LN = 0;
    for (int k = 1; k <= N; k++) {
        double ec = k <= ch ? 1.0 : aLL[k];
        double s = q_lo * aL[k] + phi_lo * ec;
        LN += powi(s, d);
    }
    /* Poisson(lambda) tables. */
    int Dmax = 20;
    double sdl = sqrt(lam_hi);
    int JL = ch * Dmax + (int)(2 * lam_hi + 60 * sdl + 200);
    long long Kbig = (long long)ch * Dmax;
    REQUIRE((long long)N <= Kbig, "N <= Kbig (body loop k = 1..Kbig must cover every k <= N)");
    double *pu = malloc(sizeof(double) * (JL + 2)), *Tup = malloc(sizeof(double) * (JL + 2)),
           *ES = malloc(sizeof(double) * (JL + 3));
    pois_pmf(lam_lo, lam_hi, JL + 1, 1, pu);
    /* tail upper bounds use only suffix sums of the upper pmfs pu plus a geometric remainder
       (no lower-CDF complement is used). */
    REQUIRE(N <= JL, "N <= JL (ES[N] table)");
    UP();
    double rho = lam_hi / (JL + 2.0); /* UP: >= lambda/(JL+2) */
    REQUIRE(rho < 1.0, "Poisson geometric ratio < 1");
    DN();
    double den_rho = 1.0 - rho; /* DN: <= 1 - lambda/(JL+2) */
    UP();
    double rem = pu[JL + 1] / den_rho; /* P(L >= JL+1) <= p_{JL+1}/(1-rho) */
    Tup[JL + 1] = rem;
    for (int jx = JL; jx >= 0; jx--) {
        Tup[jx] = Tup[jx + 1] + pu[jx];
    }
    for (int jx = 0; jx <= JL + 1; jx++)
        if (Tup[jx] > 1)
            Tup[jx] = 1;
    /* ES(t) = E[(L-t)^+] = sum_{j>t} P(L>=j); remainder beyond JL+1: sum_{j>JL+1} P(L>=j) <= rem/(1-rho) */
    ES[JL + 2] = 0;
    UP();
    ES[JL + 1] = rem / den_rho; /* E[(L-JL-1)^+] <= p_{JL+1} rho/(1-rho)^2 <= rem/(1-rho) */
    for (int jx = JL; jx >= 0; jx--)
        ES[jx] = ES[jx + 1] + Tup[jx + 1];
    /* D weights. */
    double *w = malloc(sizeof(double) * (Dmax + 2));
    {
        double e = exp_hi(-a_lo);
        double e2 = exp_hi(-a_lo);
        DN();
        double den = 1.0 - e2;
        REQUIRE(den > 0, "D-weight denominator 1 - e^{-d alpha} > 0");
        UP();
        double t = e;
        for (int D = 1; D <= Dmax + 1; D++) {
            UP();
            t = t * a_hi / D;
            w[D] = t / den;
        }
    }
    UP();
    double r_w = a_hi / (Dmax + 2.0), r_dw = a_hi / (Dmax + 1.0); /* UP: ratio upper bounds */
    REQUIRE(r_w < 1.0 && r_dw < 1.0, "D-weight geometric ratios < 1");
    DN();
    double den_w = 1.0 - r_w, den_dw = 1.0 - r_dw; /* DN: denominator lower bounds */
    UP();
    double Wtail = w[Dmax + 1] / den_w;                    /* >= P(D >= Dmax+1) */
    double DWtail = ((Dmax + 1.0) * w[Dmax + 1]) / den_dw; /* >= E[D 1{D >= Dmax+1}] */
    /* far tail E[(c_h D + L - Kbig)^+] */
    double far = 0;
    for (int D = 1; D <= Dmax; D++) {
        long long t = Kbig - (long long)ch * D; /* = c_h (Dmax - D) in [0, Kbig) */
        REQUIRE(t >= 0 && t <= JL + 1, "far-tail index within ES table (no zero fallback)");
        UP();
        far += w[D] * ES[t];
    }
    UP();
    far += ch * DWtail + lam_hi * Wtail;
/* eta^CMS and U_CMS. */
#define TU(jx) ((jx) <= 0 ? 1.0 : ((jx) <= JL + 1 ? Tup[jx] : Tup[JL + 1]))
    UP();
    double body = 0, mid = 0;
    for (long long k = 1; k <= Kbig; k++) {
        double e = Wtail;
        for (int D = 1; D <= Dmax; D++)
            e += w[D] * TU((long long)k - (long long)ch * D);
        if (e > 1)
            e = 1;
        if (k <= N) {
            double s = q_hi * aU[k] + phi_hi * e;
            body += powi(s, d);
        } else
            mid += powi(e, d);
    }
    UP();
    double tailpsi = (double)d * q_hi * ES[N];
    double pd = powi(phi_hi, d);
    double UCMS = body + tailpsi + pd * mid + pd * far;
    /* floor DP for N1. */
    int NJ = (int)ceil(lam_hi + 40 * sdl + 60);
    size_t W = (size_t)(NJ + 1);
    double *M = calloc((size_t)(ch + 1) * W, sizeof(double)),
           *M2 = calloc((size_t)(ch + 1) * W, sizeof(double));
    double over = 0;
    M[0] = 1.0;
    double *pp = malloc(sizeof(double) * 400), *bb = malloc(sizeof(double) * (ch + 2));
    for (int jj = 0; jj < Ku; jj++) {
        memset(M2, 0, sizeof(double) * (ch + 1) * W);
        /* Poisson accepted hits with floor r_jj */
        for (int r = 0; r <= ch; r++) {
            double *row = M + (size_t)r * W;
            UP();
            double rs = 0;
            for (int n = 0; n <= NJ; n++)
                rs += row[n];
            if (rs == 0)
                continue;
            if (rs < THR) {
                UP();
                over += rs;
                continue;
            }
            UP();
            double s = q_hi * psiDP[(size_t)(jj + 1) * (ch + 1) + r] + phi_hi;
            double g = powi(s, d - 1);
            if (g > 1)
                g = 1;
            double mu = lam_hi * g / Ku;
            int I = (int)ceil(mu + 30 * sqrt(mu) + 40);
            if (I > 390)
                I = 390;
            double e0 = exp_hi(-mu);
            UP();
            pp[0] = e0;
            for (int i = 1; i <= I; i++)
                pp[i] = pp[i - 1] * mu / i;
            UP();
            double r_mu = mu / (I + 2.0);
            REQUIRE(r_mu < 1.0, "DP Poisson geometric ratio mu/(I+2) < 1");
            DN();
            double den_mu = 1.0 - r_mu;
            UP();
            double R = (pp[I] * (mu / (I + 1.0))) /
                       den_mu; /* P(Pois(mu) > I) <= p_I (mu/(I+1)) / (1 - mu/(I+2)) */
            double *out = M2 + (size_t)r * W;
            for (int n = 0; n <= NJ; n++) {
                double m = row[n];
                if (m == 0)
                    continue;
                int lim = NJ - n;
                if (lim > I)
                    lim = I;
                for (int i = 0; i <= lim; i++)
                    out[n + i] += m * pp[i];
                double spill = 0;
                for (int i = lim + 1; i <= I; i++)
                    spill += pp[i];
                over += m * (spill + R);
            }
        }
        if (jj == Ku - 1) {
            double *t = M;
            M = M2;
            M2 = t;
            break;
        }
        /* floor transition r -> r + Bin(ch - r, 1/(Ku - jj)) */
        memset(M, 0, sizeof(double) * (ch + 1) * W);
        DN();
        double p_lo = 1.0 / (double)(Ku - jj);
        UP();
        double p_hi = 1.0 / (double)(Ku - jj);
        for (int r = 0; r <= ch; r++) {
            double *row = M2 + (size_t)r * W;
            UP();
            double rs = 0;
            for (int n = 0; n <= NJ; n++)
                rs += row[n];
            if (rs == 0)
                continue;
            int nrem = ch - r;
            binom_pmf(nrem, p_lo, p_hi, 1, bb);
            double mean = nrem * p_hi, sd = sqrt(nrem * p_hi + 1);
            int Wd = (int)ceil(mean + 30 * sd + 30);
            if (Wd > nrem)
                Wd = nrem;
            UP();
            double tail = 0;
            if (Wd < nrem) {
                UP();
                double bnum = (double)(nrem - Wd) * p_hi;
                DN();
                double bden = (Wd + 1.0) * (1.0 - p_hi);
                UP();
                double ratio = bnum / bden; /* >= sup_{i>=Wd, p<=p_hi} pmf_{i+1}/pmf_i */
                REQUIRE(ratio < 1.0, "binomial geometric ratio < 1");
                DN();
                double den_r = 1.0 - ratio;
                UP();
                tail = (bb[Wd] * ratio) / den_r;
            } /* >= P(Bin > Wd) */
            for (int i = 0; i <= Wd; i++) {
                double f = bb[i] + (i == 0 ? tail : 0.0); /* tail routed to "no jump" */
                if (f == 0)
                    continue;
                double *dst = M + (size_t)(r + i) * W;
                for (int n = 0; n <= NJ; n++)
                    if (row[n] != 0)
                        dst[n] += row[n] * f;
            }
        }
    }
    /* marginal of N1, upper tail S(j) = P(N1 >= j) */
    double *S = calloc(W + 1, sizeof(double));
    UP();
    for (int n = NJ; n >= 0; n--) {
        double c = 0;
        for (int r = 0; r <= ch; r++)
            c += M[(size_t)r * W + n];
        S[n] = S[n + 1] + c;
    }
    double totmass = S[0] + over;
    for (int n = 0; n <= NJ; n++) {
        S[n] += over;
        if (S[n] > 1)
            S[n] = 1;
    }
#define SU(jx) ((jx) <= 0 ? 1.0 : ((jx) <= NJ ? S[jx] : (over > 1 ? 1.0 : over)))
    UP();
    double bodyS = 0, midS = 0;
    for (long long k = 1; k <= Kbig; k++) {
        double e = Wtail;
        for (int D = 1; D <= Dmax; D++)
            e += w[D] * SU((long long)k - (long long)ch * D);
        if (e > 1)
            e = 1;
        if (k <= N) {
            double s = q_hi * aU[k] + phi_hi * e;
            bodyS += powi(s, d);
        } else
            midS += powi(e, d);
    }
    UP();
    double USK = bodyS + tailpsi + pd * midS + pd * far;
    REQUIRE(fesetround(FE_TONEAREST) == 0, "restore rounding");
    REQUIRE(isfinite(LN) && isfinite(USK) && isfinite(UCMS) && LN > 0 && USK >= LN && UCMS >= LN,
            "finite, ordered results");
    printf("d=%d alpha=%s beta=%s Lambda=%s dt=%s Ku=%d KE=%d N=%d c_h=%d K=%lld lam=[%.17g,%.17g]\n", d,
           argv[2], argv[3], argv[4], argv[5], Ku, KE, N, ch, K, lam_lo, lam_hi);
    /* outward-rounded decimal output (exact conversion of the binary64 results by MPFR) */
    {
        mpfr_t x;
        mpfr_init2(x, 53);
        mpfr_set_d(x, LN, MPFR_RNDN);
        mpfr_printf("L_N  %.12RDf\n", x);
        mpfr_set_d(x, USK, MPFR_RNDN);
        mpfr_printf("U_SK %.12RUf\n", x);
        mpfr_set_d(x, UCMS, MPFR_RNDN);
        mpfr_printf("U_CMS %.12RUf\n", x);
        mpfr_clear(x);
    }
    printf("hex L_N=%a U_SK=%a U_CMS=%a\n", LN, USK, UCMS);
    printf("widthSK_pct %.6f widthCMS_pct %.6f\n", 100 * (USK - LN) / LN, 100 * (UCMS - LN) / LN);
    printf("diag tailpsi=%.3e mid=%.3e midS=%.3e far=%.3e Wtail=%.3e DPtotal=%.15f DPover=%.3e\n",
           tailpsi, pd * mid, pd * midS, pd * far, Wtail, totmass, over);
    return 0;
}
