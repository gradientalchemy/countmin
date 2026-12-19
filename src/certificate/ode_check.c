/* RK4 reference for the lower-bound ODEs using continuous forcing (Supplement S8). */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static int d, ch, N;
static double a, q, phi, lam;
static double *eta, *lbc;
static void eta_at(double u) { /* eta-_n(u) for n=0..ch, continuous in u */
    eta[0] = 1.0;
    if (u <= 0) {
        for (int n = 1; n <= ch + 1; n++)
            eta[n] = 0;
        return;
    }
    double lu = log(u), l1u = log1p(-u), T = 0, den = 1.0 - exp(-a);
    for (int n = ch; n >= 1; n--) {
        double lp = lbc[n] + n * lu + (u < 1 ? (ch - n) * l1u : (n == ch ? 0 : -INFINITY));
        T += exp(lp);
        eta[n] = (1.0 - exp(-a * T)) / den;
    }
    eta[ch + 1] = 0;
}
static void rhs(const double *y, const double *yl, double *f, double *fl, double tau) {
    eta_at(tau / lam);
    f[0] = fl[0] = 0;
    for (int n = 1; n <= N; n++) {
        double e = (n - 1 <= ch + 1) ? eta[n - 1] : 0.0;
        f[n] = pow(q * y[n - 1] + phi * e, d - 1) * (y[n - 1] - y[n]);
        fl[n] = pow(yl[n - 1], d - 1) * (yl[n - 1] - yl[n]);
    }
}
int main(int argc, char **argv) {
    (void)argc;
    d = atoi(argv[1]);
    double alpha = atof(argv[2]), beta = atof(argv[3]), Lam = atof(argv[4]);
    N = atoi(argv[5]);
    double h0 = atof(argv[6]);
    ch = (int)llround(beta * Lam / alpha);
    a = d * alpha;
    q = exp(-a);
    phi = 1 - q;
    lam = d * (1 - beta) * Lam;
    long K = (long)ceil(lam / h0);
    double h = lam / K;
    eta = calloc(ch + 2, sizeof(double));
    lbc = calloc(ch + 1, sizeof(double));
    for (int n = 0; n <= ch; n++)
        lbc[n] = lgamma(ch + 1.0) - lgamma(n + 1.0) - lgamma(ch - n + 1.0);
    int L = N + 1;
    double *y = calloc(L, 8), *yl = calloc(L, 8), *k1 = calloc(L, 8), *k2 = calloc(L, 8),
           *k3 = calloc(L, 8), *k4 = calloc(L, 8), *l1 = calloc(L, 8), *l2 = calloc(L, 8),
           *l3 = calloc(L, 8), *l4 = calloc(L, 8), *t = calloc(L, 8), *tl = calloc(L, 8);
    y[0] = yl[0] = 1;
    for (long k = 0; k < K; k++) {
        double tau = k * h;
        rhs(y, yl, k1, l1, tau);
        for (int n = 1; n < L; n++) {
            t[n] = y[n] + 0.5 * h * k1[n];
            tl[n] = yl[n] + 0.5 * h * l1[n];
        }
        t[0] = tl[0] = 1;
        rhs(t, tl, k2, l2, tau + 0.5 * h);
        for (int n = 1; n < L; n++) {
            t[n] = y[n] + 0.5 * h * k2[n];
            tl[n] = yl[n] + 0.5 * h * l2[n];
        }
        rhs(t, tl, k3, l3, tau + 0.5 * h);
        for (int n = 1; n < L; n++) {
            t[n] = y[n] + h * k3[n];
            tl[n] = yl[n] + h * l3[n];
        }
        rhs(t, tl, k4, l4, tau + h);
        for (int n = 1; n < L; n++) {
            y[n] += h / 6 * (k1[n] + 2 * k2[n] + 2 * k3[n] + k4[n]);
            yl[n] += h / 6 * (l1[n] + 2 * l2[n] + 2 * l3[n] + l4[n]);
        }
    }
    double LN = 0;
    for (int k = 1; k <= N; k++) {
        double ec = k <= ch ? 1.0 : yl[k];
        LN += pow(q * y[k] + phi * ec, d);
    }
    printf("d=%d alpha=%g beta=%g Lambda=%g N=%d h=%.6g K=%ld  L_N_ODE %.10f\n", d, alpha, beta, Lam, N,
           h, K, LN);
    return 0;
}
