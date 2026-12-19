/*
 * Invert the unseen-key error interval using the clean ODE. For singleton
 * density gamma, the separated sketch has rate d*gamma/(1-kappa*alpha).
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static inline double pw(double a, int d) {
    if (d == 2)
        return a;
    if (d == 3)
        return a * a;
    if (d == 4)
        return a * a * a;
    double r = 1;
    for (int i = 0; i < d - 1; i++)
        r *= a;
    return r;
}
static void deriv(const double *y, double *dy, int N, double lam, int d) {
    dy[0] = 0.0;
    for (int n = 1; n <= N; n++)
        dy[n] = lam * (y[n - 1] - y[n]) * pw(y[n - 1], d);
}
static double clean_ue(double lam, int d, int N, double dt) {
    int steps = (int)llround(1.0 / dt);
    double *y = calloc(N + 1, sizeof(double)), *k1 = calloc(N + 1, sizeof(double)),
           *k2 = calloc(N + 1, sizeof(double)), *k3 = calloc(N + 1, sizeof(double)),
           *k4 = calloc(N + 1, sizeof(double)), *tmp = calloc(N + 1, sizeof(double));
    if (!y || !k1 || !k2 || !k3 || !k4 || !tmp) {
        fprintf(stderr, "oom\n");
        exit(1);
    }
    y[0] = 1.0;
    for (int s = 0; s < steps; s++) {
        deriv(y, k1, N, lam, d);
        for (int n = 0; n <= N; n++)
            tmp[n] = y[n] + 0.5 * dt * k1[n];
        deriv(tmp, k2, N, lam, d);
        for (int n = 0; n <= N; n++)
            tmp[n] = y[n] + 0.5 * dt * k2[n];
        deriv(tmp, k3, N, lam, d);
        for (int n = 0; n <= N; n++)
            tmp[n] = y[n] + dt * k3[n];
        deriv(tmp, k4, N, lam, d);
        for (int n = 1; n <= N; n++)
            y[n] += (dt / 6.0) * (k1[n] + 2 * k2[n] + 2 * k3[n] + k4[n]);
        y[0] = 1.0;
    }
    double ue = 0.0;
    for (int n = 1; n <= N; n++)
        ue += pow(y[n], d);
    free(y);
    free(k1);
    free(k2);
    free(k3);
    free(k4);
    free(tmp);
    return ue;
}
static double g(double k, double d, double alpha, double beta, double Lambda, int N, double dt) {
    double lam = d * (1.0 - beta) * Lambda / (1.0 - k * alpha);
    return clean_ue(lam, (int)d, N, dt);
}
static double solve_root(double target, double lo, double hi, double d, double alpha, double beta,
                         double Lambda, int N, double dt) {
    double flo = g(lo, d, alpha, beta, Lambda, N, dt), fhi = g(hi, d, alpha, beta, Lambda, N, dt);
    if (target <= flo)
        return lo;
    if (target >= fhi)
        return hi;
    for (int it = 0; it < 45; it++) {
        double mid = 0.5 * (lo + hi);
        double fm = g(mid, d, alpha, beta, Lambda, N, dt);
        if (fm < target)
            lo = mid;
        else
            hi = mid;
        if (hi - lo < 1e-8)
            break;
    }
    return 0.5 * (lo + hi);
}
int main(int argc, char **argv) {
    if (argc < 7) {
        fprintf(stderr, "usage: invert_ode d alpha beta Lambda L U [dt] [Nmax]\n");
        return 1;
    }
    int d = atoi(argv[1]);
    double alpha = atof(argv[2]), beta = atof(argv[3]), Lambda = atof(argv[4]);
    double L = atof(argv[5]), U = atof(argv[6]);
    double dt = (argc > 7) ? atof(argv[7]) : 0.001;
    int N = (argc > 8) ? atoi(argv[8]) : 6000;
    double kmax = 1.0 / alpha;
    double hi = 0.01;
    double fhi = g(hi, d, alpha, beta, Lambda, N, dt);
    while (fhi < U && hi < kmax * 0.999) {
        hi *= 2.0;
        if (hi > kmax * 0.999)
            hi = kmax * 0.999;
        fhi = g(hi, d, alpha, beta, Lambda, N, dt);
    }
    double ue0 = g(0.0, d, alpha, beta, Lambda, N, dt);
    double kl = solve_root(L, 0.0, hi, d, alpha, beta, Lambda, N, dt);
    double ku = solve_root(U, 0.0, hi, d, alpha, beta, Lambda, N, dt);
    double fl = g(kl, d, alpha, beta, Lambda, N, dt), fu = g(ku, d, alpha, beta, Lambda, N, dt);
    printf("{\"d\":%d,\"alpha\":%.10g,\"beta\":%.10g,\"Lambda\":%.10g,\"L\":%.12g,\"U\":%.12g,"
           "\"UE0\":%.10f,\"kappa_L\":%.10f,\"kappa_U\":%.10f,\"fL\":%.10f,\"fU\":%.10f,"
           "\"width_kappa\":%.10f,\"dt\":%.8g,\"Nmax\":%d,\"lambda_l\":%.10f}\n",
           d, alpha, beta, Lambda, L, U, ue0, kl, ku, fl, fu, ku - kl, dt, N, d * (1.0 - beta) * Lambda);
    return 0;
}
