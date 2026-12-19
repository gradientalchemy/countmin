/*
 * Clean present-key error (Supplement S10). Condition on the minimum load
 * a and its multiplicity r. The r minimum cells advance to a+1; cells above
 * the minimum retain their loads. A backward ODE gives the terminal tails.
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static double binom(int n, int k) {
    double r = 1;
    for (int i = 1; i <= k; i++)
        r = r * (n - k + i) / i;
    return r;
}
int main(int argc, char **argv) {
    (void)argc;
    int d = atoi(argv[1]);
    double gam = atof(argv[2]);
    int G = atoi(argv[3]);
    int N = atoi(argv[4]);
    double ll = d * gam;
    int G2 = 2 * G;
    double h2 = 1.0 / G2;
    /* forward p_n(u) on half-step grid via RK4 with step h2 (so p available at all needed points) */
    double *p = calloc((size_t)(G2 + 1) * (N + 2), sizeof(double));
#define PP(i, n) p[(size_t)(i) * (N + 2) + (n)]
    double *y = malloc(sizeof(double) * (N + 2)), *k1 = malloc(sizeof(double) * (N + 2)),
           *k2 = malloc(sizeof(double) * (N + 2)), *k3 = malloc(sizeof(double) * (N + 2)),
           *k4 = malloc(sizeof(double) * (N + 2)), *t = malloc(sizeof(double) * (N + 2));
    for (int n = 0; n <= N + 1; n++)
        PP(0, n) = n == 0 ? 1 : 0;
#define F(o, yy)                                                                                        \
    {                                                                                                   \
        o[0] = 0;                                                                                       \
        for (int n = 1; n <= N + 1; n++)                                                                \
            o[n] = ll * pow(yy[n - 1], d - 1) * (yy[n - 1] - yy[n]);                                    \
    }
    for (int i = 0; i < G2; i++) {
        for (int n = 0; n <= N + 1; n++)
            y[n] = PP(i, n);
        F(k1, y);
        for (int n = 0; n <= N + 1; n++)
            t[n] = y[n] + 0.5 * h2 * k1[n];
        F(k2, t);
        for (int n = 0; n <= N + 1; n++)
            t[n] = y[n] + 0.5 * h2 * k2[n];
        F(k3, t);
        for (int n = 0; n <= N + 1; n++)
            t[n] = y[n] + h2 * k3[n];
        F(k4, t);
        for (int n = 0; n <= N + 1; n++)
            PP(i + 1, n) = y[n] + h2 / 6 * (k1[n] + 2 * k2[n] + 2 * k3[n] + k4[n]);
    }
    double UE = 0;
    for (int n = 1; n <= N; n++)
        UE += pow(PP(G2, n), d);
    /* backward Q for all k at once: Q[a][k], a=0..N+1 (Q_{N+1,k} treated as 1 for k<=N+1) */
    int A = N + 2;
    double *Q = malloc(sizeof(double) * A * A), *Qt = malloc(sizeof(double) * A * A),
           *K1 = malloc(sizeof(double) * A * A), *K2 = malloc(sizeof(double) * A * A),
           *K3 = malloc(sizeof(double) * A * A), *K4 = malloc(sizeof(double) * A * A);
#define QQ(M, a, k) M[(a) * A + (k)]
    for (int a = 0; a < A; a++)
        for (int k = 0; k < A; k++)
            QQ(Q, a, k) = a >= k ? 1 : 0;
    double *integrand = calloc(G + 1, sizeof(double));
    double h = 1.0 / G;
    for (int g = G; g >= 0; g--) {
        int i = 2 * g; /* time s = g*h ; p index i */
        /* CE integrand at s */
        double tot = 0;
        double *pi = malloc(sizeof(double) * A);
        for (int a = 0; a < A - 1; a++)
            pi[a] = PP(i, a) - PP(i, a + 1);
        pi[A - 1] = 0;
        for (int k = 1; k <= N; k++) {
            double Sa = 0, ek = 0;
            /* S_a = sum_{y>a} pi_y Q_{y,k}; loop a downward */
            for (int a = A - 2; a >= 0; a--) {
                double x = pi[a] * QQ(Q, a + 1, k);
                double term = 0;
                for (int r = 1; r <= d; r++)
                    term += binom(d, r) * pow(x, r) * pow(Sa, d - r);
                ek += term;
                Sa += pi[a] * QQ(Q, a, k);
            }
            tot += ek;
        }
        free(pi);
        integrand[g] = tot;
        if (g == 0)
            break;
/* RK4 backward step from s to s-h: dQ/ds = r_a(s)(Q_a - Q_{a+1}); integrate in -s */
#define BR(O, M, ii)                                                                                    \
    {                                                                                                   \
        for (int a = 0; a < A; a++) {                                                                   \
            double r = ll * pow(PP(ii, a < N + 1 ? a : N + 1), d - 1);                                  \
            for (int k = 0; k < A; k++) {                                                               \
                double nxt = a + 1 < A ? QQ(M, a + 1, k) : 1.0;                                         \
                QQ(O, a, k) = -(r * (QQ(M, a, k) - nxt));                                               \
            }                                                                                           \
        }                                                                                               \
    }
        BR(K1, Q, i);
        for (int j = 0; j < A * A; j++)
            Qt[j] = Q[j] + 0.5 * h * K1[j];
        BR(K2, Qt, i - 1);
        for (int j = 0; j < A * A; j++)
            Qt[j] = Q[j] + 0.5 * h * K2[j];
        BR(K3, Qt, i - 1);
        for (int j = 0; j < A * A; j++)
            Qt[j] = Q[j] + h * K3[j];
        BR(K4, Qt, i - 2);
        for (int j = 0; j < A * A; j++)
            Q[j] += h / 6 * (K1[j] + 2 * K2[j] + 2 * K3[j] + K4[j]);
    }
    double I = 0;
    for (int g = 0; g <= G; g++) {
        double w = (g == 0 || g == G) ? 1 : (g % 2 ? 4 : 2);
        I += w * integrand[g];
    }
    I *= h / 3;
    printf("d=%d gamma=%g G=%d N=%d  UE=%.8f  CE=%.8f  tail_p_N=%.2e\n", d, gam, G, N, UE, I - 1.0,
           PP(G2, N));
    return 0;
}
