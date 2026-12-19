/* Clean all-distinct CU ODE: d psi_n/du = lambda (psi_{n-1}-psi_n) psi_{n-1}^{d-1}, psi_0=1, psi_n(0)=0.
   Usage: clean_ode d lambda Nmax dt */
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
int main(int argc, char **argv) {
    if (argc < 5) {
        fprintf(stderr, "usage: clean_ode d lambda Nmax dt\n");
        return 1;
    }
    int d = atoi(argv[1]);
    double lam = atof(argv[2]);
    int N = atoi(argv[3]);
    double dt = atof(argv[4]);
    int steps = (int)llround(1.0 / dt);
    double *y = calloc(N + 1, sizeof(double)), *k1 = calloc(N + 1, sizeof(double)),
           *k2 = calloc(N + 1, sizeof(double)), *k3 = calloc(N + 1, sizeof(double)),
           *k4 = calloc(N + 1, sizeof(double)), *tmp = calloc(N + 1, sizeof(double));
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
    printf("d=%d lambda=%.12g N=%d dt=%.6g UE=%.10f tail=%.6e\n", d, lam, N, dt, ue, y[N]);
    return 0;
}
