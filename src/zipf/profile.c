/*
 * Expected count profiles for the limiting and finite Poissonized Zipf
 * models (Proposition 4). Only multiplicities up to M are emitted.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
static double lpois(int c, double lam) { return -lam + c * log(lam) - lgamma(c + 1.0); }
int main(int argc, char **argv) {
    if (argc < 5) {
        fprintf(stderr, "usage\n");
        return 1;
    }
    int fin = !strcmp(argv[1], "finite");
    double s = atof(argv[2]), Lam = atof(argv[3]);
    int M = atoi(argv[4]);
    int CB = 200000; /* diagnostics: mass up to CB */
    double *al = calloc(CB + 1, sizeof(double));
    if (!fin) {
        double a = Lam * (1 - s);
        /* integrate over y = log x in [ylo, 0]; integrand x * Pois(c; a e^{-s y}) */
        double ylo = -60.0;
        long n = 4000000;
        double h = -ylo / n;
        for (long k = 0; k <= n; k++) {
            double y = ylo + k * h, x = exp(y), lam = a * exp(-s * y);
            double w = (k == 0 || k == n) ? 1 : (k % 2 ? 4 : 2);
            /* only c within lam +- 40 sqrt(lam)+60 contribute */
            if (lam - 40 * sqrt(lam) - 60 > CB)
                continue; /* no c <= CB contributes; also avoids an out-of-range
                                                              double->int conversion (undefined behaviour) for huge lam */
            int c0 = (int)fmax(1, lam - 40 * sqrt(lam) - 60),
                c1 = (int)fmin(CB, lam + 40 * sqrt(lam) + 60);
            for (int c = c0; c <= c1; c++)
                al[c] += w * h / 3 * x * exp(lpois(c, lam));
        }
    } else {
        long m = atol(argv[5]);
        double H = 0;
        for (long i = m; i >= 1; i--)
            H += pow((double)i, -s);
        for (long i = 1; i <= m; i++) {
            double lam = Lam * m * pow((double)i, -s) / H;
            if (lam - 40 * sqrt(lam) - 60 > CB)
                continue;
            int c0 = (int)fmax(1, lam - 40 * sqrt(lam) - 60),
                c1 = (int)fmin(CB, lam + 40 * sqrt(lam) + 60);
            for (int c = c0; c <= c1; c++)
                al[c] += exp(lpois(c, lam)) / m;
        }
    }
    double mu = 0, mass = 0, massM = 0, aH = 0;
    for (int c = 1; c <= CB; c++) {
        mu += al[c];
        mass += c * al[c];
        if (c <= M)
            massM += c * al[c];
        if (c >= 2 && c <= M)
            aH += al[c];
    }
    printf("gamma %.17g\n", al[1]);
    for (int c = 2; c <= M; c++)
        printf("%d %.17g\n", c, al[c]);
    printf("# mode=%s s=%g Lambda=%g M=%d mu=%.10f sum_c c*alpha_c(c<=%d)=%.10f sum(c<=M)=%.10f "
           "alphaH(<=M)=%.10f alpha1=%.10f\n",
           argv[1], s, Lam, M, mu, CB, mass, massM, aH, al[1]);
    return 0;
}
