/*
 * Finite-size CU-S simulation for Poissonized Zipf and stratified
 * mixed-Poisson counts. A positive cutoff M deletes keys with counts above M.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
static uint64_t S[4];
static inline uint64_t rotl(const uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static uint64_t next64(void) {
    const uint64_t r = rotl(S[1] * 5, 7) * 9, t = S[1] << 17;
    S[2] ^= S[0];
    S[3] ^= S[1];
    S[1] ^= S[2];
    S[0] ^= S[3];
    S[2] ^= t;
    S[3] = rotl(S[3], 45);
    return r;
}
static void seed_rng(uint64_t x) {
    for (int i = 0; i < 4; i++) {
        uint64_t z = (x += 0x9E3779B97F4A7C15ULL);
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        S[i] = z ^ (z >> 31);
    }
}
static inline double U01(void) { return ((next64() >> 11) + 0.5) * 0x1.0p-53; } /* in (0,1) */
static inline uint64_t unif(uint64_t n) {
    uint64_t x = next64();
    __uint128_t mm = (__uint128_t)x * n;
    uint64_t l = (uint64_t)mm;
    if (l < n) {
        uint64_t t = -n % n;
        while (l < t) {
            x = next64();
            mm = (__uint128_t)x * n;
            l = (uint64_t)mm;
        }
    }
    return (uint64_t)(mm >> 64);
}
static long poisson(double lam) {
    long tot = 0;
    while (lam > 0) {
        double l = lam > 8.0 ? 8.0 : lam;
        lam -= l;
        double u = U01(), pr = exp(-l), cdf = pr;
        long k = 0;
        while (u > cdf && k < 400) {
            k++;
            pr *= l / k;
            cdf += pr;
        }
        tot += k;
    }
    return tot;
}
int main(int argc, char **argv) {
    if (argc < 9) {
        fprintf(stderr, "usage: zipf_cu design m d s Lambda M trials seed\n");
        return 1;
    }
    int iid = !strcmp(argv[1], "iid");
    long m = atol(argv[2]);
    int d = atoi(argv[3]);
    double s = atof(argv[4]), Lam = atof(argv[5]);
    long Mtr = atol(argv[6]);
    int trials = atoi(argv[7]);
    uint64_t seed = strtoull(argv[8], NULL, 10);
    double a = Lam * (1 - s), H = 0;
    if (!iid)
        for (long i = m; i >= 1; i--)
            H += pow((double)i, -s);
    long *C = malloc(sizeof(long) * m);
    int *Hs = malloc(sizeof(int) * m * d);
    uint32_t *X = malloc(sizeof(uint32_t) * m);
    long cap = 4 * m + 1000000;
    int *occ = malloc(sizeof(int) * cap);
    printf("# design=%s m=%ld d=%d s=%g Lambda=%g M=%ld seed=%llu\n# trial Ubar p1 p2 p3 p4 p5 T ndel "
           "maxC maxload hugeflag\n",
           argv[1], m, d, s, Lam, Mtr, (unsigned long long)seed);
    for (int tr = 0; tr < trials; tr++) {
        seed_rng(seed * 1000003ULL + (uint64_t)tr);
        long T = 0, ndel = 0, maxC = 0;
        int huge = 0;
        for (long i = 0; i < m; i++) {
            double lam =
                iid ? a * pow(((double)i + U01()) / m, -s) : Lam * m * pow((double)(i + 1), -s) / H;
            if (lam > 1e8) {
                lam = 1e8;
                huge++;
            }
            long c = poisson(lam);
            if (Mtr > 0 && c > Mtr) {
                c = 0;
                ndel++;
            }
            C[i] = c;
            if (c > maxC)
                maxC = c;
            if (T + c > cap) {
                cap = 2 * (T + c);
                occ = realloc(occ, sizeof(int) * cap);
            }
            for (long j = 0; j < c; j++)
                occ[T++] = (int)i;
            int *h = Hs + i * d;
            for (int j = 0; j < d; j++) {
                int v, dup;
                do {
                    v = (int)unif((uint64_t)m);
                    dup = 0;
                    for (int r = 0; r < j; r++)
                        if (h[r] == v)
                            dup = 1;
                } while (dup);
                h[j] = v;
            }
        }
        for (long i = T - 1; i > 0; i--) {
            long j = (long)unif((uint64_t)(i + 1));
            int t = occ[i];
            occ[i] = occ[j];
            occ[j] = t;
        }
        memset(X, 0, sizeof(uint32_t) * m);
        for (long e = 0; e < T; e++) {
            int *h = Hs + (long)occ[e] * d;
            uint32_t mn = X[h[0]];
            for (int j = 1; j < d; j++)
                if (X[h[j]] < mn)
                    mn = X[h[j]];
            for (int j = 0; j < d; j++)
                if (X[h[j]] == mn)
                    X[h[j]] = mn + 1;
        }
        uint32_t mx = 0;
        for (long v = 0; v < m; v++)
            if (X[v] > mx)
                mx = X[v];
        long *cnt = calloc(mx + 2, sizeof(long));
        for (long v = 0; v < m; v++)
            cnt[X[v]]++;
        double lcm = lgamma(m + 1.0) - lgamma(d + 1.0) - lgamma((double)(m - d) + 1), Ub = 0,
               pk[6] = {0};
        long Mk = m;
        for (uint32_t k = 1; k <= mx; k++) {
            Mk -= cnt[k - 1];
            if (Mk >= d)
                Ub += exp(lgamma(Mk + 1.0) - lgamma(d + 1.0) - lgamma((double)(Mk - d) + 1) - lcm);
            if (k <= 5)
                pk[k] = (double)Mk / m;
        }
        free(cnt);
        printf("%d %.9f %.7f %.7f %.7f %.7f %.7f %ld %ld %ld %u %d\n", tr, Ub, pk[1], pk[2], pk[3],
               pk[4], pk[5], T, ndel, maxC, mx, huge);
        fflush(stdout);
    }
    return 0;
}
