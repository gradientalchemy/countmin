/*
 * Finite-size CU-S simulation with uniform d-subset hashes and uniform replay.
 * M_k counts cells with load at least k. Summing C(M_k,d)/C(m,d) gives the
 * conditional unseen-key error exactly for the simulated sketch.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <string.h>

static uint64_t s[4];
static inline uint64_t rotl(const uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static uint64_t next64(void) { /* xoshiro256** */
    const uint64_t r = rotl(s[1] * 5, 7) * 9;
    const uint64_t t = s[1] << 17;
    s[2] ^= s[0];
    s[3] ^= s[1];
    s[1] ^= s[2];
    s[0] ^= s[3];
    s[2] ^= t;
    s[3] = rotl(s[3], 45);
    return r;
}
static void seed_rng(uint64_t x) { /* splitmix64 seeding of xoshiro state */
    for (int i = 0; i < 4; i++) {
        uint64_t z = (x += 0x9E3779B97F4A7C15ULL);
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        s[i] = z ^ (z >> 31);
    }
}
static inline uint64_t unif(uint64_t n) { /* unbiased integer in [0,n) (Lemire) */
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

int main(int argc, char **argv) {
    if (argc < 8) {
        fprintf(stderr, "usage: cu_mixed m d n1 nh ch trials seed\n");
        return 1;
    }
    long m = atol(argv[1]);
    int d = atoi(argv[2]);
    long n1 = atol(argv[3]), nh = atol(argv[4]);
    int ch = atoi(argv[5]);
    int trials = atoi(argv[6]);
    uint64_t seed = strtoull(argv[7], NULL, 10);
    long nk = n1 + nh;
    long T = n1 + nh * (long)ch;
    int *H = malloc(sizeof(int) * nk * d);
    int *occ = malloc(sizeof(int) * T);
    uint32_t *C = malloc(sizeof(uint32_t) * m);
    if (!H || !occ || !C) {
        fprintf(stderr, "oom\n");
        return 1;
    }
    printf("# m=%ld d=%d n1=%ld nh=%ld ch=%d T=%ld seed=%llu\n", m, d, n1, nh, ch, T,
           (unsigned long long)seed);
    printf("# trial UE P0 p1 p2 p3 p4 p5 p6 CE1 CEh maxload\n");
    for (int tr = 0; tr < trials; tr++) {
        seed_rng(seed * 1000003ULL + (uint64_t)tr);
        for (long i = 0; i < nk; i++) {
            int *h = H + i * d;
            for (int j = 0; j < d; j++) {
                int c, dup;
                do {
                    c = (int)unif((uint64_t)m);
                    dup = 0;
                    for (int r = 0; r < j; r++)
                        if (h[r] == c)
                            dup = 1;
                } while (dup);
                h[j] = c;
            }
        }
        long t = 0;
        for (long i = 0; i < n1; i++)
            occ[t++] = (int)i;
        for (long i = 0; i < nh; i++)
            for (int c = 0; c < ch; c++)
                occ[t++] = (int)(n1 + i);
        for (long i = T - 1; i > 0; i--) {
            long j = (long)unif((uint64_t)(i + 1));
            int tmp = occ[i];
            occ[i] = occ[j];
            occ[j] = tmp;
        }
        memset(C, 0, sizeof(uint32_t) * m);
        for (long e = 0; e < T; e++) {
            int *h = H + (long)occ[e] * d;
            uint32_t mn = C[h[0]];
            for (int j = 1; j < d; j++)
                if (C[h[j]] < mn)
                    mn = C[h[j]];
            for (int j = 0; j < d; j++)
                if (C[h[j]] == mn)
                    C[h[j]] = mn + 1;
        }
        uint32_t mx = 0;
        for (long v = 0; v < m; v++)
            if (C[v] > mx)
                mx = C[v];
        long *cnt = calloc(mx + 2, sizeof(long));
        for (long v = 0; v < m; v++)
            cnt[C[v]]++;
        /* M_k = #cells with load >= k */
        double UE = 0, P0 = 0, pk[7] = {0};
        long Mk = m;
        double lcm = lgamma((double)m + 1) - lgamma((double)d + 1) - lgamma((double)(m - d) + 1);
        for (uint32_t k = 1; k <= mx; k++) {
            Mk -= cnt[k - 1];
            double frac = 0;
            if (Mk >= d)
                frac = exp(lgamma((double)Mk + 1) - lgamma((double)d + 1) -
                           lgamma((double)(Mk - d) + 1) - lcm);
            UE += frac;
            if (k == 1)
                P0 = 1.0 - frac;
            if (k <= 6)
                pk[k] = (double)Mk / (double)m;
        }
        free(cnt);
        double ce1 = 0, ceh = 0;
        for (long i = 0; i < nk; i++) {
            int *h = H + i * d;
            uint32_t mn = C[h[0]];
            for (int j = 1; j < d; j++)
                if (C[h[j]] < mn)
                    mn = C[h[j]];
            if (i < n1)
                ce1 += (double)mn - 1.0;
            else
                ceh += (double)mn - (double)ch;
        }
        ce1 = n1 ? ce1 / n1 : 0;
        ceh = nh ? ceh / nh : 0;
        printf("%d %.8f %.8f %.8f %.8f %.8f %.8f %.8f %.8f %.8f %.8f %u\n", tr, UE, P0, pk[1], pk[2],
               pk[3], pk[4], pk[5], pk[6], ce1, ceh, mx);
        fflush(stdout);
    }
    return 0;
}
