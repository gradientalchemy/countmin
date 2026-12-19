// Independent two-type CU-S simulator (ideal distinct d-subset hash, uniform random order).
// usage: cusim m d nlight nheavy ch include_heavy seed trials
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
static uint64_t s;
static inline uint64_t rng(void) {
    uint64_t z = (s += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}
static inline uint32_t rint_(uint32_t n) { return (uint32_t)(((unsigned __int128)rng() * n) >> 64); }
int main(int c, char **v) {
    (void)c;
    uint32_t m = atoi(v[1]), d = atoi(v[2]);
    uint64_t nl = atoll(v[3]), nh = atoll(v[4]), ch = atoll(v[5]);
    int inc = atoi(v[6]);
    s = strtoull(v[7], 0, 10);
    int T = atoi(v[8]);
    uint64_t nk = nl + (inc ? nh : 0);
    uint64_t nev = nl + (inc ? nh * ch : 0);
    uint32_t *H = malloc(sizeof(uint32_t) * d * nk);
    uint32_t *ev = malloc(sizeof(uint32_t) * nev);
    uint32_t *C = malloc(sizeof(uint32_t) * m);
    for (int t = 0; t < T; t++) {
        for (uint64_t k = 0; k < nk; k++) {
            for (uint32_t j = 0; j < d; j++) {
                uint32_t x;
                int ok;
                do {
                    x = rint_(m);
                    ok = 1;
                    for (uint32_t i = 0; i < j; i++)
                        if (H[k * d + i] == x)
                            ok = 0;
                } while (!ok);
                H[k * d + j] = x;
            }
        }
        uint64_t p = 0;
        for (uint64_t k = 0; k < nl; k++)
            ev[p++] = k;
        if (inc)
            for (uint64_t k = 0; k < nh; k++)
                for (uint64_t r = 0; r < ch; r++)
                    ev[p++] = nl + k;
        for (uint64_t i = nev - 1; i > 0; i--) {
            uint64_t j = (uint64_t)(((unsigned __int128)rng() * (i + 1)) >> 64);
            uint32_t tmp = ev[i];
            ev[i] = ev[j];
            ev[j] = tmp;
        }
        for (uint32_t i = 0; i < m; i++)
            C[i] = 0;
        for (uint64_t i = 0; i < nev; i++) {
            uint32_t *h = H + (uint64_t)ev[i] * d;
            uint32_t mn = C[h[0]];
            for (uint32_t j = 1; j < d; j++)
                if (C[h[j]] < mn)
                    mn = C[h[j]];
            for (uint32_t j = 0; j < d; j++)
                if (C[h[j]] == mn)
                    C[h[j]] = mn + 1;
        }
        uint32_t mx = 0;
        for (uint32_t i = 0; i < m; i++)
            if (C[i] > mx)
                mx = C[i];
        uint64_t *cnt = calloc(mx + 2, 8);
        for (uint32_t i = 0; i < m; i++)
            cnt[C[i]]++;
        // UE exact over uniform d-subset: sum_k C(M_k,d)/C(m,d)
        double ue = 0;
        uint64_t Mk = 0;
        long double denom = 1;
        for (uint32_t j = 0; j < d; j++)
            denom *= (long double)(m - j);
        for (int64_t k = mx; k >= 1; k--) {
            Mk += cnt[k];
            long double num = 1;
            for (uint32_t j = 0; j < d; j++)
                num *= (long double)((int64_t)Mk - (int64_t)j);
            if (Mk >= d)
                ue += (double)(num / denom);
        }
        // light present CE: mean over light keys of (min - 1)
        double lce = 0;
        for (uint64_t k = 0; k < nl; k++) {
            uint32_t *h = H + k * d;
            uint32_t mn = C[h[0]];
            for (uint32_t j = 1; j < d; j++)
                if (C[h[j]] < mn)
                    mn = C[h[j]];
            lce += mn - 1.0;
        }
        lce /= nl;
        printf("trial %d m %u UE %.4f lightCE %.4f maxload %u\n", t, m, ue, lce, mx);
        free(cnt);
    }
    return 0;
}
