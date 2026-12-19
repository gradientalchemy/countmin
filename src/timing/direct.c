/* Finite-size CU-S simulation with uniform d-subset hashes (Supplement S13). */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

static uint64_t sm_state;
static inline uint64_t splitmix64_next(void) {
    uint64_t z = (sm_state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
static inline uint64_t mix64(uint64_t x) {
    x += 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}
static void hash_cells(uint64_t keytag, int d, int m, int *out) {
    uint64_t h = mix64(keytag);
    for (int j = 0; j < d; j++) {
        int c;
        int collision;
        do {
            h = mix64(h ^ (0x9E3779B97F4A7C15ULL * (uint64_t)(j + 1)));
            c = (int)(h % (uint64_t)m);
            collision = 0;
            for (int k = 0; k < j; k++)
                if (out[k] == c) {
                    collision = 1;
                    break;
                }
        } while (collision);
        out[j] = c;
    }
}
int main(int argc, char **argv) {
    /* args: m alpha beta Lambda trials seed d [light_rep] */
    if (argc < 8) {
        fprintf(stderr, "usage: m alpha beta Lambda trials seed d [light_rep]\n");
        return 1;
    }
    int m = atoi(argv[1]);
    double alpha = atof(argv[2]), beta = atof(argv[3]), Lambda = atof(argv[4]);
    int trials = atoi(argv[5]);
    uint64_t seed = strtoull(argv[6], NULL, 10);
    int d = atoi(argv[7]);
    int light_rep = (argc >= 9) ? atoi(argv[8]) : 1;
    if (light_rep < 1)
        light_rep = 1;
    int n_h = (int)llround(alpha * m);
    double ch_exact = beta * Lambda / alpha;
    int c_h = (int)llround(ch_exact);
    long long T = (long long)llround(Lambda * m);
    long long n_l = T - (long long)n_h * c_h;
    if (n_l < 0) {
        fprintf(stderr, "bad params\n");
        return 1;
    }
    if (n_l % light_rep != 0) {
        fprintf(stderr, "n_l=%lld not divisible by light_rep=%d\n", n_l, light_rep);
        return 1;
    }
    long long n_lk = n_l / light_rep;
    fprintf(stderr,
            "m=%d alpha=%.6g beta=%.6g Lambda=%.6g d=%d n_h=%d c_h=%d (exact %.6f) T=%lld n_l=%lld "
            "light_rep=%d n_lk=%lld\n",
            m, alpha, beta, Lambda, d, n_h, c_h, ch_exact, T, n_l, light_rep, n_lk);
    int *loads = malloc(sizeof(int) * m);
    unsigned char *isheavy = malloc(m);
    int *hist = malloc(sizeof(int) * 200000); /* exact load counts */
    long long *events = malloc(sizeof(long long) * T);
    if (!loads || !isheavy || !hist || !events) {
        fprintf(stderr, "oom\n");
        return 1;
    }
    double *UE_trial = malloc(sizeof(double) * trials);
    double sumUE = 0, sumUE2 = 0, sumCleanMean = 0, sumHeavyMean = 0, sumAllMean = 0, sumHeavyFrac = 0;
    double sumCleanUE = 0, sumHeavyUE = 0;
    struct timespec ts0, ts1;
    clock_gettime(CLOCK_MONOTONIC, &ts0);
    for (int tr = 0; tr < trials; tr++) {
        sm_state = seed + 1000003ULL * (uint64_t)tr;
        memset(loads, 0, sizeof(int) * m);
        memset(isheavy, 0, m);
        memset(hist, 0, sizeof(int) * 200000);
        hist[0] = m;
        /* heavy key hashes stored */
        int *hh = malloc(sizeof(int) * n_h * d);
        for (int k = 0; k < n_h; k++) {
            int cells[8];
            hash_cells((uint64_t)k + (uint64_t)tr * 1000000007ULL + seed * 31ULL, d, m, cells);
            for (int j = 0; j < d; j++) {
                hh[k * d + j] = cells[j];
                isheavy[cells[j]] = 1;
            }
        }
        int hcells = 0;
        for (int i = 0; i < m; i++)
            if (isheavy[i])
                hcells++;
        /* Heavy keys occupy [0, nh); singleton keys follow. */
        long long pos = 0;
        for (int k = 0; k < n_h; k++)
            for (int r = 0; r < c_h; r++)
                events[pos++] = (long long)k;
        for (long long k = 0; k < n_lk; k++)
            for (int r = 0; r < light_rep; r++)
                events[pos++] = (long long)(n_h + k);
        /* shuffle */
        for (long long i = T - 1; i > 0; i--) {
            long long j = (long long)(splitmix64_next() % (uint64_t)(i + 1));
            long long tmp = events[i];
            events[i] = events[j];
            events[j] = tmp;
        }
        int maxload = 0;
        for (long long e = 0; e < T; e++) {
            long long kid = events[e];
            int cells[8];
            if (kid < n_h) {
                for (int j = 0; j < d; j++)
                    cells[j] = hh[kid * d + j];
            } else {
                uint64_t tag = (uint64_t)(kid - n_h) + (uint64_t)tr * 2000000011ULL + seed * 131ULL;
                hash_cells(tag, d, m, cells);
            }
            int mn = loads[cells[0]];
            for (int j = 1; j < d; j++)
                if (loads[cells[j]] < mn)
                    mn = loads[cells[j]];
            for (int j = 0; j < d; j++) {
                int c = cells[j];
                if (loads[c] == mn) {
                    int old = loads[c];
                    hist[old]--;
                    hist[old + 1]++;
                    loads[c] = old + 1;
                    if (old + 1 > maxload)
                        maxload = old + 1;
                }
            }
        }
        /* tails: M_k = sum_{l>=k} hist[l]; use long double for ratio */
        int s_clean = m - hcells;
        double ue = 0, ue_clean = 0, ue_heavy = 0;
        /* need split hist by clean/heavy: recompute clean histogram */
        int histc[200000];
        memset(histc, 0, sizeof(int) * 200000);
        for (int i = 0; i < m; i++)
            histc[loads[i]]++;
        long long Mh_k = 0;
        long long M_k = 0, Mc_k = 0;
        double denom = (double)m * (m - 1) * (m - 2);
        double denomc = s_clean > 2 ? (double)s_clean * (s_clean - 1) * (s_clean - 2) : 1.0;
        /* heavy exact histogram */
        int histh[200000];
        memset(histh, 0, sizeof(int) * 200000);
        for (int i = 0; i < m; i++)
            if (isheavy[i])
                histh[loads[i]]++;
        for (int k = maxload; k >= 1; k--) {
            M_k += hist[k];
            Mh_k += histh[k];
            Mc_k = M_k - Mh_k;
            if (M_k >= d)
                ue += (double)M_k * ((double)M_k - 1) * (M_k - 2) / denom;
            if (Mc_k >= d && s_clean >= d)
                ue_clean += (double)Mc_k * (Mc_k - 1) * (Mc_k - 2) / denomc;
            if (Mh_k >= d && hcells >= d)
                ue_heavy += (double)Mh_k * (Mh_k - 1) * (Mh_k - 2) /
                            ((double)hcells * (hcells - 1) * (hcells - 2));
        }
        double cleanmean = 0, heavymean = 0;
        for (int i = 0; i < m; i++) {
            if (isheavy[i])
                heavymean += loads[i];
            else
                cleanmean += loads[i];
        }
        cleanmean = s_clean ? cleanmean / s_clean : 0;
        heavymean = hcells ? heavymean / hcells : 0;
        double allmean = heavymean * ((double)hcells / m) + cleanmean * ((double)s_clean / m);
        UE_trial[tr] = ue;
        sumUE += ue;
        sumUE2 += ue * ue;
        sumCleanMean += cleanmean;
        sumHeavyMean += heavymean;
        sumAllMean += allmean;
        sumHeavyFrac += (double)hcells / m;
        sumCleanUE += ue_clean;
        sumHeavyUE += ue_heavy;
        printf("{\"trial\":%d,\"UE\":%.10g,\"UE_clean\":%.10g,\"UE_heavy\":%.10g,\"clean_mean\":%.10g,"
               "\"heavy_mean\":%.10g,\"all_mean\":%.10g,\"heavy_frac\":%.10g,\"heavy_cells\":%d,"
               "\"maxload\":%d}\n",
               tr, ue, ue_clean, ue_heavy, cleanmean, heavymean, allmean, (double)hcells / m, hcells,
               maxload);
        free(hh);
    }
    double mean = sumUE / trials, var = (sumUE2 - mean * mean * trials) / (trials > 1 ? trials - 1 : 1);
    double se = trials > 1 ? sqrt(var / trials) : 0;
    clock_gettime(CLOCK_MONOTONIC, &ts1);
    double wall = (ts1.tv_sec - ts0.tv_sec) + 1e-9 * (ts1.tv_nsec - ts0.tv_nsec);
    fprintf(stderr,
            "SUMMARY trials=%d UE=%.8g se=%.4g clean_mean=%.8g heavy_mean=%.8g all_mean=%.8g "
            "heavy_frac=%.8g clean_UE=%.8g heavy_UE=%.8g wall_s=%.4g\n",
            trials, mean, se, sumCleanMean / trials, sumHeavyMean / trials, sumAllMean / trials,
            sumHeavyFrac / trials, sumCleanUE / trials, sumHeavyUE / trials, wall);
    free(loads);
    free(isheavy);
    free(hist);
    free(events);
    free(UE_trial);
    return 0;
}
