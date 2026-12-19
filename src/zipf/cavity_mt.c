/*
 * Solve the cavity fixed point by Picard iteration with common random numbers.
 * Replay marked singleton and repeated-key events to estimate the heavy tail.
 * Integrate the clean tail with RK4, then mix the two tails for the next iterate.
 * Multiplicities follow the truncated Zipf profile; keys above M are deleted.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

static uint64_t s[4];
static inline uint64_t rotl(const uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static uint64_t next64(void) {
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
static void seed_rng(uint64_t x) {
    for (int i = 0; i < 4; i++) {
        uint64_t z = (x += 0x9E3779B97F4A7C15ULL);
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        s[i] = z ^ (z >> 31);
    }
}
static inline double U(void) { return (double)(next64() >> 11) * 0x1.0p-53; }
static int poisson(double lam) { /* exact: sum of chunks via inversion */
    int tot = 0;
    while (lam > 0) {
        double l = lam > 8.0 ? 8.0 : lam;
        lam -= l;
        double u = U(), pr = exp(-l), cdf = pr;
        int k = 0;
        while (u > cdf) {
            k++;
            pr *= l / k;
            cdf += pr;
            if (k > 200)
                break;
        }
        tot += k;
    }
    return tot;
}

typedef struct {
    double t;
    int type;
    int a;
    double mark;
} Ev; /* type 0: heavy key a; 1: singleton hit at cell a */
static int cmpev(const void *x, const void *y) {
    double a = ((const Ev *)x)->t, b = ((const Ev *)y)->t;
    return (a > b) - (a < b);
}

static Ev *ev;
static long nev, evcap;
static int *kc;
static long nkey, kcap; /* key cells, d per key (global cell ids) */
static double *hor;
static long ncell, ccap;
static long *pev0, *pevn, *pcell0; /* per particle: event offset/count, root cell id */

static void push_ev(double t, int type, int a, double mark) {
    if (nev >= evcap) {
        evcap = evcap * 2 + 4096;
        ev = realloc(ev, sizeof(Ev) * evcap);
        if (!ev) {
            fprintf(stderr, "oom\n");
            exit(1);
        }
    }
    ev[nev].t = t;
    ev[nev].type = type;
    ev[nev].a = a;
    ev[nev].mark = mark;
    nev++;
}
static long new_cell(double h) {
    if (ncell >= ccap) {
        ccap = ccap * 2 + 4096;
        hor = realloc(hor, sizeof(double) * ccap);
        if (!hor) {
            fprintf(stderr, "oom\n");
            exit(1);
        }
    }
    hor[ncell] = h;
    return ncell++;
}

static int ntype;
static int *tc;
static double *tcdf;
static int draw_type(void) {
    double u = U() * tcdf[ntype - 1];
    int lo = 0, hi = ntype - 1;
    while (lo < hi) {
        int mid = (lo + hi) / 2;
        if (tcdf[mid] >= u)
            hi = mid;
        else
            lo = mid + 1;
    }
    return tc[lo];
}
int main(int argc, char **argv) {
    if (argc < 8) {
        fprintf(stderr, "usage: cavity_mt d profile_file M N G Nmax seed\n");
        return 1;
    }
    int d = atoi(argv[1]);
    int Mtr = atoi(argv[3]);
    long N = atol(argv[4]);
    int G = atoi(argv[5]);
    int Nmax = atoi(argv[6]);
    uint64_t seed = strtoull(argv[7], NULL, 10);
    double gam = 0, alpha = 0, mass = 0;
    {
        FILE *f = fopen(argv[2], "r");
        char line[256];
        tc = malloc(sizeof(int) * 2000000);
        tcdf = malloc(sizeof(double) * 2000000);
        while (fgets(line, sizeof line, f)) {
            if (line[0] == '#')
                continue;
            if (!strncmp(line, "gamma", 5)) {
                gam = atof(line + 6);
                continue;
            }
            int c;
            double a;
            if (sscanf(line, "%d %lf", &c, &a) == 2 && c >= 2 && c <= Mtr && a > 0) {
                alpha += a;
                mass += c * a;
                tc[ntype] = c;
                tcdf[ntype] = alpha;
                ntype++;
            }
        }
        fclose(f);
    }
    int ch = 0;
    double *stbuf = malloc(sizeof(double) * (Mtr + 1));
    double lh = d * alpha, ll = d * gam, q = exp(-lh), phi = 1.0 - q;
    seed_rng(seed);
    pev0 = malloc(sizeof(long) * N);
    pevn = malloc(sizeof(long) * N);
    pcell0 = malloc(sizeof(long) * N);
    long *stack = malloc(sizeof(long) * 10000000);
    long maxcells = 0;
    double sumcells = 0;
    /* draw particles. */
    for (long p = 0; p < N; p++) {
        long e0 = nev, c0 = ncell;
        long root = new_cell(1.0);
        long sp = 0;
        stack[sp++] = root;
        while (sp > 0) {
            long v = stack[--sp];
            double h = hor[v];
            int ns = poisson(ll * h);
            for (int i = 0; i < ns; i++)
                push_ev(U() * h, 1, (int)v, U());
            int K;
            if (v == root) {
                do {
                    K = poisson(lh);
                } while (K == 0);
            } else
                K = poisson(lh);
            for (int k = 0; k < K; k++) {
                double *st = stbuf;
                int nk = 0;
                double mx = 0;
                ch = draw_type();
                for (int j = 0; j < ch; j++) {
                    double t = U();
                    if (t < h) {
                        st[nk++] = t;
                        if (t > mx)
                            mx = t;
                    }
                }
                if (nk == 0)
                    continue;
                if (nkey >= kcap) {
                    kcap = kcap * 2 + 4096;
                    kc = realloc(kc, sizeof(int) * kcap * d);
                }
                long key = nkey++;
                kc[key * d] = (int)v;
                for (int j = 1; j < d; j++) {
                    long w = new_cell(mx);
                    kc[key * d + j] = (int)w;
                    stack[sp++] = w;
                }
                for (int j = 0; j < nk; j++)
                    push_ev(st[j], 0, (int)key, 0.0);
            }
        }
        pev0[p] = e0;
        pevn[p] = nev - e0;
        pcell0[p] = root;
        qsort(ev + e0, nev - e0, sizeof(Ev), cmpev);
        long nc = ncell - c0;
        sumcells += nc;
        if (nc > maxcells)
            maxcells = nc;
    }
    int L = Nmax + 1;
    double *P = calloc((size_t)L * (G + 1), sizeof(double)); /* P[n*(G+1)+g] */
    double *Pn = calloc((size_t)L * (G + 1), sizeof(double));
    double *eta = calloc((size_t)L * (G + 1), sizeof(double));
    double *psi = calloc((size_t)L * (G + 1), sizeof(double));
    long *on = calloc((size_t)L * (G + 2), sizeof(long));
    int *load = calloc(ncell, sizeof(int));
    for (int g = 0; g <= G; g++)
        P[g] = 1.0; /* p_0 = 1; p_n = 0 initially */
    int it;
    double diff = 1;
    for (it = 1; it <= 200 && diff > 1e-12; it++) {
        memset(on, 0, sizeof(long) * L * (G + 2));
        memset(load, 0, sizeof(int) * ncell);
        for (long p = 0; p < N; p++) {
            long r = pcell0[p];
            for (long i = pev0[p]; i < pev0[p] + pevn[p]; i++) {
                Ev *e = ev + i;
                if (e->type == 0) {
                    int *c = kc + (long)e->a * d;
                    int mn = load[c[0]];
                    for (int j = 1; j < d; j++)
                        if (load[c[j]] < mn)
                            mn = load[c[j]];
                    for (int j = 0; j < d; j++)
                        if (load[c[j]] == mn) {
                            load[c[j]]++;
                            if (c[j] == r && load[r] <= Nmax) {
                                int g = (int)ceil(e->t * G);
                                on[(long)load[r] * (G + 2) + g]++;
                            }
                        }
                } else {
                    int v = e->a, y = load[v];
                    double py = 0;
                    if (y < Nmax) {
                        double x = e->t * G;
                        int g = (int)x;
                        if (g >= G)
                            g = G - 1;
                        double f = x - g;
                        py = P[(long)y * (G + 1) + g] * (1 - f) + P[(long)y * (G + 1) + g + 1] * f;
                    }
                    if (e->mark <= pow(py, d - 1)) {
                        load[v]++;
                        if (v == r && load[r] <= Nmax) {
                            int g = (int)ceil(e->t * G);
                            on[(long)load[r] * (G + 2) + g]++;
                        }
                    }
                }
            }
        }
        for (int n = 0; n < L; n++) {
            long acc = 0;
            for (int g = 0; g <= G; g++) {
                acc += on[(long)n * (G + 2) + g];
                eta[(long)n * (G + 1) + g] = n == 0 ? 1.0 : (double)acc / N;
            }
        }
        /* psi via RK4 with linear-in-time p */
        for (int n = 0; n < L; n++)
            psi[(long)n * (G + 1)] = n == 0 ? 1.0 : 0.0;
        double hstep = 1.0 / G;
        double *y0 = malloc(sizeof(double) * L), *k1 = malloc(sizeof(double) * L),
               *k2 = malloc(sizeof(double) * L), *k3 = malloc(sizeof(double) * L),
               *k4 = malloc(sizeof(double) * L), *yt = malloc(sizeof(double) * L);
        for (int g = 0; g < G; g++) {
            for (int n = 0; n < L; n++)
                y0[n] = psi[(long)n * (G + 1) + g];
#define PV(n, frac) (P[(long)(n) * (G + 1) + g] * (1 - (frac)) + P[(long)(n) * (G + 1) + g + 1] * (frac))
#define RHS(out, yy, frac)                                                                              \
    {                                                                                                   \
        out[0] = 0;                                                                                     \
        for (int n = 1; n < L; n++)                                                                     \
            out[n] = ll * (yy[n - 1] - yy[n]) * pow(PV(n - 1, frac), d - 1);                            \
    }
            RHS(k1, y0, 0.0);
            for (int n = 0; n < L; n++)
                yt[n] = y0[n] + 0.5 * hstep * k1[n];
            RHS(k2, yt, 0.5);
            for (int n = 0; n < L; n++)
                yt[n] = y0[n] + 0.5 * hstep * k2[n];
            RHS(k3, yt, 0.5);
            for (int n = 0; n < L; n++)
                yt[n] = y0[n] + hstep * k3[n];
            RHS(k4, yt, 1.0);
            for (int n = 0; n < L; n++)
                psi[(long)n * (G + 1) + g + 1] =
                    n == 0 ? 1.0 : y0[n] + hstep / 6 * (k1[n] + 2 * k2[n] + 2 * k3[n] + k4[n]);
        }
        free(y0);
        free(k1);
        free(k2);
        free(k3);
        free(k4);
        free(yt);
        diff = 0;
        for (int n = 0; n < L; n++)
            for (int g = 0; g <= G; g++) {
                long idx = (long)n * (G + 1) + g;
                double v = n == 0 ? 1.0 : q * psi[idx] + phi * eta[idx];
                double dd = fabs(v - P[idx]);
                if (dd > diff)
                    diff = dd;
                Pn[idx] = v;
            }
        double *tmp = P;
        P = Pn;
        Pn = tmp;
    }
    double UE = 0;
    for (int n = 1; n < L; n++)
        UE += pow(P[(long)n * (G + 1) + G], d);
    printf("d=%d M=%d alphaH=%.10f gamma=%.10f massH=%.10f N=%ld G=%d Nmax=%d seed=%llu iters=%d "
           "lastdiff=%.3e meancells=%.3f maxcells=%ld\n",
           d, Mtr, alpha, gam, mass, N, G, Nmax, (unsigned long long)seed, it - 1, diff, sumcells / N,
           maxcells);
    printf("UE %.8f\n", UE);
    printf("p   ");
    for (int n = 1; n <= 8; n++)
        printf(" %.6f", P[(long)n * (G + 1) + G]);
    printf("\n");
    printf("eta ");
    for (int n = 1; n <= 8; n++)
        printf(" %.6f", eta[(long)n * (G + 1) + G]);
    printf("\n");
    printf("psi ");
    for (int n = 1; n <= 8; n++)
        printf(" %.6f", psi[(long)n * (G + 1) + G]);
    printf("\n");
    printf("tailP_Nmax %.3e\n", P[(long)Nmax * (G + 1) + G]);
    {
        double tau = d * (gam + mass);
        double pt = P[(long)Nmax * (G + 1) + G];
        printf("level_tail_bound %.3e\n", pow(pt, d - 1) * tau);
    }
    return 0;
}
