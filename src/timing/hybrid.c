/*
 * Hybrid particle and clean-tail ODE solver (Supplement S13).
 * Each component replays events in chronological order using a min-heap.
 * Both Euler and SSP-RK2 freeze the particle tail at the start of each step.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

static uint64_t rng_state;
static inline uint64_t next_u64(void) {
    uint64_t z = (rng_state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
static inline double urand(void) { return (next_u64() >> 11) * (1.0 / 9007199254740992.0); }
static int poisson_small(double lam) {
    double L = exp(-lam), p = 1.0;
    int k = 0;
    do {
        k++;
        p *= urand();
    } while (p > L);
    return k - 1;
}
static double now_s(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + 1e-9 * t.tv_nsec;
}
typedef struct {
    int load;
    double next_light;
} Cell;
typedef struct {
    int c[4];
    int idx;
} Key;
typedef struct {
    int root, c0, c1, k0, k1;
} Comp;
typedef struct {
    double t;
    int id;
} HNode; /* id>=0: light cell id; id<0: key k=-(id+1) */

static inline void sift_down(HNode *h, int n, int i) {
    HNode x = h[i];
    for (;;) {
        int l = 2 * i + 1;
        if (l >= n)
            break;
        int r = l + 1;
        int m = (r < n && h[r].t < h[l].t) ? r : l;
        if (h[m].t >= x.t)
            break;
        h[i] = h[m];
        i = m;
    }
    h[i] = x;
}

int main(int argc, char **argv) {
    /* args: N steps alpha beta Lambda ch seed d [integrator=1 euler|2 ssp-rk2] */
    if (argc < 9) {
        fprintf(stderr, "usage: N steps alpha beta Lambda ch seed d [1|2]\n");
        return 1;
    }
    double t_start = now_s();
    int N = atoi(argv[1]), K = atoi(argv[2]);
    double alpha = atof(argv[3]), beta = atof(argv[4]), Lambda = atof(argv[5]);
    int c_h = atoi(argv[6]);
    uint64_t seed = strtoull(argv[7], NULL, 10);
    int d = atoi(argv[8]);
    int integ = (argc >= 10) ? atoi(argv[9]) : 1;
    if (d > 4) {
        fprintf(stderr, "d too big\n");
        return 1;
    }
    double lam_tree = d * alpha;
    double q = exp(-d * alpha), phi = 1.0 - q;
    double lambda_l = d * (1.0 - beta) * Lambda;
    int NLEV = 4000;
    double *psi = calloc(NLEV, sizeof(double));
    double *eta = calloc(NLEV, sizeof(double));
    double *F = calloc(NLEV, sizeof(double));
    double *Fpow = calloc(NLEV, sizeof(double));
    double *psi1 = calloc(NLEV, sizeof(double));
    psi[0] = 1.0;
    eta[0] = 1.0;
    rng_state = seed;
    int cap_cells = N * 12 + 16, cap_keys = N * 8 + 16, cap_comps = N;
    Cell *cells = malloc(sizeof(Cell) * cap_cells);
    Key *keys = malloc(sizeof(Key) * cap_keys);
    Comp *comps = malloc(sizeof(Comp) * cap_comps);
    int ncells = 0, nkeys = 0;
    int *queue = malloc(sizeof(int) * cap_cells);
    for (int comp = 0; comp < N; comp++) {
        int c0 = ncells, k0 = nkeys;
        int root = ncells++;
        cells[root].load = 0;
        int D;
        do {
            D = poisson_small(lam_tree);
        } while (D < 1);
        int qt = 0;
        for (int j = 0; j < D; j++) {
            if (nkeys >= cap_keys) {
                cap_keys *= 2;
                keys = realloc(keys, sizeof(Key) * cap_keys);
            }
            if (ncells + (d - 1) >= cap_cells) {
                cap_cells *= 2;
                cells = realloc(cells, sizeof(Cell) * cap_cells);
                queue = realloc(queue, sizeof(int) * cap_cells);
            }
            int kid = nkeys++;
            keys[kid].idx = 0;
            keys[kid].c[0] = root;
            for (int t = 1; t < d; t++) {
                int cid = ncells++;
                cells[cid].load = 0;
                keys[kid].c[t] = cid;
                queue[qt++ % cap_cells] = cid;
            }
        }
        int qhead = 0;
        while (qhead < qt) {
            int cid = queue[qhead % cap_cells];
            qhead++;
            int Dc = poisson_small(lam_tree);
            for (int j = 0; j < Dc; j++) {
                if (nkeys >= cap_keys) {
                    cap_keys *= 2;
                    keys = realloc(keys, sizeof(Key) * cap_keys);
                }
                if (ncells + (d - 1) >= cap_cells) {
                    cap_cells *= 2;
                    cells = realloc(cells, sizeof(Cell) * cap_cells);
                    queue = realloc(queue, sizeof(int) * cap_cells);
                }
                int kid = nkeys++;
                keys[kid].idx = 0;
                keys[kid].c[0] = cid;
                for (int t = 1; t < d; t++) {
                    int nid = ncells++;
                    cells[nid].load = 0;
                    keys[kid].c[t] = nid;
                    queue[qt++ % cap_cells] = nid;
                }
            }
        }
        comps[comp].root = root;
        comps[comp].c0 = c0;
        comps[comp].c1 = ncells;
        comps[comp].k0 = k0;
        comps[comp].k1 = nkeys;
    }
    double *times = malloc(sizeof(double) * (size_t)nkeys * c_h);
    if (!times) {
        fprintf(stderr, "oom times\n");
        return 1;
    }
    /* exact sorted iid Uniform(0,1) order statistics via c_h+1 Exp(1) spacings */
    for (int k = 0; k < nkeys; k++) {
        double *t = times + (size_t)k * c_h;
        double sum = 0.0;
        for (int r = 0; r < c_h; r++) {
            double u = urand();
            if (u < 1e-300)
                u = 1e-300;
            sum += -log(u);
            t[r] = sum;
        }
        {
            double u = urand();
            if (u < 1e-300)
                u = 1e-300;
            sum += -log(u);
        }
        for (int r = 0; r < c_h; r++)
            t[r] /= sum;
    }
    for (int i = 0; i < ncells; i++) {
        double u = urand();
        if (u < 1e-300)
            u = 1e-300;
        cells[i].next_light = -log(u) / lambda_l;
        cells[i].load = 0;
    }
    /* per-component heaps: total initial nodes = ncells + nkeys */
    HNode *heap = malloc(sizeof(HNode) * (size_t)(ncells + nkeys));
    int *hsize = malloc(sizeof(int) * N);
    int *hoff = malloc(sizeof(int) * N);
    int *hcap = malloc(sizeof(int) * N);
    int node_pos = 0;
    for (int comp = 0; comp < N; comp++) {
        hoff[comp] = node_pos;
        int c0 = comps[comp].c0, c1 = comps[comp].c1, k0 = comps[comp].k0, k1 = comps[comp].k1;
        int n = (c1 - c0) + (k1 - k0);
        hcap[comp] = n;
        hsize[comp] = n;
        int base = node_pos;
        for (int c = c0; c < c1; c++) {
            heap[node_pos].t = cells[c].next_light;
            heap[node_pos].id = c;
            node_pos++;
        }
        for (int k = k0; k < k1; k++) {
            heap[node_pos].t = times[(size_t)k * c_h + keys[k].idx];
            heap[node_pos].id = -(k + 1);
            node_pos++;
        }
        for (int i = n / 2 - 1; i >= 0; i--)
            sift_down(heap + base, n, i);
    }
    double t_setup = now_s();
    long long total_light_events = 0, total_heavy_events = 0;
    int max_load_seen = 0;
    double du = 1.0 / K;
    double dtau = lambda_l * du;
    if (integ == 2 && dtau > 1.0) {
        fprintf(stderr, "RK2 requires lambda_l/K <= 1 for cone invariance (got %.6g)\n", dtau);
        return 3;
    }
    int MAXEV = 8192;
    (void)MAXEV;
    for (int step = 0; step < K; step++) {
        double u1 = (step + 1) * du;
        /* eta tail and F/Fpow from psi and eta at start of step */
        for (int k = 0; k < NLEV; k++)
            eta[k] = 0.0;
        for (int comp = 0; comp < N; comp++) {
            int l = cells[comps[comp].root].load;
            if (l >= NLEV)
                l = NLEV - 1;
            eta[l] += 1.0;
        }
        double acc = 0;
        for (int l = NLEV - 1; l >= 0; l--) {
            acc += eta[l];
            eta[l] = acc / N;
        }
        eta[0] = 1.0;
        F[0] = 1.0;
        Fpow[0] = 1.0;
        for (int n = 1; n < NLEV; n++) {
            double f = q * psi[n] + phi * eta[n];
            if (f < 0)
                f = 0;
            if (f > 1)
                f = 1;
            F[n] = f;
            Fpow[n] = (d == 2) ? f : (d == 3 ? f * f : (d == 4 ? f * f * f : pow(f, (double)(d - 1))));
        }
        /* process each component's events in (u0,u1] chronologically via its min-heap */
        for (int comp = 0; comp < N; comp++) {
            HNode *hp = heap + hoff[comp];
            int hs = hsize[comp];
            if (hs == 0)
                continue;
            while (hp[0].t < u1) {
                HNode e = hp[0];
                if (e.id >= 0) {
                    int cid = e.id;
                    int y = cells[cid].load;
                    double p = (y < NLEV) ? Fpow[y] : 0.0;
                    if (urand() < p) {
                        cells[cid].load++;
                        if (cells[cid].load > max_load_seen)
                            max_load_seen = cells[cid].load;
                    }
                    double u = urand();
                    if (u < 1e-300)
                        u = 1e-300;
                    hp[0].t = e.t - log(u) / lambda_l;
                    hp[0].id = cid;
                    sift_down(hp, hs, 0);
                    total_light_events++;
                } else {
                    int kid = -(e.id + 1);
                    int *cc = keys[kid].c;
                    int mn = cells[cc[0]].load;
                    for (int j = 1; j < d; j++)
                        if (cells[cc[j]].load < mn)
                            mn = cells[cc[j]].load;
                    for (int j = 0; j < d; j++)
                        if (cells[cc[j]].load == mn) {
                            cells[cc[j]].load++;
                            if (cells[cc[j]].load > max_load_seen)
                                max_load_seen = cells[cc[j]].load;
                        }
                    total_heavy_events++;
                    keys[kid].idx++;
                    if (keys[kid].idx < c_h) {
                        hp[0].t = times[(size_t)kid * c_h + keys[kid].idx];
                        hp[0].id = e.id;
                        sift_down(hp, hs, 0);
                    } else {
                        hs--;
                        if (hs > 0) {
                            hp[0] = hp[hs];
                            sift_down(hp, hs, 0);
                        }
                        hsize[comp] = hs;
                    }
                }
            }
        }
        /* advance psi: explicit Euler, or SSP-RK2 (Heun) with eta frozen at step start */
        if (integ == 1) {
            double cfl = dtau;
            for (int n = NLEV - 1; n >= 1; n--) {
                double prev = (n == 1) ? 1.0 : psi[n - 1];
                double p = Fpow[n - 1];
                psi[n] += cfl * (prev - psi[n]) * p;
                if (psi[n] < 0)
                    psi[n] = 0;
            }
        } else {
            double cfl = dtau;
            /* stage 1: Euler with Fpsi(psi,eta) */
            for (int n = NLEV - 1; n >= 1; n--) {
                double prev = (n == 1) ? 1.0 : psi[n - 1];
                psi1[n] = psi[n] + cfl * (prev - psi[n]) * Fpow[n - 1];
                if (psi1[n] < 0)
                    psi1[n] = 0;
                if (psi1[n] > 1)
                    psi1[n] = 1;
            }
            /* stage 2: Euler from psi1 with F rebuilt from psi1 and same eta */
            double F1p_prev = 1.0;
            /* descending n needs F(psi1)_{n-1}; compute each on the fly from psi1[n-1] */
            double *F1 = F; /* reuse F buffer (particle Fpow already consumed for step) */
            for (int n = 1; n < NLEV; n++) {
                double f = q * psi1[n] + phi * eta[n];
                if (f < 0)
                    f = 0;
                if (f > 1)
                    f = 1;
                F1[n] = (d == 2) ? f : (d == 3 ? f * f : (d == 4 ? f * f * f : pow(f, (double)(d - 1))));
            }
            for (int n = NLEV - 1; n >= 1; n--) {
                double prev = (n == 1) ? 1.0 : psi1[n - 1];
                double p = F1[n - 1];
                double p2 = psi1[n] + cfl * (prev - psi1[n]) * p;
                if (p2 < 0)
                    p2 = 0;
                if (p2 > 1)
                    p2 = 1;
                psi[n] = 0.5 * (psi[n] + p2);
            }
            (void)F1p_prev;
        }
    }
    /* final eta from root loads */
    for (int k = 0; k < NLEV; k++)
        eta[k] = 0.0;
    for (int comp = 0; comp < N; comp++) {
        int l = cells[comps[comp].root].load;
        if (l >= NLEV)
            l = NLEV - 1;
        eta[l] += 1.0;
    }
    double acc = 0;
    for (int l = NLEV - 1; l >= 0; l--) {
        acc += eta[l];
        eta[l] = acc / N;
    }
    eta[0] = 1.0;
    double UE = 0, cleanmean = 0, heavymean = 0;
    for (int k = 1; k < NLEV; k++) {
        double p = q * psi[k] + phi * eta[k];
        if (p > 0)
            UE += (d == 2) ? p * p : (d == 3 ? p * p * p : pow(p, (double)d));
    }
    for (int k = 1; k < NLEV; k++) {
        cleanmean += psi[k];
        heavymean += eta[k];
    }
    double tail_check = psi[NLEV - 1];
    double t_end = now_s();
    printf("{\"N\":%d,\"steps\":%d,\"alpha\":%.10g,\"beta\":%.10g,\"Lambda\":%.10g,\"ch\":%d,\"seed\":%"
           "llu,\"d\":%d,\"integ\":%d,\"q\":%.10g,\"phi\":%.10g,"
           "\"UE\":%.10g,\"clean_mean\":%.10g,\"heavy_mean\":%.10g,\"max_load\":%d,\"psi_tail\":%.6g,"
           "\"eta_tail\":%.6g,"
           "\"avg_cells\":%.6g,\"avg_keys\":%.6g,\"light_events\":%lld,\"heavy_events\":%lld,\"setup_"
           "s\":%.4g,\"sim_s\":%.4g,\"total_s\":%.4g}\n",
           N, K, alpha, beta, Lambda, c_h, (unsigned long long)seed, d, integ, q, phi, UE, cleanmean,
           heavymean, max_load_seen, tail_check, eta[NLEV - 1], (double)ncells / N, (double)nkeys / N,
           total_light_events, total_heavy_events, t_setup - t_start, t_end - t_setup, t_end - t_start);
    return 0;
}
