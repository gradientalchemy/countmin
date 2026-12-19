/*
 * Compare variable- and fixed-width designs at matched allocated bytes.
 * Arms in each workload share the event stream, hash salt and hash degree.
 * The bytes_* fields account for the actual allocated sketch arrays.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <limits.h>
#include <sys/resource.h>

#define BETA_SALT 0xD1B54A32D192ED03ULL
#define EMPTY_KEY UINT64_MAX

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
static void hash_cells(uint64_t tag, int d, int m, int *out) {
    uint64_t h = mix64(tag);
    for (int j = 0; j < d; j++) {
        int c, coll;
        do {
            h = mix64(h ^ (0x9E3779B97F4A7C15ULL * (uint64_t)(j + 1)));
            c = (int)(h % (uint64_t)m);
            coll = 0;
            for (int k = 0; k < j; k++)
                if (out[k] == c) {
                    coll = 1;
                    break;
                }
        } while (coll);
        out[j] = c;
    }
}
static double now_s(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}
static long rss_kb(void) {
    struct rusage ru;
    getrusage(RUSAGE_SELF, &ru);
    return ru.ru_maxrss;
}
static double denom_for(int m, int d) {
    double den = 1.0;
    for (int j = 0; j < d; j++)
        den *= (double)(m - j);
    return den;
}
static double combd_ratio(long long a, int d, double denom) {
    if (a < d)
        return 0.0;
    double x = (double)a;
    if (d == 2)
        return x * (x - 1.0) / denom;
    if (d == 3)
        return x * (x - 1.0) * (x - 2.0) / denom;
    if (d == 4)
        return x * (x - 1.0) * (x - 2.0) * (x - 3.0) / denom;
    double r = 1.0;
    for (int j = 0; j < d; j++)
        r *= (x - j);
    return r / denom;
}
static inline unsigned get_cell(void *a, int w, size_t i) {
    if (w == 1)
        return ((uint8_t *)a)[i];
    if (w == 2)
        return ((uint16_t *)a)[i];
    return ((uint32_t *)a)[i];
}
static inline void set_cell(void *a, int w, size_t i, unsigned v) {
    if (w == 1)
        ((uint8_t *)a)[i] = (uint8_t)v;
    else if (w == 2)
        ((uint16_t *)a)[i] = (uint16_t)v;
    else
        ((uint32_t *)a)[i] = v;
}
static inline unsigned cap_for(int w) {
    if (w == 1)
        return 255u;
    if (w == 2)
        return 65535u;
    return UINT32_MAX;
}
static void cu_update(void *arr, int w, int m, int d, uint64_t tag, unsigned cap, long long *sat,
                      unsigned *maxload) {
    int cells[8];
    hash_cells(tag, d, m, cells);
    unsigned mn = get_cell(arr, w, cells[0]);
    for (int j = 1; j < d; j++) {
        unsigned v = get_cell(arr, w, cells[j]);
        if (v < mn)
            mn = v;
    }
    for (int j = 0; j < d; j++) {
        int c = cells[j];
        if (get_cell(arr, w, c) == mn) {
            if (mn < cap) {
                set_cell(arr, w, c, mn + 1);
                if (mn + 1 > *maxload)
                    *maxload = mn + 1;
            } else
                (*sat)++;
        }
    }
}
static unsigned cu_est(void *arr, int w, int m, int d, uint64_t tag) {
    int cells[8];
    hash_cells(tag, d, m, cells);
    unsigned mn = get_cell(arr, w, cells[0]);
    for (int j = 1; j < d; j++) {
        unsigned v = get_cell(arr, w, cells[j]);
        if (v < mn)
            mn = v;
    }
    return mn;
}

/* ---- minimal 8-bit + overflow metadata arm (cu8ovf) ----
   Base array: m uint8_t cells. A cell value v<255 is the true count. A cell
   at 255 has true count 255+extra, where extra is stored in a fixed-capacity
   open-addressing table keyed by the cell index (NOT by key id). Each 32-bit
   entry packs (cell_index << 14) | extra, extra in [1,16383]; entry 0 is empty.
   The table capacity C is a fixed function of the byte budget B only:
   largest power of two with 4*C <= floor(B/8); bytes_total = m + 4*C, m=B-4*C.
   If the table is full or extra reaches 16383, the increment is blocked and
   counted explicitly (table_full / count_cap); no hidden saturation and no
   oracle allocation. Exact CU semantics whenever both counters are zero. */
#define OVF_IDX_MAX ((1u << 30) - 1u)

typedef struct {
    uint32_t *tab;
    uint32_t cap, mask, count;
    int idx_bits, extra_bits;
    uint32_t extra_mask, extra_max;
    long long lookups, probes, inserts, table_full, count_cap;
} Ovf;

static void ovf_init(Ovf *o, uint32_t cap, int m) {
    memset(o, 0, sizeof(*o));
    o->cap = cap;
    o->mask = cap - 1u;
    int ib = 1;
    while (ib < 30 && (1u << ib) < (uint32_t)m)
        ib++;
    if ((1u << ib) < (uint32_t)m || ib >= 31) {
        fprintf(stderr, "ovf index bits overflow\n");
        exit(1);
    }
    o->idx_bits = ib;
    o->extra_bits = 32 - ib;
    o->extra_mask = (o->extra_bits >= 32) ? 0xFFFFFFFFu : ((1u << o->extra_bits) - 1u);
    o->extra_max = o->extra_mask;
    o->tab = calloc((size_t)cap, sizeof(uint32_t));
    if (!o->tab) {
        fprintf(stderr, "oom ovf\n");
        exit(1);
    }
}
static void ovf_free(Ovf *o) {
    if (o->tab) {
        free(o->tab);
        o->tab = NULL;
    }
}

static inline uint32_t ovf_slot(const Ovf *o, uint32_t idx, int *found, uint32_t *probes) {
    uint32_t h = (uint32_t)(mix64((uint64_t)idx * 0x9E3779B97F4A7C15ULL) & (uint64_t)o->mask);
    for (uint32_t p = 1; p <= o->cap; p++) {
        uint32_t e = o->tab[h];
        if (e == 0u) {
            *found = 0;
            *probes = p;
            return h;
        }
        if ((e >> o->extra_bits) == idx) {
            *found = 1;
            *probes = p;
            return h;
        }
        h = (h + 1u) & o->mask;
    }
    *found = 0;
    *probes = o->cap;
    return h;
}
static inline unsigned ovf_get_quiet(const Ovf *o, uint32_t idx) {
    int found;
    uint32_t probes;
    uint32_t slot = ovf_slot(o, idx, &found, &probes);
    return found ? (o->tab[slot] & o->extra_mask) : 0u;
}
static inline unsigned ovf_get_stats(Ovf *o, uint32_t idx) {
    int found;
    uint32_t probes;
    uint32_t slot = ovf_slot(o, idx, &found, &probes);
    o->lookups++;
    o->probes += probes;
    return found ? (o->tab[slot] & o->extra_mask) : 0u;
}
static inline int ovf_inc(Ovf *o, uint32_t idx) {
    int found;
    uint32_t probes;
    uint32_t slot = ovf_slot(o, idx, &found, &probes);
    o->lookups++;
    o->probes += probes;
    if (found) {
        uint32_t ex = o->tab[slot] & o->extra_mask;
        if (ex < o->extra_max) {
            o->tab[slot] = (idx << o->extra_bits) | (ex + 1u);
            return 1;
        }
        o->count_cap++;
        return 0;
    }
    if (o->count >= o->cap) {
        o->table_full++;
        return 0;
    }
    o->tab[slot] = (idx << o->extra_bits) | 1u;
    o->count++;
    o->inserts++;
    return 1;
}
static inline void cu8ovf_update(uint8_t *arr, int m, int d, uint64_t tag, Ovf *o, long long *sat,
                                 unsigned *maxload) {
    int cells[8];
    hash_cells(tag, d, m, cells);
    unsigned base[8], val[8];
    int any255 = 0;
    for (int j = 0; j < d; j++) {
        base[j] = arr[cells[j]];
        if (base[j] == 255u)
            any255 = 1;
    }
    if (!any255) {
        unsigned mn = base[0];
        for (int j = 1; j < d; j++)
            if (base[j] < mn)
                mn = base[j];
        for (int j = 0; j < d; j++)
            if (base[j] == mn)
                arr[cells[j]] = (uint8_t)(mn + 1u);
        if (mn + 1u > *maxload)
            *maxload = mn + 1u;
        return;
    }
    for (int j = 0; j < d; j++) {
        if (base[j] < 255u)
            val[j] = base[j];
        else
            val[j] = 255u + ovf_get_stats(o, (uint32_t)cells[j]);
    }
    unsigned mn = val[0];
    for (int j = 1; j < d; j++)
        if (val[j] < mn)
            mn = val[j];
    int any_inc = 0;
    for (int j = 0; j < d; j++)
        if (val[j] == mn) {
            if (base[j] < 255u) {
                arr[cells[j]] = (uint8_t)(base[j] + 1u);
                any_inc = 1;
            } else {
                if (ovf_inc(o, (uint32_t)cells[j]))
                    any_inc = 1;
                else
                    (*sat)++;
            }
        }
    if (any_inc && mn + 1u > *maxload)
        *maxload = mn + 1u;
}
static unsigned cu8ovf_est(const uint8_t *arr, int m, int d, uint64_t tag, const Ovf *o) {
    int cells[8];
    hash_cells(tag, d, m, cells);
    unsigned mn = UINT_MAX;
    for (int j = 0; j < d; j++) {
        unsigned b = arr[cells[j]];
        unsigned v = (b < 255u) ? b : (255u + ovf_get_quiet(o, (uint32_t)cells[j]));
        if (v < mn)
            mn = v;
    }
    return mn;
}
static void fill_hist_metrics_ovf(const uint8_t *arr, int m, int d, unsigned maxload, const Ovf *o,
                                  double *UE) {
    if (m < d) {
        *UE = 0.0;
        return;
    }
    uint32_t *hist = calloc((size_t)maxload + 2, sizeof(uint32_t));
    if (!hist) {
        fprintf(stderr, "oom hist\n");
        exit(1);
    }
    for (int i = 0; i < m; i++) {
        unsigned b = arr[i];
        unsigned v = (b < 255u) ? b : (255u + ovf_get_quiet(o, (uint32_t)i));
        if (v <= maxload)
            hist[v]++;
        else
            hist[maxload + 1]++;
    }
    double den = denom_for(m, d);
    long long Mk = 0;
    double ue = 0.0;
    for (long long k = (long long)maxload; k >= 1; k--) {
        Mk += hist[k];
        ue += combd_ratio(Mk, d, den);
    }
    *UE = ue;
    free(hist);
}

typedef struct {
    const char *arm;
    int type;       /* 0 CU, 1 SEP, 2 ASHCU, 3 ELASTIC, 4 CU_DIAG */
    int w;          /* storage light width bytes */
    int declared_w; /* intended width bytes */
    int m;          /* light cells */
    unsigned cap;
    int entry;
    int K;
    int D, ways, theta;
    int m1, lam;
    int diag;
    int eq_counter;
    int ovf_cap, ovf_bytes;
    double budget;
    int bytes_light, bytes_heavy, bytes_meta, bytes_total;
} Arm;

typedef struct {
    int is_two;
    int d;
    int n_keys;
    int n_h, c_h;
    long long n_l;
    int K;
    double alpha, beta, Lambda, s;
    const char *order;
    uint32_t *events;
    long long T;
    uint8_t *isheavy;
    uint32_t *true_counts; /* Zipf/trace; NULL for two */
    int V;
} Stream;

static inline int is_heavy_key(const Stream *st, uint32_t kid) {
    if (st->is_two)
        return (int)kid < st->n_h;
    return st->isheavy[kid];
}
static inline uint64_t key_tag(const Stream *st, uint32_t kid, int tr, uint64_t seed) {
    if (st->is_two) {
        if ((int)kid < st->n_h)
            return (uint64_t)kid + (uint64_t)tr * 1000000007ULL + seed * 31ULL;
        return (uint64_t)(kid - (uint32_t)st->n_h) + (uint64_t)tr * 2000000011ULL + seed * 131ULL;
    }
    return (uint64_t)kid + (uint64_t)tr * 3000000019ULL + seed * 17ULL;
}
static inline uint32_t true_count_key(const Stream *st, uint32_t kid) {
    if (st->is_two)
        return (uint32_t)st->c_h;
    return st->true_counts[kid];
}

typedef struct {
    double UE, light_CE, light_ARE, light_MAE, light_CE_unw, light_ARE_unw;
    double heavy_CE, heavy_ARE, heavy_MAE, heavy_CE_unw, heavy_ARE_unw;
    double heavy_exact_frac, light_exact_frac;
    long long heavy_n, light_n;
    double active_count, active_recall, active_precision;
    double evictions, promotions;
    unsigned maxload;
    long long sat_events;
    double wall_s, update_s;
    long long ovf_lookups, ovf_probes, ovf_inserts, ovf_table_full, ovf_count_cap;
    unsigned ovf_entries, ovf_cap;
    long rss;
} Out;

static void fill_hist_metrics(void *arr, int w, int m, int d, unsigned maxload, double *UE) {
    if (m < d) {
        *UE = 0.0;
        return;
    }
    uint32_t *hist = calloc((size_t)maxload + 2, sizeof(uint32_t));
    if (!hist) {
        fprintf(stderr, "oom hist\n");
        exit(1);
    }
    for (int i = 0; i < m; i++) {
        unsigned v = get_cell(arr, w, i);
        if (v <= maxload)
            hist[v]++;
        else
            hist[maxload + 1]++;
    }
    double den = denom_for(m, d);
    long long Mk = 0;
    double ue = 0.0;
    for (long long k = (long long)maxload; k >= 1; k--) {
        Mk += hist[k];
        ue += combd_ratio(Mk, d, den);
    }
    *UE = ue;
    free(hist);
}

static void run_arm(Stream *st, Arm *a, int tr, uint64_t seed, Out *out, int *heavy_keys, int n_heavy,
                    int V) {
    int d = st->d, m = a->m;
    unsigned cap = a->cap;
    unsigned maxload = 0;
    long long sat = 0, evictions = 0, promotions = 0;
    void *arr = NULL;
    uint64_t *akeys = NULL;
    uint32_t *acnt = NULL;
    uint64_t *ekey = NULL;
    uint32_t *evp = NULL, *evm = NULL;
    uint64_t *hkeys = NULL;
    uint32_t *hcounts = NULL;
    uint8_t *hmeta = NULL;
    int nsets = 0;
    Ovf ovf;
    memset(&ovf, 0, sizeof(ovf));
    if (a->type == 0 || a->type == 1 || a->type == 2 || a->type == 4 || a->type == 5) {
        arr = calloc((size_t)m * (size_t)a->w, 1);
        if (!arr) {
            fprintf(stderr, "oom arr\n");
            exit(1);
        }
    }
    if (a->type == 5) {
        ovf_init(&ovf, (uint32_t)a->ovf_cap, m);
    }
    if (a->type == 2) {
        akeys = malloc(sizeof(uint64_t) * (size_t)a->D);
        acnt = calloc((size_t)a->D, sizeof(uint32_t));
        if (!akeys || !acnt) {
            fprintf(stderr, "oom ash\n");
            exit(1);
        }
        for (int i = 0; i < a->D; i++)
            akeys[i] = EMPTY_KEY;
        nsets = a->D / a->ways;
    } else if (a->type == 3) {
        ekey = malloc(sizeof(uint64_t) * (size_t)a->m1);
        evp = calloc((size_t)a->m1, sizeof(uint32_t));
        evm = calloc((size_t)a->m1, sizeof(uint32_t));
        if (!ekey || !evp || !evm) {
            fprintf(stderr, "oom el\n");
            exit(1);
        }
        for (int i = 0; i < a->m1; i++)
            ekey[i] = EMPTY_KEY;
        arr = calloc((size_t)d * (size_t)m * (size_t)a->w, 1);
        if (!arr) {
            fprintf(stderr, "oom cm\n");
            exit(1);
        }
    }
    if (a->type == 1) {
        hkeys = malloc(sizeof(uint64_t) * (size_t)a->K);
        hcounts = calloc((size_t)a->K, sizeof(uint32_t));
        int meta = a->entry - 12;
        if (meta < 0)
            meta = 0;
        hmeta = calloc((size_t)a->K * (size_t)meta + 1, 1);
        if (!hkeys || !hcounts || !hmeta) {
            fprintf(stderr, "oom sep\n");
            exit(1);
        }
    }
    double t0 = now_s();
    double t_upd0 = now_s();
    for (long long e = 0; e < st->T; e++) {
        uint32_t kid = st->events[e];
        uint64_t tag = key_tag(st, kid, tr, seed);
        if (a->type == 0 || a->type == 4) {
            cu_update(arr, a->w, m, d, tag, cap, &sat, &maxload);
        } else if (a->type == 5) {
            cu8ovf_update((uint8_t *)arr, m, d, tag, &ovf, &sat, &maxload);
        } else if (a->type == 1) {
            if (is_heavy_key(st, kid))
                continue;
            cu_update(arr, a->w, m, d, tag, cap, &sat, &maxload);
        } else if (a->type == 2) {
            int set = (int)(mix64((uint64_t)kid ^ BETA_SALT) % (uint64_t)nsets);
            int base = set * a->ways, found = -1, empt = -1, minidx = -1;
            for (int w = 0; w < a->ways; w++) {
                int idx = base + w;
                if (akeys[idx] == (uint64_t)kid) {
                    found = idx;
                    break;
                }
                if (akeys[idx] == EMPTY_KEY && empt < 0)
                    empt = idx;
                if (minidx < 0 || acnt[idx] < acnt[minidx])
                    minidx = idx;
            }
            if (found >= 0) {
                uint32_t old = acnt[found];
                if (old < UINT32_MAX)
                    acnt[found] = old + 1;
                uint32_t nw = old + 1;
                if (nw < (uint32_t)a->theta) {
                    cu_update(arr, a->w, m, d, tag, cap, &sat, &maxload);
                } else if (nw == (uint32_t)a->theta)
                    promotions++;
            } else {
                cu_update(arr, a->w, m, d, tag, cap, &sat, &maxload);
                int slot = (empt >= 0) ? empt : minidx;
                if (empt < 0 && akeys[slot] != EMPTY_KEY)
                    evictions++;
                akeys[slot] = (uint64_t)kid;
                acnt[slot] = 1;
            }
        } else if (a->type == 3) {
            int b = (int)(mix64((uint64_t)kid ^ BETA_SALT) % (uint64_t)a->m1);
            int cells[8];
            hash_cells(tag, d, m, cells);
            if (ekey[b] == EMPTY_KEY || ekey[b] == (uint64_t)kid) {
                ekey[b] = (uint64_t)kid;
                if (evp[b] < UINT32_MAX)
                    evp[b]++;
            } else if ((double)a->lam * (double)evp[b] > (double)evm[b]) {
                if (evm[b] < UINT32_MAX)
                    evm[b]++;
                for (int r = 0; r < d; r++) {
                    size_t id = (size_t)r * (size_t)m + (size_t)cells[r];
                    unsigned v = get_cell(arr, a->w, id);
                    if (v < cap) {
                        set_cell(arr, a->w, id, v + 1);
                        if (v + 1 > maxload)
                            maxload = v + 1;
                    } else
                        sat++;
                }
            } else {
                uint32_t oldv = evp[b];
                for (int r = 0; r < d; r++) {
                    size_t id = (size_t)r * (size_t)m + (size_t)cells[r];
                    unsigned v = get_cell(arr, a->w, id);
                    unsigned long long nv = (unsigned long long)v + (unsigned long long)oldv;
                    if (nv > cap) {
                        set_cell(arr, a->w, id, cap);
                        sat++;
                    } else {
                        set_cell(arr, a->w, id, (unsigned)nv);
                        if ((unsigned)nv > maxload)
                            maxload = (unsigned)nv;
                    }
                }
                ekey[b] = (uint64_t)kid;
                evp[b] = 1;
                evm[b] = 0;
                evictions++;
            }
        }
    }
    double t_upd1 = now_s();
    /* fill heavy table actual key IDs/counts for oracle separation */
    if (a->type == 1) {
        for (int k = 0; k < a->K; k++) {
            uint32_t kid;
            if (st->is_two)
                kid = (uint32_t)k;
            else {
                kid = (uint32_t)heavy_keys[k];
            }
            hkeys[k] = (uint64_t)kid;
            hcounts[k] = st->is_two ? (uint32_t)st->c_h : st->true_counts[kid];
        }
    }
    double sum_f = 0, sum_diff = 0, sum_abs = 0, sum_rel = 0, sum_absrel = 0;
    long long ncnt = 0;
    double hsum_f = 0, hsum_diff = 0, hsum_abs = 0, hsum_rel = 0, hsum_absrel = 0;
    long long hcnt = 0;
    long long hexact = 0;
    if (a->type == 1) {
        out->heavy_CE = out->heavy_ARE = out->heavy_MAE = out->heavy_CE_unw = out->heavy_ARE_unw = 0.0;
        out->heavy_exact_frac = 1.0;
        out->heavy_n = n_heavy;
    } else {
        for (int k = 0; k < n_heavy; k++) {
            uint32_t kid = st->is_two ? (uint32_t)k : (uint32_t)heavy_keys[k];
            uint64_t tag = key_tag(st, kid, tr, seed);
            double est = 0.0;
            if (a->type == 0 || a->type == 4) {
                est = (double)cu_est(arr, a->w, m, d, tag);
            } else if (a->type == 5) {
                est = (double)cu8ovf_est((const uint8_t *)arr, m, d, tag, &ovf);
            } else if (a->type == 2) {
                int set = (int)(mix64((uint64_t)kid ^ BETA_SALT) % (uint64_t)nsets);
                int base = set * a->ways, found = -1;
                for (int w = 0; w < a->ways; w++)
                    if (akeys[base + w] == (uint64_t)kid) {
                        found = base + w;
                        break;
                    }
                if (found >= 0 && acnt[found] >= (uint32_t)a->theta)
                    est = (double)acnt[found];
                else
                    est = (double)cu_est(arr, a->w, m, d, tag);
            } else if (a->type == 3) {
                int b = (int)(mix64((uint64_t)kid ^ BETA_SALT) % (uint64_t)a->m1);
                int cells[8];
                hash_cells(tag, d, m, cells);
                unsigned mn = UINT_MAX;
                for (int r = 0; r < d; r++) {
                    unsigned v = get_cell(arr, a->w, (size_t)r * (size_t)m + (size_t)cells[r]);
                    if (v < mn)
                        mn = v;
                }
                est = (double)mn + ((ekey[b] == (uint64_t)kid) ? (double)evp[b] : 0.0);
            }
            double f = (double)true_count_key(st, kid);
            if (fabs(est - f) < 1e-9)
                hexact++;
            hsum_f += f;
            hsum_diff += est - f;
            hsum_abs += fabs(est - f);
            hsum_rel += (est - f) / f;
            hsum_absrel += fabs(est - f) / f;
            hcnt++;
        }
        out->heavy_CE = hsum_f > 0 ? hsum_diff / hsum_f : 0.0;
        out->heavy_ARE = hsum_f > 0 ? hsum_abs / hsum_f : 0.0;
        out->heavy_MAE = hcnt ? hsum_abs / (double)hcnt : 0.0;
        out->heavy_CE_unw = hcnt ? hsum_rel / (double)hcnt : 0.0;
        out->heavy_ARE_unw = hcnt ? hsum_absrel / (double)hcnt : 0.0;
        out->heavy_exact_frac = hcnt ? (double)hexact / (double)hcnt : 0.0;
        out->heavy_n = hcnt;
    }
    long long lexact = 0;
    if (st->is_two) {
        for (long long li = 0; li < st->n_l; li++) {
            uint32_t kid = (uint32_t)(st->n_h + li);
            uint64_t tag = key_tag(st, kid, tr, seed);
            double est = 0.0;
            if (a->type == 0 || a->type == 1 || a->type == 4)
                est = (double)cu_est(arr, a->w, m, d, tag);
            else if (a->type == 5)
                est = (double)cu8ovf_est((const uint8_t *)arr, m, d, tag, &ovf);
            else if (a->type == 2) {
                int set = (int)(mix64((uint64_t)kid ^ BETA_SALT) % (uint64_t)nsets);
                int base = set * a->ways, found = -1;
                for (int w = 0; w < a->ways; w++)
                    if (akeys[base + w] == (uint64_t)kid) {
                        found = base + w;
                        break;
                    }
                if (found >= 0 && acnt[found] >= (uint32_t)a->theta)
                    est = (double)acnt[found];
                else
                    est = (double)cu_est(arr, a->w, m, d, tag);
            } else if (a->type == 3) {
                int b = (int)(mix64((uint64_t)kid ^ BETA_SALT) % (uint64_t)a->m1);
                int cells[8];
                hash_cells(tag, d, m, cells);
                unsigned mn = UINT_MAX;
                for (int r = 0; r < d; r++) {
                    unsigned v = get_cell(arr, a->w, (size_t)r * (size_t)m + (size_t)cells[r]);
                    if (v < mn)
                        mn = v;
                }
                est = (double)mn + ((ekey[b] == (uint64_t)kid) ? (double)evp[b] : 0.0);
            }
            double f = 1.0;
            if (fabs(est - f) < 1e-9)
                lexact++;
            sum_f += f;
            sum_diff += est - f;
            sum_abs += fabs(est - f);
            sum_rel += (est - f) / f;
            sum_absrel += fabs(est - f) / f;
            ncnt++;
        }
    } else {
        for (int k = 0; k < V; k++) {
            if (st->isheavy[k] || st->true_counts[k] == 0)
                continue;
            uint32_t kid = (uint32_t)k;
            uint64_t tag = key_tag(st, kid, tr, seed);
            double est = 0.0;
            if (a->type == 0 || a->type == 1 || a->type == 4)
                est = (double)cu_est(arr, a->w, m, d, tag);
            else if (a->type == 5)
                est = (double)cu8ovf_est((const uint8_t *)arr, m, d, tag, &ovf);
            else if (a->type == 2) {
                int set = (int)(mix64((uint64_t)kid ^ BETA_SALT) % (uint64_t)nsets);
                int base = set * a->ways, found = -1;
                for (int w = 0; w < a->ways; w++)
                    if (akeys[base + w] == (uint64_t)kid) {
                        found = base + w;
                        break;
                    }
                if (found >= 0 && acnt[found] >= (uint32_t)a->theta)
                    est = (double)acnt[found];
                else
                    est = (double)cu_est(arr, a->w, m, d, tag);
            } else if (a->type == 3) {
                int b = (int)(mix64((uint64_t)kid ^ BETA_SALT) % (uint64_t)a->m1);
                int cells[8];
                hash_cells(tag, d, m, cells);
                unsigned mn = UINT_MAX;
                for (int r = 0; r < d; r++) {
                    unsigned v = get_cell(arr, a->w, (size_t)r * (size_t)m + (size_t)cells[r]);
                    if (v < mn)
                        mn = v;
                }
                est = (double)mn + ((ekey[b] == (uint64_t)kid) ? (double)evp[b] : 0.0);
            }
            double f = (double)st->true_counts[k];
            if (fabs(est - f) < 1e-9)
                lexact++;
            sum_f += f;
            sum_diff += est - f;
            sum_abs += fabs(est - f);
            sum_rel += (est - f) / f;
            sum_absrel += fabs(est - f) / f;
            ncnt++;
        }
    }
    out->light_CE = sum_f > 0 ? sum_diff / sum_f : 0.0;
    out->light_ARE = sum_f > 0 ? sum_abs / sum_f : 0.0;
    out->light_MAE = ncnt ? sum_abs / (double)ncnt : 0.0;
    out->light_CE_unw = ncnt ? sum_rel / (double)ncnt : 0.0;
    out->light_ARE_unw = ncnt ? sum_absrel / (double)ncnt : 0.0;
    out->light_exact_frac = ncnt ? (double)lexact / (double)ncnt : 0.0;
    out->light_n = ncnt;
    if (a->type == 3) {
        int nsamp = 20000;
        double ue = 0.0;
        for (int i = 0; i < nsamp; i++) {
            uint64_t tag = mix64((uint64_t)i * 0x9E3779B97F4A7C15ULL ^ (uint64_t)tr * 1000000007ULL ^
                                 seed * 99991ULL);
            int cells[8];
            hash_cells(tag, d, m, cells);
            unsigned mn = UINT_MAX;
            for (int r = 0; r < d; r++) {
                unsigned v = get_cell(arr, a->w, (size_t)r * (size_t)m + (size_t)cells[r]);
                if (v < mn)
                    mn = v;
            }
            ue += (double)mn;
        }
        out->UE = ue / (double)nsamp;
    } else if (a->type == 5) {
        fill_hist_metrics_ovf((const uint8_t *)arr, m, d, maxload, &ovf, &out->UE);
    } else {
        fill_hist_metrics(arr, a->w, m, d, maxload, &out->UE);
    }
    /* active enumeration */
    if (a->type == 1) {
        out->active_count = (double)a->K;
        out->active_recall = 1.0;
        out->active_precision = 1.0;
    } else if (a->type == 2) {
        double hits = 0, act = 0;
        for (int i = 0; i < a->D; i++) {
            if (akeys[i] != EMPTY_KEY && acnt[i] >= (uint32_t)a->theta) {
                act += 1.0;
                if (is_heavy_key(st, (uint32_t)akeys[i]))
                    hits += 1.0;
            }
        }
        out->active_count = act;
        out->active_recall = n_heavy > 0 ? hits / (double)n_heavy : 0.0;
        out->active_precision = act > 0 ? hits / act : 0.0;
    } else if (a->type == 3) {
        double hits = 0, act = 0;
        for (int b = 0; b < a->m1; b++)
            if (ekey[b] != EMPTY_KEY) {
                act += 1.0;
                if (is_heavy_key(st, (uint32_t)ekey[b]))
                    hits += 1.0;
            }
        out->active_count = act;
        out->active_recall = n_heavy > 0 ? hits / (double)n_heavy : 0.0;
        out->active_precision = act > 0 ? hits / act : 0.0;
    } else {
        out->active_count = 0;
        out->active_recall = 0;
        out->active_precision = 0;
    }
    out->evictions = (double)evictions;
    out->promotions = (double)promotions;
    out->maxload = maxload;
    out->sat_events = sat;
    out->wall_s = now_s() - t0;
    out->rss = rss_kb();
    out->update_s = t_upd1 - t_upd0;
    out->ovf_lookups = ovf.lookups;
    out->ovf_probes = ovf.probes;
    out->ovf_inserts = ovf.inserts;
    out->ovf_table_full = ovf.table_full;
    out->ovf_count_cap = ovf.count_cap;
    out->ovf_entries = ovf.count;
    out->ovf_cap = ovf.cap;
    if (arr)
        free(arr);
    if (akeys)
        free(akeys);
    if (acnt)
        free(acnt);
    if (ekey)
        free(ekey);
    if (evp)
        free(evp);
    if (evm)
        free(evm);
    if (hkeys)
        free(hkeys);
    if (hcounts)
        free(hcounts);
    if (hmeta)
        free(hmeta);
    ovf_free(&ovf);
}

static int ovf_cap_for_budget(double budget) {
    long long B = (long long)budget;
    long long maxc = (B * 35) / 100 / 4; /* overflow table bytes 4*C <= 35% of budget */
    int C = 1;
    while ((long long)C * 2 <= maxc)
        C *= 2;
    return C;
}

static void parse_arm(const char *s, Arm *a, int d, double budget, int K, int *err) {
    memset(a, 0, sizeof(*a));
    a->arm = s;
    a->budget = budget;
    a->K = K;
    a->entry = 12;
    a->cap = UINT32_MAX;
    a->declared_w = 4;
    a->w = 4;
    *err = 0;
    if (strcmp(s, "cu8") == 0 || strcmp(s, "cu16") == 0 || strcmp(s, "cu32") == 0) {
        a->type = 0;
        a->w = (s[2] == '8') ? 1 : (s[2] == '1' ? 2 : 4);
        a->declared_w = a->w;
        a->m = (int)floor(budget / (double)a->w);
        a->cap = cap_for(a->w);
    } else if (strcmp(s, "cu8diag") == 0) {
        a->type = 4;
        a->w = 4;
        a->declared_w = 1;
        a->m = (int)floor(budget / 1.0);
        a->cap = UINT32_MAX;
        a->diag = 1;
    } else if (strcmp(s, "cu8ovf") == 0) {
        a->type = 5;
        a->w = 1;
        a->declared_w = 1;
        a->cap = 255u;
        a->ovf_cap = ovf_cap_for_budget(budget);
        a->ovf_bytes = 4 * a->ovf_cap;
        a->m = (int)((long long)budget - (long long)a->ovf_bytes);
        if (a->m <= 0 || (unsigned)a->m > OVF_IDX_MAX) {
            *err = 1;
            return;
        }
    } else if (strcmp(s, "cu32m") == 0) {
        a->type = 4;
        a->w = 4;
        a->declared_w = 1;
        a->cap = UINT32_MAX;
        a->diag = 1;
        int C = ovf_cap_for_budget(budget);
        a->ovf_cap = C;
        a->ovf_bytes = 4 * C;
        a->m = (int)((long long)budget - (long long)a->ovf_bytes);
        if (a->m <= 0 || (unsigned)a->m > OVF_IDX_MAX) {
            *err = 1;
            return;
        }
    } else if (strncmp(s, "sep", 3) == 0) {
        a->type = 1;
        const char *p = s + 3;
        a->declared_w = (p[0] == '8') ? 1 : ((p[0] == '1' && p[1] == '6') ? 2 : 4);
        a->w = a->declared_w;
        a->cap = cap_for(a->w);
        p += (a->declared_w == 1) ? 1 : ((a->declared_w == 2) ? 2 : 2);
        a->entry = 12;
        while (*p == '_') {
            p++;
            if (strncmp(p, "eq", 2) == 0) {
                a->eq_counter = 1;
                p += 2;
            } else if (strncmp(p, "e", 1) == 0) {
                a->entry = atoi(p + 1);
                while (*p && *p != '_')
                    p++;
            } else {
                *err = 1;
                return;
            }
        }
        if (a->entry < 12)
            a->entry = 12;
        if (a->eq_counter) {
            a->m = (int)floor(budget / (double)a->w);
        } else {
            a->m = (int)floor((budget - (double)K * (double)a->entry) / (double)a->w);
        }
        if (a->m <= 0) {
            *err = 1;
            return;
        }
    } else if (strncmp(s, "ashcu_w", 7) == 0) {
        a->type = 2;
        a->w = atoi(s + 7);
        a->declared_w = a->w;
        a->cap = cap_for(a->w);
        a->D = K;
        a->ways = 4;
        a->theta = 2;
        a->entry = 12;
        a->m = (int)floor((budget - (double)a->D * 12.0) / (double)a->w);
        if (a->m <= 0) {
            *err = 1;
            return;
        }
    } else if (strncmp(s, "elastic_w", 9) == 0) {
        a->type = 3;
        a->w = atoi(s + 9);
        a->declared_w = a->w;
        a->cap = cap_for(a->w);
        a->m1 = K;
        a->lam = 6;
        a->entry = 16;
        a->m = (int)floor((budget - (double)a->m1 * 16.0) / ((double)d * (double)a->w));
        if (a->m <= 0) {
            *err = 1;
            return;
        }
    } else {
        *err = 1;
        return;
    }
    if (a->type == 0 || a->type == 4) {
        a->bytes_light = a->m * a->w;
        a->bytes_heavy = 0;
        a->bytes_meta = 0;
    } else if (a->type == 5) {
        a->bytes_light = a->m;
        a->bytes_heavy = 0;
        a->bytes_meta = 0;
    } else if (a->type == 1) {
        a->bytes_light = a->m * a->w;
        int meta = (a->entry > 12) ? a->entry - 12 : 0;
        a->bytes_heavy = K * 12;
        a->bytes_meta = K * meta;
    } else if (a->type == 2) {
        a->bytes_light = a->m * a->w;
        a->bytes_heavy = a->D * 12;
        a->bytes_meta = 0;
    } else if (a->type == 3) {
        a->bytes_light = d * a->m * a->w;
        a->bytes_heavy = a->m1 * 16;
        a->bytes_meta = 0;
    }
    a->bytes_total = a->bytes_light + a->bytes_heavy + a->bytes_meta;
    if (a->type == 5)
        a->bytes_total += a->ovf_bytes;
}

int main(int argc, char **argv) {
    if (argc < 6) {
        fprintf(
            stderr,
            "usage: two P trial seed arm | zipf s order trial seed arm | trace order trial seed arm\n");
        return 1;
    }
    const char *mode = argv[1];
    Stream st;
    memset(&st, 0, sizeof(st));
    int tr = 0;
    uint64_t seed = 0;
    const char *armstr = NULL;
    int d = 3, V = 0;
    double budget = 0;
    if (strcmp(mode, "two") == 0) {
        if (argc < 6)
            return 1;
        const char *pt = argv[2];
        tr = atoi(argv[3]);
        seed = strtoull(argv[4], NULL, 10);
        armstr = argv[5];
        st.is_two = 1;
        st.d = 3;
        st.V = 0;
        d = 3;
        budget = 192000.0;
        int m_base = 48000;
        double alpha = 0.1, beta = 0.16, Lambda = 200.0;
        if (strcmp(pt, "P1") == 0) {
            alpha = 0.1;
            beta = 0.16;
            Lambda = 200.0;
        } else if (strcmp(pt, "P2") == 0) {
            alpha = 0.1;
            beta = 0.30;
            Lambda = 200.0;
        } else if (strcmp(pt, "P3") == 0) {
            alpha = 0.02;
            beta = 0.30;
            Lambda = 200.0;
        } else if (strcmp(pt, "P4") == 0) {
            alpha = 0.02;
            beta = 0.05;
            Lambda = 200.0;
        } else {
            fprintf(stderr, "bad point %s\n", pt);
            return 1;
        }
        st.alpha = alpha;
        st.beta = beta;
        st.Lambda = Lambda;
        st.n_h = (int)llround(alpha * (double)m_base);
        st.c_h = (int)llround(beta * Lambda / alpha);
        long long T = (long long)llround(Lambda * (double)m_base);
        st.n_l = T - (long long)st.n_h * (long long)st.c_h;
        st.T = T;
        st.n_keys = st.n_h + (int)st.n_l;
        st.K = st.n_h;
        st.events = malloc(sizeof(uint32_t) * (size_t)T);
        if (!st.events) {
            fprintf(stderr, "oom events\n");
            return 1;
        }
        long long p = 0;
        for (int k = 0; k < st.n_h; k++)
            for (int r = 0; r < st.c_h; r++)
                st.events[p++] = (uint32_t)k;
        for (long long li = 0; li < st.n_l; li++)
            st.events[p++] = (uint32_t)(st.n_h + li);
        sm_state = seed + 1000003ULL * (uint64_t)tr;
        for (long long i = T - 1; i > 0; i--) {
            uint64_t j = (uint64_t)(((unsigned __int128)splitmix64_next() * (uint64_t)(i + 1)) >> 64);
            uint32_t tmp = st.events[i];
            st.events[i] = st.events[j];
            st.events[j] = tmp;
        }
        st.isheavy = calloc((size_t)st.n_keys, 1);
        for (int k = 0; k < st.n_h; k++)
            st.isheavy[k] = 1;
        st.true_counts = NULL;
        V = 0;
    } else if (strcmp(mode, "gen") == 0) {
        if (argc < 10)
            return 1;
        d = atoi(argv[3]);
        double alpha = atof(argv[4]), beta = atof(argv[5]), Lambda = atof(argv[6]);
        tr = atoi(argv[7]);
        seed = strtoull(argv[8], NULL, 10);
        armstr = argv[9];
        st.is_two = 1;
        st.d = d;
        st.V = 0;
        budget = 192000.0;
        int m_base = 48000;
        st.alpha = alpha;
        st.beta = beta;
        st.Lambda = Lambda;
        st.n_h = (int)llround(alpha * (double)m_base);
        st.c_h = (int)llround(beta * Lambda / alpha);
        long long T = (long long)llround(Lambda * (double)m_base);
        st.n_l = T - (long long)st.n_h * (long long)st.c_h;
        st.T = T;
        st.n_keys = st.n_h + (int)st.n_l;
        st.K = st.n_h;
        st.events = malloc(sizeof(uint32_t) * (size_t)T);
        if (!st.events) {
            fprintf(stderr, "oom events\n");
            return 1;
        }
        long long p = 0;
        for (int k = 0; k < st.n_h; k++)
            for (int r = 0; r < st.c_h; r++)
                st.events[p++] = (uint32_t)k;
        for (long long li = 0; li < st.n_l; li++)
            st.events[p++] = (uint32_t)(st.n_h + li);
        sm_state = seed + 1000003ULL * (uint64_t)tr;
        for (long long i = T - 1; i > 0; i--) {
            uint64_t j = (uint64_t)(((unsigned __int128)splitmix64_next() * (uint64_t)(i + 1)) >> 64);
            uint32_t tmp = st.events[i];
            st.events[i] = st.events[j];
            st.events[j] = tmp;
        }
        st.isheavy = calloc((size_t)st.n_keys, 1);
        for (int k = 0; k < st.n_h; k++)
            st.isheavy[k] = 1;
        st.true_counts = NULL;
        V = 0;
    } else if (strcmp(mode, "zipf") == 0) {
        if (argc < 7)
            return 1;
        double s = atof(argv[2]);
        const char *order = argv[3];
        tr = atoi(argv[4]);
        seed = strtoull(argv[5], NULL, 10);
        armstr = argv[6];
        st.is_two = 0;
        st.d = 3;
        st.s = s;
        st.order = order;
        st.V = 10000;
        V = 10000;
        d = 3;
        budget = 16384.0;
        long long N = 200000;
        int K = 200;
        st.K = K;
        st.n_h = K;
        st.T = N;
        st.n_keys = V;
        st.events = malloc(sizeof(uint32_t) * (size_t)N);
        double *cum = malloc(sizeof(double) * (V + 1));
        double Z = 0;
        for (int k = 1; k <= V; k++)
            Z += 1.0 / pow((double)k, s);
        cum[0] = 0;
        for (int k = 1; k <= V; k++)
            cum[k] = cum[k - 1] + (1.0 / pow((double)k, s)) / Z;
        uint32_t *cnt = calloc(V, sizeof(uint32_t));
        sm_state = seed + 1000003ULL * (uint64_t)tr;
        for (long long e = 0; e < N; e++) {
            double u = (double)(splitmix64_next() >> 11) * (1.0 / 9007199254740992.0);
            int lo = 0, hi = V;
            while (lo + 1 < hi) {
                int mid = (lo + hi) / 2;
                if (cum[mid] <= u)
                    lo = mid;
                else
                    hi = mid;
            }
            cnt[lo]++;
            if (strcmp(order, "shuffled") == 0)
                st.events[e] = (uint32_t)lo;
        }
        if (strcmp(order, "grouped") == 0) {
            long long pos = 0;
            for (int k = 0; k < V; k++)
                for (uint32_t r = 0; r < cnt[k]; r++)
                    st.events[pos++] = (uint32_t)k;
        }
        st.true_counts = cnt;
        st.isheavy = calloc(V, 1);
        for (int k = 0; k < K; k++) {
            int best = -1;
            for (int i = 0; i < V; i++) {
                if (st.isheavy[i])
                    continue;
                if (best < 0 || cnt[i] > cnt[best] || (cnt[i] == cnt[best] && i < best))
                    best = i;
            }
            st.isheavy[best] = 1;
        }
        free(cum);
    } else if (strcmp(mode, "trace") == 0) {
        if (argc < 6)
            return 1;
        const char *order = argv[2];
        tr = atoi(argv[3]);
        seed = strtoull(argv[4], NULL, 10);
        armstr = argv[5];
        st.is_two = 0;
        st.d = 3;
        st.order = order;
        st.V = 9724;
        V = 9724;
        d = 3;
        budget = 8192.0;
        const char *path = getenv("MOVIELENS_TRACE");
        if (!path) {
            fprintf(stderr, "set MOVIELENS_TRACE to the MovieLens trace (see DATA.md)\n");
            return 1;
        }
        FILE *f = fopen(path, "r");
        if (!f) {
            fprintf(stderr, "cannot open trace %s\n", path);
            return 1;
        }
        long long N = 0;
        uint32_t *base = malloc(sizeof(uint32_t) * 200000);
        unsigned x;
        while (fscanf(f, "%u", &x) == 1 && N < 200000)
            base[N++] = x;
        fclose(f);
        int K = 100;
        st.K = K;
        st.n_h = K;
        st.T = N;
        st.n_keys = V;
        st.events = malloc(sizeof(uint32_t) * (size_t)N);
        memcpy(st.events, base, sizeof(uint32_t) * (size_t)N);
        if (strcmp(order, "shuffled") == 0) {
            sm_state = seed + 1000003ULL * (uint64_t)tr;
            for (long long i = N - 1; i > 0; i--) {
                uint64_t j =
                    (uint64_t)(((unsigned __int128)splitmix64_next() * (uint64_t)(i + 1)) >> 64);
                uint32_t tmp = st.events[i];
                st.events[i] = st.events[j];
                st.events[j] = tmp;
            }
        }
        uint32_t *cnt = calloc(V, sizeof(uint32_t));
        for (long long e = 0; e < N; e++)
            if (st.events[e] < (uint32_t)V)
                cnt[st.events[e]]++;
        st.true_counts = cnt;
        st.isheavy = calloc(V, 1);
        for (int k = 0; k < K; k++) {
            int best = -1;
            for (int i = 0; i < V; i++) {
                if (st.isheavy[i])
                    continue;
                if (best < 0 || cnt[i] > cnt[best] || (cnt[i] == cnt[best] && i < best))
                    best = i;
            }
            st.isheavy[best] = 1;
        }
        free(base);
    } else {
        fprintf(stderr, "bad mode\n");
        return 1;
    }
    Arm a;
    int err = 0;
    parse_arm(armstr, &a, d, budget, st.K, &err);
    if (err) {
        fprintf(stderr, "bad arm %s\n", armstr);
        return 1;
    }
    int n_heavy = st.is_two ? st.n_h : st.K;
    int *heavy_list = malloc(sizeof(int) * n_heavy);
    if (st.is_two) {
        for (int k = 0; k < n_heavy; k++)
            heavy_list[k] = k;
    } else {
        int idx = 0;
        for (int k = 0; k < V && idx < n_heavy; k++)
            if (st.isheavy[k])
                heavy_list[idx++] = k;
    }
    Out out;
    memset(&out, 0, sizeof(out));
    run_arm(&st, &a, tr, seed, &out, heavy_list, n_heavy, V);
    int over_budget = (a.bytes_total > (int)budget);
    printf("{\"mode\":\"%s\",\"point\":\"%s\",\"order\":\"%s\",\"trial\":%d,\"seed\":%llu,\"arm\":\"%"
           "s\",\"type\":%d,"
           "\"d\":%d,\"alpha\":%.6g,\"beta\":%.6g,\"Lambda\":%.6g,\"s\":%.6g,\"n_h\":%d,\"c_h\":%d,\"n_"
           "l\":%lld,\"K\":%d,"
           "\"declared_width\":%d,\"storage_width\":%d,\"m_light\":%d,\"entry\":%d,\"budget\":%.0f,"
           "\"bytes_light\":%d,\"bytes_heavy\":%d,\"bytes_meta\":%d,\"bytes_ovf\":%d,\"bytes_total\":%d,"
           "\"over_budget\":%d,\"slack\":%d,"
           "\"valid_width\":%s,\"diag\":%s,\"maxload\":%u,\"sat_events\":%lld,"
           "\"ovf_cap\":%u,\"ovf_entries\":%u,\"ovf_lookups\":%lld,\"ovf_probes\":%lld,\"ovf_inserts\":%"
           "lld,"
           "\"ovf_table_full\":%lld,\"ovf_count_cap\":%lld,"
           "\"UE\":%.10g,\"light_CE\":%.10g,\"light_ARE\":%.10g,\"light_MAE\":%.10g,\"light_CE_unw\":%."
           "10g,\"light_ARE_unw\":%.10g,"
           "\"heavy_CE\":%.10g,\"heavy_ARE\":%.10g,\"heavy_MAE\":%.10g,\"heavy_CE_unw\":%.10g,\"heavy_"
           "ARE_unw\":%.10g,"
           "\"heavy_exact_frac\":%.10g,\"light_exact_frac\":%.10g,\"heavy_n\":%lld,\"light_n\":%lld,"
           "\"active_count\":%.6g,\"active_recall\":%.6g,\"active_precision\":%.6g,\"evictions\":%.6g,"
           "\"promotions\":%.6g,"
           "\"update_s\":%.6g,\"wall_s\":%.6g,\"rss_kb\":%ld}\n",
           mode, (mode[0] == 't' && mode[1] == 'w') ? argv[2] : argv[2],
           (mode[0] == 'z') ? argv[3] : ((mode[0] == 't') ? argv[2] : "uniform"), tr,
           (unsigned long long)seed, armstr, a.type, d, st.alpha, st.beta, st.Lambda, st.s, st.n_h,
           st.c_h, st.n_l, st.K, a.declared_w, a.w, a.m, a.entry, a.budget, a.bytes_light, a.bytes_heavy,
           a.bytes_meta, a.ovf_bytes, a.bytes_total, over_budget, (int)budget - a.bytes_total,
           (!a.diag && out.sat_events == 0) ? "true" : "false", a.diag ? "true" : "false", out.maxload,
           out.sat_events, out.ovf_cap, out.ovf_entries, out.ovf_lookups, out.ovf_probes,
           out.ovf_inserts, out.ovf_table_full, out.ovf_count_cap, out.UE, out.light_CE, out.light_ARE,
           out.light_MAE, out.light_CE_unw, out.light_ARE_unw, out.heavy_CE, out.heavy_ARE,
           out.heavy_MAE, out.heavy_CE_unw, out.heavy_ARE_unw, out.heavy_exact_frac,
           out.light_exact_frac, out.heavy_n, out.light_n, out.active_count, out.active_recall,
           out.active_precision, out.evictions, out.promotions, out.update_s, out.wall_s, out.rss);
    free(st.events);
    if (st.isheavy)
        free(st.isheavy);
    if (st.true_counts)
        free(st.true_counts);
    free(heavy_list);
    return 0;
}
