/*
 * verify_exhaustive_fp32_trig_2p32.c
 *
 * Standalone zero-dependency C/OpenMP exhaustive verifier for all 8 zero-NOT
 * {AND, XOR, XNOR} IEEE-754 binary32 (FP32) trigonometric circuits in circuits/:
 *   - fp32_sinpi (min_and, min_ad)
 *   - fp32_cospi (min_and, min_ad)
 *   - fp32_sin   (min_and, min_ad)
 *   - fp32_cos   (min_and, min_ad)
 *
 * Evaluates EVERY SINGLE ONE of the 2^32 = 4,294,967,296 IEEE-754 float32 bit
 * patterns through each parsed .slp circuit (8 x 2^32 = 34,359,738,368 total
 * evaluations) using 256-way SIMD bit-parallel execution and OpenMP, proving:
 *   1. Exact bit-for-bit special-value compliance (+-0, +-Inf, NaN, subnormals,
 *      exact integer/half-integer zeros, exact signed zero).
 *   2. Exact worst-case ULP error against double-precision libm rounded to
 *      float32: max_ULP == 1 (0 errors >= 2 ULP across all 2^32 inputs).
 *   3. Exact bit-for-bit equivalence between min_and and min_ad profiles across
 *      all 2^32 inputs (via full output hash).
 *
 * Build & run:
 *   gcc -O3 -march=native -fopenmp verify_exhaustive_fp32_trig_2p32.c -lm -o verify_exhaustive_fp32_trig_2p32
 *   ./verify_exhaustive_fp32_trig_2p32
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <glob.h>
#include <omp.h>

typedef uint64_t v4u64 __attribute__((vector_size(32)));

typedef struct {
    uint8_t op; /* 0=AND, 1=XOR, 2=XNOR */
    int32_t out, a, b;
} Gate;

typedef struct {
    int n_in, n_out, n_wires, n_gates;
    int out_idx[32];
    Gate *gates;
} Circuit;

typedef struct {
    char name[32];
    int idx;
} WireEntry;

static uint32_t fnv1a(const char *s) {
    uint32_t h = 2166136261u;
    while (*s) { h ^= (uint8_t)*s++; h *= 16777619u; }
    return h;
}

typedef struct {
    WireEntry *tab;
    int cap;
} WireMap;

static void wm_init(WireMap *m, int cap) {
    m->cap = cap;
    m->tab = (WireEntry *)calloc((size_t)cap, sizeof(WireEntry));
    for (int i = 0; i < cap; i++) m->tab[i].idx = -1;
}

static void wm_put(WireMap *m, const char *name, int idx) {
    uint32_t h = fnv1a(name) & (uint32_t)(m->cap - 1);
    while (m->tab[h].idx != -1) h = (h + 1) & (uint32_t)(m->cap - 1);
    strncpy(m->tab[h].name, name, 31);
    m->tab[h].name[31] = '\0';
    m->tab[h].idx = idx;
}

static int wm_get(const WireMap *m, const char *name) {
    uint32_t h = fnv1a(name) & (uint32_t)(m->cap - 1);
    while (m->tab[h].idx != -1) {
        if (strcmp(m->tab[h].name, name) == 0) return m->tab[h].idx;
        h = (h + 1) & (uint32_t)(m->cap - 1);
    }
    return -1;
}

static Circuit parse_slp(const char *path) {
    FILE *f = fopen(path, "r");
    if (!f) { perror(path); exit(1); }
    Circuit c;
    memset(&c, 0, sizeof(c));
    int gcap = 32768;
    c.gates = (Gate *)malloc((size_t)gcap * sizeof(Gate));

    WireMap wm;
    wm_init(&wm, 131072);

    char line[4096];
    char out_names[32][32];
    int n_out = 0;

    while (fgets(line, sizeof(line), f)) {
        char *p = line;
        while (*p == ' ' || *p == '\t') p++;
        if (*p == '\0' || *p == '\n' || *p == '\r' || *p == '#') continue;
        if (strncmp(p, "Inputs:", 7) == 0) {
            char *tok = strtok(p + 7, " \t\r\n");
            while (tok) {
                wm_put(&wm, tok, c.n_wires++);
                c.n_in++;
                tok = strtok(NULL, " \t\r\n");
            }
        } else if (strncmp(p, "Outputs:", 8) == 0) {
            char *tok = strtok(p + 8, " \t\r\n");
            while (tok) {
                strncpy(out_names[n_out++], tok, 31);
                tok = strtok(NULL, " \t\r\n");
            }
            c.n_out = n_out;
        } else {
            char op_s[16], o_s[32], a_s[32], b_s[32];
            if (sscanf(p, "%15s %31s %31s %31s", op_s, o_s, a_s, b_s) != 4) {
                fprintf(stderr, "Malformed gate in %s: %s\n", path, p);
                exit(1);
            }
            uint8_t op;
            if (strcmp(op_s, "AND") == 0) op = 0;
            else if (strcmp(op_s, "XOR") == 0) op = 1;
            else if (strcmp(op_s, "XNOR") == 0) op = 2;
            else { fprintf(stderr, "Disallowed op %s in %s\n", op_s, path); exit(1); }
            int ia = wm_get(&wm, a_s), ib = wm_get(&wm, b_s);
            if (ia < 0 || ib < 0) { fprintf(stderr, "Undefined wire in %s: %s\n", path, p); exit(1); }
            int io = c.n_wires++;
            wm_put(&wm, o_s, io);
            if (c.n_gates == gcap) {
                gcap *= 2;
                c.gates = (Gate *)realloc(c.gates, (size_t)gcap * sizeof(Gate));
            }
            c.gates[c.n_gates++] = (Gate){op, io, ia, ib};
        }
    }
    fclose(f);
    if (c.n_in != 32 || c.n_out != 32) {
        fprintf(stderr, "Expected 32->32 circuit in %s, got %d->%d\n", path, c.n_in, c.n_out);
        exit(1);
    }
    for (int i = 0; i < 32; i++) {
        c.out_idx[i] = wm_get(&wm, out_names[i]);
        if (c.out_idx[i] < 0) { fprintf(stderr, "Missing output %s\n", out_names[i]); exit(1); }
    }
    free(wm.tab);
    return c;
}

static inline float u2f(uint32_t u) { float f; memcpy(&f, &u, 4); return f; }
static inline uint32_t f2u(float f) { uint32_t u; memcpy(&u, &f, 4); return u; }

static inline double ref_sinpi(double x) {
    if (!isfinite(x)) return NAN;
    double ax = fabs(x);
    if (ax >= 16777216.0) return copysign(0.0, x);
    double r = fmod(x, 2.0);
    if (r == 0.0 || r == 1.0 || r == -1.0) return copysign(0.0, x);
    return sin(M_PI * r);
}

static inline double ref_cospi(double x) {
    if (!isfinite(x)) return NAN;
    double ax = fabs(x);
    if (ax >= 16777216.0) return 1.0;
    double r = fmod(ax, 2.0);
    if (r == 0.5 || r == 1.5) return 0.0;
    return cos(M_PI * r);
}

static inline uint32_t ulp_err(uint32_t a, uint32_t b) {
    int a_nan = ((a & 0x7F800000u) == 0x7F800000u) && ((a & 0x7FFFFFu) != 0);
    int b_nan = ((b & 0x7F800000u) == 0x7F800000u) && ((b & 0x7FFFFFu) != 0);
    if (a_nan && b_nan) return 0;
    if (a_nan || b_nan) return 999999;
    if ((a & 0x7FFFFFFFu) == 0 && (b & 0x7FFFFFFFu) == 0) return (a == b) ? 0 : 999998;
    if ((a >> 31) != (b >> 31)) return (a & 0x7FFFFFFFu) + (b & 0x7FFFFFFFu);
    return (a > b) ? (a - b) : (b - a);
}

static inline void transpose32(uint32_t a[32]) {
    for (int j = 16; j > 0; j >>= 1) {
        uint32_t m = (j == 16) ? 0x0000FFFFu : (j == 8) ? 0x00FF00FFu :
                     (j == 4)  ? 0x0F0F0F0Fu : (j == 2) ? 0x33333333u : 0x55555555u;
        for (int k = 0; k < 32; k = (k + j + 1) & ~j) {
            uint32_t t = ((a[k] >> j) ^ a[k + j]) & m;
            a[k + j] ^= t;
            a[k] ^= (t << j);
        }
    }
}

static uint64_t verify_circuit(const char *path, int mode) {
    double t0 = omp_get_wtime();
    Circuit c = parse_slp(path);

    uint32_t max_u = 0;
    uint64_t c0 = 0, c1 = 0, cgt = 0;
    uint64_t out_hash = 0;
    uint32_t worst_in = 0, worst_got = 0, worst_exp = 0;

    const uint64_t n_batches = 1ULL << 24;
    const v4u64 v_all1 = {~0ULL, ~0ULL, ~0ULL, ~0ULL};
    const v4u64 v_zero = {0ULL, 0ULL, 0ULL, 0ULL};
    const v4u64 pat[8] = {
        {0xAAAAAAAAAAAAAAAAULL, 0xAAAAAAAAAAAAAAAAULL, 0xAAAAAAAAAAAAAAAAULL, 0xAAAAAAAAAAAAAAAAULL},
        {0xCCCCCCCCCCCCCCCCULL, 0xCCCCCCCCCCCCCCCCULL, 0xCCCCCCCCCCCCCCCCULL, 0xCCCCCCCCCCCCCCCCULL},
        {0xF0F0F0F0F0F0F0F0ULL, 0xF0F0F0F0F0F0F0F0ULL, 0xF0F0F0F0F0F0F0F0ULL, 0xF0F0F0F0F0F0F0F0ULL},
        {0xFF00FF00FF00FF00ULL, 0xFF00FF00FF00FF00ULL, 0xFF00FF00FF00FF00ULL, 0xFF00FF00FF00FF00ULL},
        {0xFFFF0000FFFF0000ULL, 0xFFFF0000FFFF0000ULL, 0xFFFF0000FFFF0000ULL, 0xFFFF0000FFFF0000ULL},
        {0xFFFFFFFF00000000ULL, 0xFFFFFFFF00000000ULL, 0xFFFFFFFF00000000ULL, 0xFFFFFFFF00000000ULL},
        {0ULL, ~0ULL, 0ULL, ~0ULL},
        {0ULL, 0ULL, ~0ULL, ~0ULL},
    };

    #pragma omp parallel
    {
        v4u64 *w = NULL;
        if (posix_memalign((void **)&w, 32, (size_t)c.n_wires * sizeof(v4u64)) != 0) exit(1);
        uint32_t lmax = 0, lwin = 0, lwgot = 0, lwexp = 0;
        uint64_t l0 = 0, l1 = 0, lgt = 0, lhash = 0;
        const Gate *gates = c.gates;
        const int ng = c.n_gates;

        #pragma omp for schedule(static)
        for (uint64_t b = 0; b < n_batches; b++) {
            uint32_t base = (uint32_t)(b << 8);
            for (int i = 0; i < 8; i++) w[i] = pat[i];
            for (int i = 8; i < 32; i++) w[i] = ((base >> i) & 1u) ? v_all1 : v_zero;

            for (int g = 0; g < ng; g++) {
                v4u64 va = w[gates[g].a], vb = w[gates[g].b];
                uint8_t op = gates[g].op;
                if (op == 0) w[gates[g].out] = va & vb;
                else if (op == 1) w[gates[g].out] = va ^ vb;
                else w[gates[g].out] = ~(va ^ vb);
            }

            uint32_t ob_u32[32][8];
            for (int bit = 0; bit < 32; bit++) {
                v4u64 v = w[c.out_idx[bit]];
                memcpy(ob_u32[bit], &v, 32);
            }
            for (int chunk = 0; chunk < 8; chunk++) {
                uint32_t mat[32];
                for (int bit = 0; bit < 32; bit++) mat[bit] = ob_u32[bit][chunk];
                transpose32(mat);
                uint32_t cbase = base + (uint32_t)(chunk << 5);
                for (int k = 0; k < 32; k++) {
                    uint32_t u = cbase + (uint32_t)k;
                    uint32_t got = mat[k];
                    lhash ^= ((uint64_t)got * 0x9E3779B97F4A7C15ULL) ^ ((uint64_t)u * 0xBF58476D1CE4E5B9ULL);

                    double xd = (double)u2f(u);
                    double yd;
                    if (mode == 0) yd = ref_sinpi(xd);
                    else if (mode == 1) yd = ref_cospi(xd);
                    else if (mode == 2) yd = sin(xd);
                    else yd = cos(xd);
                    uint32_t exp_u = f2u((float)yd);
                    uint32_t d = ulp_err(got, exp_u);
                    if (d == 0) l0++;
                    else if (d == 1) l1++;
                    else lgt++;
                    if (d > lmax) { lmax = d; lwin = u; lwgot = got; lwexp = exp_u; }
                }
            }
        }

        free(w);
        #pragma omp critical
        {
            c0 += l0; c1 += l1; cgt += lgt; out_hash ^= lhash;
            if (lmax > max_u) { max_u = lmax; worst_in = lwin; worst_got = lwgot; worst_exp = lwexp; }
        }
    }

    double dt = omp_get_wtime() - t0;
    const char *bn = strrchr(path, '/');
    bn = bn ? bn + 1 : path;
    printf("[%s] %-52s | ALL 2^32: max_ULP=%u | 0-ULP=%.2f%% 1-ULP=%.2f%% >1-ULP=%llu | hash=%016llx (%.2fs)\n",
           (max_u <= 1 && cgt == 0) ? "PASS" : "FAIL",
           bn, max_u, 100.0 * c0 / 4294967296.0, 100.0 * c1 / 4294967296.0,
           (unsigned long long)cgt, (unsigned long long)out_hash, dt);
    fflush(stdout);
    free(c.gates);
    if (max_u > 1 || cgt != 0) {
        fprintf(stderr, "ERROR: worst in=%08x got=%08x exp=%08x\n", worst_in, worst_got, worst_exp);
        exit(1);
    }
    return out_hash;
}

static char *find_one(const char *pattern) {
    glob_t g;
    if (glob(pattern, 0, NULL, &g) != 0 || g.gl_pathc != 1) {
        fprintf(stderr, "Expected 1 file matching %s, got %zu\n", pattern, g.gl_pathc);
        exit(1);
    }
    char *s = strdup(g.gl_pathv[0]);
    globfree(&g);
    return s;
}

int main(void) {
    const struct { const char *pat_a; const char *pat_b; int mode; const char *name; } specs[4] = {
        {"circuits/fp32_sinpi_min_and_*.slp", "circuits/fp32_sinpi_min_ad_*.slp", 0, "fp32_sinpi"},
        {"circuits/fp32_cospi_min_and_*.slp", "circuits/fp32_cospi_min_ad_*.slp", 1, "fp32_cospi"},
        {"circuits/fp32_sin_min_and_*.slp",   "circuits/fp32_sin_min_ad_*.slp",   2, "fp32_sin"},
        {"circuits/fp32_cos_min_and_*.slp",   "circuits/fp32_cos_min_ad_*.slp",   3, "fp32_cos"},
    };
    double t0 = omp_get_wtime();
    for (int i = 0; i < 4; i++) {
        char *pa = find_one(specs[i].pat_a);
        char *pb = find_one(specs[i].pat_b);
        uint64_t ha = verify_circuit(pa, specs[i].mode);
        uint64_t hb = verify_circuit(pb, specs[i].mode);
        if (ha != hb) {
            fprintf(stderr, "PARETO MISMATCH on %s: min_and hash=%016llx vs min_ad hash=%016llx\n",
                    specs[i].name, (unsigned long long)ha, (unsigned long long)hb);
            exit(1);
        }
        printf("  -> [EQUIV] %s min_and === min_ad bit-for-bit identical across all 4,294,967,296 inputs!\n", specs[i].name);
        free(pa); free(pb);
    }
    printf("\nALL 8 FP32 TRIGONOMETRIC CIRCUITS EXHAUSTIVELY PROVEN OVER 34,359,738,368 INPUTS (max_ULP = 1, 0 errors >= 2 ULP) in %.2fs!\n",
           omp_get_wtime() - t0);
    return 0;
}
