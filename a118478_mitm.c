/*
 * a118478_mitm.c -- exact A118478(r) by meet-in-the-middle.
 *
 * A118478(r) = least k >= 1 with P_r | k(k+1), P_r = 2*3*5*...*p_r.
 *
 * Every such k is determined by the set S of primes p_i with k = -1 (mod p_i)
 * (the others have k = 0 (mod p_i)):
 *     k = -sum_{i in S} E_i (mod P),   E_i = CRT idempotent (1 mod p_i, 0 mod p_j).
 * With s(S) = sum_{i in S} E_i mod P we have k(S) = P - s(S) for S nonempty, so
 *     A118478(r) = P - max_{S nonempty} s(S).
 *
 * Split the r primes into three groups: Y (b primes), Z (c primes), H (h primes).
 * Y and Z subset sums are generated and sorted exactly (all arithmetic is exact,
 * multi-limb). For each subset of H (one "chunk", base value) the Z sums shifted
 * by the base form two sorted runs (rotation at the wrap point), so for each run
 * a single descending pointer into Y finds, for every x, the largest y <= P-1-x.
 * The maximum of x + y over everything is max s(S). Cost per chunk is
 * O(|Z| + |Y|), memory is (|Y| + |Z|) * (limbs+1) * 8 bytes.
 *
 * Correctness argument (for the record):
 *  - every admissible k corresponds to exactly one S (CRT), and conversely;
 *  - for fixed x the best partner is the largest y with x + y <= P-1: any y with
 *    x + y >= P gives (x + y - P) < x <= x + 0, and y = 0 (empty Y subset) is in Y;
 *  - within a run x increases, so P-1-x decreases and the pointer only moves down;
 *  - every subset S = (H part, Z part, Y part) is examined: each chunk covers its
 *    H part, each Z element appears in exactly one run of that chunk, and the Y
 *    partner chosen dominates every other Y partner for that x.
 * The witness S is reconstructed from stored masks and checked directly:
 * k mod p_i must be p_i - 1 for i in S and 0 otherwise.
 *
 * Build:  gcc -O3 -march=native -o a118478_mitm a118478_mitm.c        (Linux)
 *         clang -O3 -o a118478_mitm a118478_mitm.c                   (macOS)
 *   (on Linux add -lm -lpthread)
 * Run:    ./a118478_mitm R_FROM R_TO [--cap 27] [--bfile b118478.txt] [--threshold-log X]
 *   --cap L        2^L entries max for each of the Y and Z lists (default 27;
 *                  memory about 2 * 2^L * (limbs+1) * 8 bytes, e.g. 8+8 GB at r = 60)
 *   --bfile F      compare each result with the OEIS b-file line "r value"
 *   --threshold-log X   also report whether log A118478(r) > X (exclusion mode)
 *   --threads T    worker threads for the chunk loop (default 4; only matters when h > 0)
 *   --show-set     print the witness set S = {p : k = -1 mod p}
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <pthread.h>

typedef unsigned __int128 u128;
#define NLMAX 12

static int NL;          /* limbs per number (little endian) */
static int ST;          /* stride = NL + 1 (last word: subset mask) */

static int cmp_bn(const uint64_t *a, const uint64_t *b) {
    for (int i = NL - 1; i >= 0; i--) {
        if (a[i] != b[i]) return a[i] < b[i] ? -1 : 1;
    }
    return 0;
}
static uint64_t add_bn(uint64_t *r, const uint64_t *a, const uint64_t *b) {
    u128 c = 0;
    for (int i = 0; i < NL; i++) { c += (u128)a[i] + b[i]; r[i] = (uint64_t)c; c >>= 64; }
    return (uint64_t)c;
}
static uint64_t sub_bn(uint64_t *r, const uint64_t *a, const uint64_t *b) {
    uint64_t br = 0;
    for (int i = 0; i < NL; i++) {
        u128 t = (u128)a[i] - b[i] - br;
        r[i] = (uint64_t)t;
        br = (uint64_t)(t >> 127);     /* 1 if negative */
    }
    return br;
}
static uint64_t P[NLMAX];
static void addmod_bn(uint64_t *r, const uint64_t *a, const uint64_t *b) {
    uint64_t c = add_bn(r, a, b);
    if (c || cmp_bn(r, P) >= 0) sub_bn(r, r, P);
}
static void mul_small(uint64_t *r, const uint64_t *a, uint64_t m) {
    u128 c = 0;
    for (int i = 0; i < NL; i++) { c += (u128)a[i] * m; r[i] = (uint64_t)c; c >>= 64; }
}
static uint64_t divmod_small(uint64_t *q, const uint64_t *a, uint64_t d) {
    u128 rem = 0;
    for (int i = NL - 1; i >= 0; i--) {
        u128 cur = (rem << 64) | a[i];
        if (q) q[i] = (uint64_t)(cur / d);
        rem = cur % d;
    }
    return (uint64_t)rem;
}
static int bits_bn(const uint64_t *a) {
    for (int i = NL - 1; i >= 0; i--)
        if (a[i]) return 64 * i + 64 - __builtin_clzll(a[i]);
    return 0;
}
static double log_bn(const uint64_t *a) {
    int b = bits_bn(a);
    if (b == 0) return -INFINITY;
    /* take top 64 bits */
    int sh = b > 64 ? b - 64 : 0;
    uint64_t top = 0;
    for (int k = 63; k >= 0; k--) {
        int bit = sh + k;
        if (bit < b) top |= ((a[bit / 64] >> (bit % 64)) & 1ULL) << k;
    }
    return log((double)top) + sh * log(2.0);
}
static void to_dec(const uint64_t *a, char *out) {
    uint64_t t[NLMAX]; memcpy(t, a, sizeof(uint64_t) * NL);
    char buf[1024]; int n = 0;
    int zero = 1;
    for (int i = 0; i < NL; i++) if (t[i]) zero = 0;
    if (zero) { strcpy(out, "0"); return; }
    for (;;) {
        int z = 1;
        for (int i = 0; i < NL; i++) if (t[i]) { z = 0; break; }
        if (z) break;
        uint64_t r = divmod_small(t, t, 1000000000000000000ULL);
        int chunkz = 1;
        for (int i = 0; i < NL; i++) if (t[i]) { chunkz = 0; break; }
        char tmp[32];
        if (chunkz) sprintf(tmp, "%llu", (unsigned long long)r);
        else sprintf(tmp, "%018llu", (unsigned long long)r);
        int L = (int)strlen(tmp);
        for (int k = L - 1; k >= 0; k--) buf[n++] = tmp[k];
    }
    for (int k = 0; k < n; k++) out[k] = buf[n - 1 - k];
    out[n] = 0;
}

static int cmp_entry(const void *x, const void *y) {
    return cmp_bn((const uint64_t *)x, (const uint64_t *)y);
}

typedef struct { uint64_t *a; size_t n; } SortJob;
static void *sort_job(void *p) { SortJob *j = (SortJob *)p; qsort(j->a, j->n, ST * sizeof(uint64_t), cmp_entry); return NULL; }

/* all subset sums of E[0..m-1] mod P into buf (2^m entries, stride ST), masks in last word */
static void gen_sums(uint64_t *buf, uint64_t E[][NLMAX], int m) {
    memset(buf, 0, sizeof(uint64_t) * ST);
    size_t n = 1;
    for (int i = 0; i < m; i++) {
        for (size_t j = 0; j < n; j++) {
            uint64_t *src = buf + j * ST, *dst = buf + (n + j) * ST;
            addmod_bn(dst, src, E[i]);
            dst[NL] = src[NL] | (1ULL << i);
        }
        n <<= 1;
    }
}

typedef struct {
    uint64_t *Y, *Z; size_t nY, nZ; int b, c, h;
    uint64_t (*E)[NLMAX];
    uint64_t next, nchunks;
} Shared;
static Shared G;
typedef struct { uint64_t best[NLMAX]; uint64_t my, mz, mh; } Worker;

static void *worker(void *arg) {
    Worker *Wk = (Worker *)arg;
    uint64_t Pm1[NLMAX] = {0}, one[NLMAX] = {0}; one[0] = 1; sub_bn(Pm1, P, one);
    for (;;) {
        uint64_t hm = __atomic_fetch_add(&G.next, 1, __ATOMIC_RELAXED);
        if (hm >= G.nchunks) break;
        uint64_t base[NLMAX] = {0};
        for (int i = 0; i < G.h; i++) if (hm >> i & 1) addmod_bn(base, base, G.E[G.b + G.c + i]);
        uint64_t Tw[NLMAX] = {0}; sub_bn(Tw, P, base);       /* z >= P - base wraps */
        size_t lo = 0, hi = G.nZ;
        while (lo < hi) { size_t mid = (lo + hi) / 2; if (cmp_bn(G.Z + mid * ST, Tw) < 0) lo = mid + 1; else hi = mid; }
        size_t split = lo;
        for (int run = 0; run < 2; run++) {
            size_t zs = run == 0 ? 0 : split, ze = run == 0 ? split : G.nZ;
            if (zs >= ze) continue;
            long long j = (long long)G.nY - 1;
            uint64_t x[NLMAX] = {0}, t[NLMAX] = {0}, s[NLMAX] = {0};
            for (size_t zi = zs; zi < ze; zi++) {
                const uint64_t *z = G.Z + zi * ST;
                add_bn(x, base, z);
                if (run == 1) sub_bn(x, x, P);
                sub_bn(t, Pm1, x);                           /* t = P - 1 - x */
                while (j > 0 && cmp_bn(G.Y + (size_t)j * ST, t) > 0) j--;
                add_bn(s, x, G.Y + (size_t)j * ST);
                if (cmp_bn(s, Wk->best) > 0) {
                    memcpy(Wk->best, s, sizeof(uint64_t) * NL);
                    Wk->my = G.Y[(size_t)j * ST + NL]; Wk->mz = z[NL]; Wk->mh = hm;
                }
            }
        }
    }
    return NULL;
}

static int primes[400];

int main(int argc, char **argv) {
    if (argc < 3) {
        fprintf(stderr, "usage: %s R_FROM R_TO [--cap L] [--bfile F] [--threshold-log X]\n", argv[0]);
        return 1;
    }
    int r_from = atoi(argv[1]), r_to = atoi(argv[2]);
    int cap = 27; const char *bfile = NULL; double thr = -1; int nthreads = 4, showset = 0;
    for (int i = 3; i < argc; i++) {
        if (!strcmp(argv[i], "--cap") && i + 1 < argc) cap = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--bfile") && i + 1 < argc) bfile = argv[++i];
        else if (!strcmp(argv[i], "--threshold-log") && i + 1 < argc) thr = atof(argv[++i]);
        else if (!strcmp(argv[i], "--threads") && i + 1 < argc) nthreads = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--show-set")) showset = 1;
        else { fprintf(stderr, "unknown option %s\n", argv[i]); return 1; }
    }
    { int n = 0; for (int x = 2; n < 400; x++) { int ok = 1; for (int d = 2; d * d <= x; d++) if (x % d == 0) { ok = 0; break; } if (ok) primes[n++] = x; } }
    if (r_to > 120 || r_from < 1) { fprintf(stderr, "r out of range (1..120)\n"); return 1; }

    /* optional b-file */
    static char bvals[1024][700]; static int bhave[1024];
    if (bfile) {
        FILE *f = fopen(bfile, "r");
        if (!f) { fprintf(stderr, "cannot open %s\n", bfile); return 1; }
        char line[4096];
        while (fgets(line, sizeof line, f)) {
            int n; char v[700];
            if (line[0] == '#') continue;
            if (sscanf(line, "%d %699s", &n, v) == 2 && n >= 0 && n < 1024) { strcpy(bvals[n], v); bhave[n] = 1; }
        }
        fclose(f);
    }

    printf("# r  A118478(r)  log  bits(P)  split(b,c,h)  seconds  check\n");
    for (int r = r_from; r <= r_to; r++) {
        struct timespec ts0, ts1; clock_gettime(CLOCK_MONOTONIC, &ts0);
        /* P = primorial; size limbs with headroom for one addition */
        NL = NLMAX;
        uint64_t Pt[NLMAX] = {0}; Pt[0] = 1;
        for (int i = 0; i < r; i++) mul_small(Pt, Pt, (uint64_t)primes[i]);
        int pb = bits_bn(Pt);
        NL = pb / 64 + 1; if (NL > NLMAX - 1) { fprintf(stderr, "r too large for NLMAX\n"); return 1; }
        ST = NL + 1;
        memset(P, 0, sizeof P); memcpy(P, Pt, sizeof(uint64_t) * NL);

        /* idempotents */
        static uint64_t E[128][NLMAX];
        for (int i = 0; i < r; i++) {
            uint64_t M[NLMAX] = {0};
            divmod_small(M, P, (uint64_t)primes[i]);           /* M = P / p_i */
            uint64_t m = divmod_small(NULL, M, (uint64_t)primes[i]);
            uint64_t inv = 0;                                  /* inverse of m mod p_i */
            for (uint64_t u = 1; u < (uint64_t)primes[i]; u++) if ((m * u) % primes[i] == 1) { inv = u; break; }
            if (primes[i] == 2) inv = 1;
            memset(E[i], 0, sizeof E[i]);
            mul_small(E[i], M, inv);
        }

        /* split */
        int b, c, h;
        if (r <= 2 * cap) { b = r / 2; c = r - b; h = 0; }
        else { b = cap; c = cap; h = r - 2 * cap; }
        if (h > 40) { fprintf(stderr, "too many chunks; raise --cap\n"); return 1; }
        size_t nY = (size_t)1 << b, nZ = (size_t)1 << c;
        uint64_t *Y = (uint64_t *)malloc(nY * ST * sizeof(uint64_t));
        uint64_t *Z = (uint64_t *)malloc(nZ * ST * sizeof(uint64_t));
        if (!Y || !Z) { fprintf(stderr, "out of memory at r = %d (lower --cap)\n", r); return 1; }
        gen_sums(Y, E, b);
        gen_sums(Z, E + b, c);
        { pthread_t sth; SortJob jy = {Y, nY};
          pthread_create(&sth, NULL, sort_job, &jy);
          qsort(Z, nZ, ST * sizeof(uint64_t), cmp_entry);
          pthread_join(sth, NULL); }

        G.Y = Y; G.Z = Z; G.nY = nY; G.nZ = nZ; G.b = b; G.c = c; G.h = h; G.E = E;
        G.next = 0; G.nchunks = 1ULL << h;
        int nt = nthreads; if ((uint64_t)nt > G.nchunks) nt = (int)G.nchunks;
        pthread_t th[256]; static Worker W[256]; if (nt > 256) nt = 256; if (nt < 1) nt = 1;
        for (int t = 0; t < nt; t++) { memset(&W[t], 0, sizeof(Worker)); pthread_create(&th[t], NULL, worker, &W[t]); }
        uint64_t best[NLMAX] = {0}; uint64_t bm_y = 0, bm_z = 0, bm_h = 0;
        for (int t = 0; t < nt; t++) {
            pthread_join(th[t], NULL);
            if (cmp_bn(W[t].best, best) > 0) {
                memcpy(best, W[t].best, sizeof best);
                bm_y = W[t].my; bm_z = W[t].mz; bm_h = W[t].mh;
            }
        }
        /* k = P - best; verify witness */
        uint64_t k[NLMAX] = {0}; sub_bn(k, P, best);
        int ok = 1;
        for (int i = 0; i < r; i++) {
            int inS;
            if (i < b) inS = (bm_y >> i) & 1;
            else if (i < b + c) inS = (bm_z >> (i - b)) & 1;
            else inS = (bm_h >> (i - b - c)) & 1;
            uint64_t res = divmod_small(NULL, k, (uint64_t)primes[i]);
            if (res != (inS ? (uint64_t)primes[i] - 1 : 0)) ok = 0;
        }
        char dec[1024]; to_dec(k, dec);
        clock_gettime(CLOCK_MONOTONIC, &ts1);
        double secs = (ts1.tv_sec - ts0.tv_sec) + 1e-9 * (ts1.tv_nsec - ts0.tv_nsec);
        const char *chk = ok ? "witness-ok" : "WITNESS-FAIL";
        char cmpres[64] = "";
        if (bfile && r < 1024 && bhave[r]) strcpy(cmpres, strcmp(bvals[r], dec) == 0 ? " bfile-match" : " BFILE-MISMATCH");
        printf("%d %s %.3f %d (%d,%d,%d) %.1f %s%s", r, dec, log_bn(k), pb, b, c, h, secs, chk, cmpres);
        if (thr >= 0) printf(" log>%.2f:%s", thr, log_bn(k) > thr ? "yes" : "NO");
        printf("\n");
        if (showset) {
            printf("#   S (k = -1 mod p):");
            for (int i = 0; i < r; i++) {
                int inS = i < b ? (bm_y >> i) & 1 : i < b + c ? (bm_z >> (i - b)) & 1 : (bm_h >> (i - b - c)) & 1;
                if (inS) printf(" %d", primes[i]);
            }
            printf("\n");
        }
        fflush(stdout);
        free(Y); free(Z);
    }
    return 0;
}