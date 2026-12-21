/* Erdos #475 (Graham rearrangement), p=41 layer sweep -- CPU only, no GPU.
 *
 * Production skeleton: enumerate dilation-orbit canonical representatives of
 * t-subsets of F_p^* (contains 1, bitmask minimal among dilations (1/a)A),
 * find a valid ordering per representative by randomized greedy sequential
 * construction (seed = pure function of the mask, so reruns are identical),
 * and accumulate a SHA-256-free FNV hash chain over (mask, ordering) plus
 * counts. Coverage is certified by matching the orbit count against the
 * independent Burnside count (see graham475.py); the Python reference must
 * agree with `count` mode on every small prime before any production run.
 *
 * Complement trick for t > (p-1)/2: orbits of t-sets biject with orbits of
 * their complements ((p-1-t)-sets) under dilation, so enumerating canonical
 * complements and witnessing A = complement halves the combination count at
 * p=41, t=27 (C(39,12)=3.91e9 vs C(39,26)=8.12e9). --complement does this.
 *
 * Modes:
 *   ./enumerator count <p> <t> [--complement] [--limit N]
 *       Enumerate canonical reps, witness each, print counts + hash chain.
 *       --limit stops after N enumerated combinations (timing shard; the
 *       prefix is lexicographically biased, counts are then meaningless).
 *   ./enumerator bench <p> <t> <N> <seed>
 *       N random t-sets containing 1: canonical-test + greedy rates.
 *       (Random generation cost included; a lower bound on sweep speed.)
 *
 *   ./enumerator sweep <p> <t> [--complement] --shard i/N --out receipt.json
 *       --checkpoint ckpt.txt [--resume] [--checkpoint-every K]
 *       [--limit-combos K] [--sample-every K]
 *       Production sweep: colex rank-range shards (exact partition, balanced),
 *       atomic checkpoint/resume, JSON receipt per shard with shard-invariant
 *       aggregate hash. Sum of shard orbits must equal Burnside(p,t);
 *       verify with verify_shards.py. See sweep section below.
 *
 * Author of any future claim: Nicolas Iglesias Garcia (@nicogarrr).
 * Nothing here is a claim; publish only after a full verified sweep.
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static int P;
static int inv_mod[64];
static int mul_table[64][64]; /* mul_table[c][y] = c^{-1} * y mod P */

static void build_tables(void) {
    for (int c = 1; c < P; c++) {
        for (int a = 1; a < P; a++)
            if (c * a % P == 1) inv_mod[c] = a;
        for (int y = 1; y < P; y++)
            mul_table[c][y] = inv_mod[c] * y % P;
    }
}

/* Is dilate(mask, c) < mask? Bit y of the dilated mask is bit c^{-1}y of
 * mask, so scan bits from the top: the first differing bit decides and
 * most dilations reject after a few bit tests, no full dilation built.
 * (Chunk-wise early exit would be wrong: dilation permutes bits across
 * chunks.) */
static inline int dilate_is_less(uint64_t mask, int c) {
    for (int y = P - 1; y >= 1; y--) {
        int dy = (mask >> mul_table[c][y]) & 1ULL;
        int my = (mask >> y) & 1ULL;
        if (dy != my) return dy < my;
    }
    return 0; /* equal */
}

static inline int is_canonical(uint64_t mask) {
    if (!(mask & 0b10ULL)) return 0;
    for (int a = P - 1; a >= 2; a--)
        if (mask >> a & 1ULL)
            if (dilate_is_less(mask, inv_mod[a])) return 0;
    return 1;
}

/* xorshift64*, seeded per mask: deterministic regardless of scheduling. */
static inline uint64_t rng_next(uint64_t *s) {
    uint64_t x = *s;
    x ^= x >> 12; x ^= x << 25; x ^= x >> 27;
    *s = x;
    return x * 0x2545F4914F6CDD1DULL;
}

/* Randomized greedy: append an element whose new partial sum is unused.
 * Bitmask form: rem = remaining values (bit a), seen = used partial sums
 * (bit s). Next value a is forbidden iff s+a in seen, i.e. a in seen-s:
 * a rotation of the seen mask over P bits. Candidates = rem & ~rot(seen),
 * O(1) per placement instead of an O(t) scan.
 * Returns restarts used (1-based), 0 if none of max_restarts worked. */
static int greedy_ordering(uint64_t mask, int t, uint64_t seed,
                           int max_restarts, int *out) {
    uint64_t rng = seed | 1;
    uint64_t full = (1ULL << P) - 1;
    for (int r = 1; r <= max_restarts; r++) {
        uint64_t rem = mask, seen = 0;
        int s = 0, placed = 0;
        while (rem) {
            uint64_t rot = s ? ((seen >> s) | (seen << (P - s))) & full : seen;
            uint64_t cand = rem & ~rot;
            if (!cand) break;
            int nc = __builtin_popcountll(cand);
            int k = rng_next(&rng) % nc;
            uint64_t bit = cand;
            while (k--) bit &= bit - 1; /* drop k lowest set bits */
            bit &= ~(bit - 1);          /* lowest remaining set bit */
            int a = __builtin_ctzll(bit);
            rem &= ~bit;
            s += a; if (s >= P) s -= P;
            seen |= 1ULL << s;
            out[placed++] = a;
        }
        if (!rem && placed == t) return r;
    }
    return 0;
}

static int verify_ordering(const int *elems, int t, const int *ord) {
    uint64_t want = 0, got = 0, seen = 0;
    int s = 0;
    for (int i = 0; i < t; i++) { want |= 1ULL << elems[i]; got |= 1ULL << ord[i]; }
    if (want != got) return 0;
    for (int i = 0; i < t; i++) {
        s += ord[i]; if (s >= P) s -= P;
        if (seen >> s & 1ULL) return 0;
        seen |= 1ULL << s;
    }
    return 1;
}

static uint64_t fnv(uint64_t h, uint64_t x) {
    for (int i = 0; i < 8; i++) { h ^= (x >> (8 * i)) & 0xff; h *= 0x100000001b3ULL; }
    return h;
}

/* ---- count mode: recursive combination enumeration, mask maintained ---- */
static int T_ENUM;        /* size of enumerated set (t, or p-1-t) */
static int COMPLEMENT;
static uint64_t LIMIT, combos, orbits, failures, hash_chain, max_restarts_seen;
static int stop;

static void handle_rep(uint64_t enum_mask) {
    uint64_t full = (P == 64) ? ~0ULL : ((1ULL << P) - 2); /* bits 1..P-1 */
    uint64_t mask = COMPLEMENT ? (full & ~enum_mask) : enum_mask;
    int t = COMPLEMENT ? (P - 1 - T_ENUM) : T_ENUM;
    int elems[64], ord[64], n = 0;
    for (int a = 1; a < P; a++) if (mask >> a & 1ULL) elems[n++] = a;
    int r = greedy_ordering(mask, t, mask ^ 0x47541ULL, 10000, ord);
    orbits++;
    if (r > (int)max_restarts_seen) max_restarts_seen = r;
    if (!r || !verify_ordering(elems, t, ord)) {
        failures++;
        printf("FAILURE mask=%llu (needs DFS adjudication; possible "
               "counterexample -- do not claim without independent check)\n",
               (unsigned long long)mask);
        hash_chain = fnv(hash_chain, mask ^ 0xFA11ULL);
        return;
    }
    hash_chain = fnv(hash_chain, mask);
    for (int i = 0; i < t; i++) hash_chain = fnv(hash_chain, (uint64_t)ord[i]);
}

static void enumerate_rec(int next_elem, int chosen, uint64_t mask) {
    if (stop) return;
    if (chosen == T_ENUM) {
        combos++;
        if (LIMIT && combos >= LIMIT) stop = 1;
        if (is_canonical(mask)) handle_rep(mask);
        return;
    }
    /* prune: not enough elements left */
    for (int a = next_elem; a < P; a++) {
        if (P - a < T_ENUM - chosen) break;
        enumerate_rec(a + 1, chosen + 1, mask | (1ULL << a));
        if (stop) return;
    }
}

static double now_sec(void) {
    struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + ts.tv_nsec / 1e9;
}

/* ---- sweep mode: sharded production enumeration with checkpoint/resume ----
 * Combinations are (T_ENUM-1)-subsets of {2..p-1} (element 1 fixed in the
 * enumerated set), represented as a position mask (bit i <-> element i+2)
 * and visited in increasing numeric (colexicographic) order via Gosper's
 * hack. Canonical representatives are heavily concentrated at low ranks
 * (measured 2026-12-21, p=41 t=27: ~100% density in the first 2M ranks,
 * ~0% past the midpoint), so contiguous rank ranges would NOT balance work.
 * Instead shard i of N owns blocks b = i, i+N, i+2N, ... of B consecutive
 * ranks (default B=1,000,000): blocks partition [0,total) exactly,
 * total = C(p-2, T_ENUM-1), and interleaving balances the density gradient.
 * Checkpoint (plain text, written atomically via tmp+rename) carries
 * next_rank plus all accumulators, samples and failures; --resume continues
 * exactly where the previous invocation stopped (also on SIGINT/SIGTERM).
 * Per-representative hash h = FNV(enum_mask, A_mask, ordering); the receipt
 * aggregates agg_sum += h and agg_xor ^= h, which are invariant under
 * sharding and visit order (the witness ordering is a pure function of the
 * mask), so an adversarial re-run with a different shard count must reproduce
 * agg_sum/agg_xor/orbits/failures exactly. */
#include <signal.h>
#ifdef __BMI2__
#include <immintrin.h>
#endif

static uint64_t dil_tab[64][8][256];
static int dil_chunks;
static uint64_t binom_tab[65][65];

static void build_sweep_tables(void) {
    dil_chunks = (P + 7) / 8;
    for (int c = 1; c < P; c++)
        for (int chunk = 0; chunk < dil_chunks; chunk++)
            for (int b = 0; b < 256; b++) {
                uint64_t o = 0;
                for (int i = 0; i < 8; i++) if (b >> i & 1) {
                    int y = chunk * 8 + i;
                    if (y >= 1 && y < P) o |= 1ULL << (c * y % P);
                }
                dil_tab[c][chunk][b] = o;
            }
    for (int n = 0; n < 65; n++) {
        binom_tab[n][0] = binom_tab[n][n] = 1;
        for (int k = 1; k < n; k++) {
            __uint128_t v = (__uint128_t)binom_tab[n-1][k-1] + binom_tab[n-1][k];
            binom_tab[n][k] = v > UINT64_MAX ? UINT64_MAX : (uint64_t)v;
        }
    }
}
static inline uint64_t binom(int n, int k) {
    if (k < 0 || k > n || n < 0) return 0;
    return binom_tab[n][k];
}

/* Canonical test via byte-table dilation: dil_tab[c] maps mask -> c*mask. */
static inline int is_canonical_fast(uint64_t mask) {
    uint64_t mm = mask >> 2;
    while (mm) {
        int a = __builtin_ctzll(mm) + 2;
        mm &= mm - 1;
        int c = inv_mod[a];
        uint64_t dil = 0;
        for (int chunk = 0; chunk < dil_chunks; chunk++)
            dil |= dil_tab[c][chunk][(mask >> (8 * chunk)) & 255];
        if (dil < mask) return 0;
    }
    return 1;
}

/* Greedy with PDEP k-th-bit selection and multiply-shift index (no division).
 * Same construction and seed as greedy_ordering; the chosen candidate at a
 * given RNG state may differ from the reference implementation, but is a
 * pure function of the mask, so sweep re-runs are bit-identical. */
static int greedy_fast(uint64_t mask, int t, uint64_t seed, int max_restarts,
                       int *out) {
    uint64_t rng = seed | 1;
    uint64_t full = (P == 64) ? ~0ULL : ((1ULL << P) - 1);
    for (int r = 1; r <= max_restarts; r++) {
        uint64_t rem = mask, seen = 0;
        int s = 0, placed = 0;
        while (rem) {
            uint64_t rot = s ? ((seen >> s) | (seen << (P - s))) & full : seen;
            uint64_t cand = rem & ~rot;
            if (!cand) break;
            int nc = __builtin_popcountll(cand);
            int k = (int)(((uint64_t)(uint32_t)(rng_next(&rng) >> 32) *
                           (uint64_t)nc) >> 32);
#ifdef __BMI2__
            uint64_t bit = _pdep_u64(1ULL << k, cand);
#else
            uint64_t bit = cand;
            while (k--) bit &= bit - 1;
            bit &= ~(bit - 1);
#endif
            int a = __builtin_ctzll(bit);
            rem &= ~bit;
            s += a; if (s >= P) s -= P;
            seen |= 1ULL << s;
            out[placed++] = a;
        }
        if (!rem && placed == t) return r;
    }
    return 0;
}

/* Colexicographic unranking: rank -> position mask with k bits. */
static uint64_t unrank_colex(uint64_t rank, int k, int n) {
    uint64_t mask = 0;
    for (int i = k; i >= 1; i--) {
        int b = i - 1;
        while (b + 1 < n && binom(b + 1, i) <= rank) b++;
        mask |= 1ULL << b;
        rank -= binom(b, i);
    }
    return mask;
}
static inline uint64_t gosper_next(uint64_t x) {
    uint64_t c = x & (~x + 1);
    uint64_t r = x + c;
    return (((r ^ x) >> 2) >> __builtin_ctzll(c)) | r;
}

#define SWEEP_MAX_SAMPLES 100000
#define SWEEP_MAX_LISTED 100000
typedef struct {
    int p, t, complement, shard, shards;
    uint64_t block_combos, expected_combos, total_combos, next_rank;
    uint64_t combos_done, orbits, failures_count, hard_count;
    uint64_t restarts_sum, max_restarts, agg_sum, agg_xor;
    double elapsed_sec;
    int n_samples, n_failures_listed, n_hard_listed;
    uint64_t *sample_masks;   /* enum_mask per sample */
    uint8_t *sample_ords;     /* t bytes per sample */
    uint64_t *failure_masks, *hard_masks;
} SweepState;

static volatile sig_atomic_t sweep_stop = 0;
static void sweep_on_signal(int sig) { (void)sig; sweep_stop = 1; }

static int sweep_write_checkpoint(const SweepState *st, const char *path) {
    char tmp[1024];
    snprintf(tmp, sizeof tmp, "%s.tmp", path);
    FILE *f = fopen(tmp, "w");
    if (!f) return -1;
    fprintf(f, "GRAHAM475-CKPT-1\n");
    fprintf(f, "p=%d t=%d complement=%d shard=%d shards=%d\n",
            st->p, st->t, st->complement, st->shard, st->shards);
    fprintf(f, "block_combos=%llu expected_combos=%llu total_combos=%llu next_rank=%llu\n",
            (unsigned long long)st->block_combos, (unsigned long long)st->expected_combos,
            (unsigned long long)st->total_combos, (unsigned long long)st->next_rank);
    fprintf(f, "combos_done=%llu orbits=%llu failures_count=%llu hard_count=%llu\n",
            (unsigned long long)st->combos_done, (unsigned long long)st->orbits,
            (unsigned long long)st->failures_count, (unsigned long long)st->hard_count);
    fprintf(f, "restarts_sum=%llu max_restarts=%llu agg_sum=%016llx agg_xor=%016llx elapsed_sec=%.3f\n",
            (unsigned long long)st->restarts_sum, (unsigned long long)st->max_restarts,
            (unsigned long long)st->agg_sum, (unsigned long long)st->agg_xor,
            st->elapsed_sec);
    for (int i = 0; i < st->n_samples; i++) {
        fprintf(f, "sample %llu", (unsigned long long)st->sample_masks[i]);
        for (int j = 0; j < st->t; j++)
            fprintf(f, " %d", st->sample_ords[i * st->t + j]);
        fprintf(f, "\n");
    }
    for (int i = 0; i < st->n_failures_listed; i++)
        fprintf(f, "failure %llu\n", (unsigned long long)st->failure_masks[i]);
    for (int i = 0; i < st->n_hard_listed; i++)
        fprintf(f, "hard %llu\n", (unsigned long long)st->hard_masks[i]);
    fprintf(f, "end\n");
    fflush(f);
    if (fclose(f) != 0) return -1;
    return rename(tmp, path);
}

static int sweep_read_checkpoint(SweepState *st, const char *path) {
    FILE *f = fopen(path, "r");
    if (!f) return -1;
    char line[8192];
    if (!fgets(line, sizeof line, f) || strncmp(line, "GRAHAM475-CKPT-1", 16)) {
        fclose(f); return -1;
    }
    int ok = 0;
    while (fgets(line, sizeof line, f)) {
        unsigned long long a, b, c, d;
        if (sscanf(line, "p=%d t=%d complement=%d shard=%d shards=%d",
                   &st->p, &st->t, &st->complement, &st->shard, &st->shards) == 5) continue;
        if (sscanf(line, "block_combos=%llu expected_combos=%llu total_combos=%llu next_rank=%llu",
                   &a, &b, &c, &d) == 4) {
            st->block_combos = a; st->expected_combos = b; st->total_combos = c; st->next_rank = d;
            continue;
        }
        if (sscanf(line, "combos_done=%llu orbits=%llu failures_count=%llu hard_count=%llu",
                   &a, &b, &c, &d) == 4) {
            st->combos_done = a; st->orbits = b; st->failures_count = c; st->hard_count = d;
            continue;
        }
        if (sscanf(line, "restarts_sum=%llu max_restarts=%llu agg_sum=%llx agg_xor=%llx elapsed_sec=%lf",
                   &a, &b, &c, &d, &st->elapsed_sec) == 5) {
            st->restarts_sum = a; st->max_restarts = b; st->agg_sum = c; st->agg_xor = d;
            continue;
        }
        if (!strncmp(line, "sample ", 7)) {
            char *p = line + 7;
            uint64_t m = strtoull(p, &p, 10);
            if (st->n_samples < SWEEP_MAX_SAMPLES) {
                int i = st->n_samples++;
                st->sample_masks[i] = m;
                for (int j = 0; j < st->t; j++)
                    st->sample_ords[i * st->t + j] = (uint8_t)strtol(p, &p, 10);
            }
            continue;
        }
        if (!strncmp(line, "failure ", 8)) {
            if (st->n_failures_listed < SWEEP_MAX_LISTED)
                st->failure_masks[st->n_failures_listed++] = strtoull(line + 8, NULL, 10);
            continue;
        }
        if (!strncmp(line, "hard ", 5)) {
            if (st->n_hard_listed < SWEEP_MAX_LISTED)
                st->hard_masks[st->n_hard_listed++] = strtoull(line + 5, NULL, 10);
            continue;
        }
        if (!strncmp(line, "end", 3)) { ok = 1; break; }
    }
    fclose(f);
    return ok ? 0 : -1;
}

static int sweep_write_receipt(const SweepState *st, const char *path, int complete) {
    char tmp[1024];
    snprintf(tmp, sizeof tmp, "%s.tmp", path);
    FILE *f = fopen(tmp, "w");
    if (!f) return -1;
    fprintf(f, "{\n");
    fprintf(f, "  \"problem\": \"erdos-475-graham-rearrangement\",\n");
    fprintf(f, "  \"p\": %d, \"t\": %d, \"complement\": %s,\n",
            st->p, st->t, st->complement ? "true" : "false");
    fprintf(f, "  \"shard\": %d, \"shards\": %d,\n", st->shard, st->shards);
    fprintf(f, "  \"block_combos\": %llu, \"expected_combos\": %llu, \"total_combos\": %llu,\n",
            (unsigned long long)st->block_combos, (unsigned long long)st->expected_combos,
            (unsigned long long)st->total_combos);
    fprintf(f, "  \"combos_done\": %llu, \"orbits_found\": %llu,\n",
            (unsigned long long)st->combos_done, (unsigned long long)st->orbits);
    fprintf(f, "  \"failures_count\": %llu, \"hard_count\": %llu,\n",
            (unsigned long long)st->failures_count, (unsigned long long)st->hard_count);
    fprintf(f, "  \"failures\": [");
    for (int i = 0; i < st->n_failures_listed; i++)
        fprintf(f, "%s%llu", i ? ", " : "", (unsigned long long)st->failure_masks[i]);
    fprintf(f, "],\n  \"hard\": [");
    for (int i = 0; i < st->n_hard_listed; i++)
        fprintf(f, "%s%llu", i ? ", " : "", (unsigned long long)st->hard_masks[i]);
    fprintf(f, "],\n");
    fprintf(f, "  \"agg_sum\": \"%016llx\", \"agg_xor\": \"%016llx\",\n",
            (unsigned long long)st->agg_sum, (unsigned long long)st->agg_xor);
    fprintf(f, "  \"max_greedy_restarts\": %llu, \"mean_greedy_restarts\": %.6f,\n",
            (unsigned long long)st->max_restarts,
            st->orbits ? (double)st->restarts_sum / (double)st->orbits : 0.0);
    fprintf(f, "  \"complete\": %s, \"elapsed_sec\": %.3f,\n",
            complete ? "true" : "false", st->elapsed_sec);
    fprintf(f, "  \"samples\": [");
    for (int i = 0; i < st->n_samples; i++) {
        fprintf(f, "%s{\"enum_mask\": %llu, \"ordering\": [", i ? ", " : "",
                (unsigned long long)st->sample_masks[i]);
        for (int j = 0; j < st->t; j++)
            fprintf(f, "%s%d", j ? ", " : "", st->sample_ords[i * st->t + j]);
        fprintf(f, "]}");
    }
    fprintf(f, "],\n");
    fprintf(f, "  \"solver\": \"enumerator.c sweep (colex shards, greedy_fast PDEP, seed=mask^0x47541)\",\n");
    fprintf(f, "  \"author\": \"Nicolas Iglesias Garcia (@nicogarrr)\"\n");
    fprintf(f, "}\n");
    fflush(f);
    if (fclose(f) != 0) return -1;
    return rename(tmp, path);
}

static int run_sweep(int t, int argc, char **argv) {
    int complement = 0, shard = 0, shards = 1, resume = 0;
    uint64_t limit_combos = 0, checkpoint_every = 50000000ULL;
    uint64_t block_combos = 1000000ULL;
    uint64_t sample_every = 2000000ULL;
    const char *out_path = NULL, *ckpt_path = NULL;
    for (int i = 4; i < argc; i++) {
        if (!strcmp(argv[i], "--complement")) complement = 1;
        else if (!strcmp(argv[i], "--resume")) resume = 1;
        else if (!strcmp(argv[i], "--shard") && i + 1 < argc)
            sscanf(argv[++i], "%d/%d", &shard, &shards);
        else if (!strcmp(argv[i], "--out") && i + 1 < argc) out_path = argv[++i];
        else if (!strcmp(argv[i], "--checkpoint") && i + 1 < argc) ckpt_path = argv[++i];
        else if (!strcmp(argv[i], "--checkpoint-every") && i + 1 < argc)
            checkpoint_every = strtoull(argv[++i], NULL, 10);
        else if (!strcmp(argv[i], "--limit-combos") && i + 1 < argc)
            limit_combos = strtoull(argv[++i], NULL, 10);
        else if (!strcmp(argv[i], "--block-combos") && i + 1 < argc)
            block_combos = strtoull(argv[++i], NULL, 10);
        else if (!strcmp(argv[i], "--sample-every") && i + 1 < argc)
            sample_every = strtoull(argv[++i], NULL, 10);
        else { fprintf(stderr, "unknown sweep arg %s\n", argv[i]); return 2; }
    }
    if (block_combos < 1) { fprintf(stderr, "bad block-combos\n"); return 2; }
    if (shards < 1 || shard < 0 || shard >= shards) {
        fprintf(stderr, "bad shard %d/%d\n", shard, shards); return 2;
    }
    build_sweep_tables();
    int t_enum = complement ? (P - 1 - t) : t;
    int k = t_enum - 1, n = P - 2;
    /* The empty complement has one representative (rank zero, mask zero). */
    uint64_t total = t_enum == 0 ? 1 : binom(n, k);

    SweepState st;
    memset(&st, 0, sizeof st);
    st.p = P; st.t = t; st.complement = complement;
    st.shard = shard; st.shards = shards;
    st.total_combos = total;
    st.block_combos = block_combos;
    st.expected_combos = 0;
    for (uint64_t b = (uint64_t)shard; b * block_combos < total; b += shards) {
        uint64_t start = b * block_combos;
        uint64_t end = start + block_combos < total ? start + block_combos : total;
        st.expected_combos += end - start;
    }
    st.next_rank = (uint64_t)shard * block_combos;
    st.sample_masks = malloc(SWEEP_MAX_SAMPLES * sizeof(uint64_t));
    st.sample_ords = malloc((size_t)SWEEP_MAX_SAMPLES * t);
    st.failure_masks = malloc(SWEEP_MAX_LISTED * sizeof(uint64_t));
    st.hard_masks = malloc(SWEEP_MAX_LISTED * sizeof(uint64_t));
    if (!st.sample_masks || !st.sample_ords || !st.failure_masks || !st.hard_masks) {
        fprintf(stderr, "oom\n"); return 2;
    }

    if (resume) {
        if (!ckpt_path) { fprintf(stderr, "--resume needs --checkpoint\n"); return 2; }
        SweepState want = st;
        if (sweep_read_checkpoint(&st, ckpt_path) != 0) {
            fprintf(stderr, "cannot read checkpoint %s\n", ckpt_path); return 2;
        }
        if (st.p != want.p || st.t != want.t || st.complement != want.complement ||
            st.shard != want.shard || st.shards != want.shards ||
            st.block_combos != want.block_combos ||
            st.expected_combos != want.expected_combos ||
            st.total_combos != want.total_combos) {
            fprintf(stderr, "checkpoint does not match requested sweep\n"); return 2;
        }
        fprintf(stderr, "resumed shard %d/%d at rank %llu (combos %llu/%llu, orbits %llu)\n",
                shard, shards, (unsigned long long)st.next_rank,
                (unsigned long long)st.combos_done,
                (unsigned long long)st.expected_combos,
                (unsigned long long)st.orbits);
    }

    signal(SIGINT, sweep_on_signal);
    signal(SIGTERM, sweep_on_signal);
    double t0 = now_sec();
    double elapsed_base = st.elapsed_sec;
    uint64_t full_mask = (P == 64) ? ~0ULL : ((1ULL << P) - 2);
    uint64_t pos_mask = (k <= 0) ? 0 : unrank_colex(st.next_rank, k, n);
    uint64_t combos_this_run = 0, since_ckpt = 0;
    int interrupted = 0;

    while (st.next_rank < total) {
        uint64_t enum_mask = t_enum == 0 ? 0 : (pos_mask << 2) | 0b10ULL;
        if (is_canonical_fast(enum_mask)) {
            uint64_t mask = complement ? (full_mask & ~enum_mask) : enum_mask;
            int elems[64], ord[64], ne = 0;
            for (int a = 1; a < P; a++) if (mask >> a & 1ULL) elems[ne++] = a;
            int r = greedy_fast(mask, t, mask ^ 0x47541ULL, 20000, ord);
            st.orbits++;
            st.restarts_sum += (uint64_t)r;
            if ((uint64_t)r > st.max_restarts) st.max_restarts = r;
            uint64_t h = 0xcbf29ce484222325ULL;
            h = fnv(h, enum_mask);
            h = fnv(h, mask);
            if (!r || !verify_ordering(elems, t, ord)) {
                st.failures_count++;
                if (st.n_failures_listed < SWEEP_MAX_LISTED)
                    st.failure_masks[st.n_failures_listed++] = mask;
                printf("FAILURE mask=%llu enum_mask=%llu (no witness within cap; "
                       "needs DFS adjudication -- do not claim)\n",
                       (unsigned long long)mask, (unsigned long long)enum_mask);
                fflush(stdout);
                h = fnv(h, 0xFA11ULL);
            } else {
                for (int i = 0; i < t; i++) h = fnv(h, (uint64_t)ord[i]);
                if (r > 1000) {
                    st.hard_count++;
                    if (st.n_hard_listed < SWEEP_MAX_LISTED)
                        st.hard_masks[st.n_hard_listed++] = mask;
                }
                if ((sample_every && (st.orbits - 1) % sample_every == 0) &&
                    st.n_samples < SWEEP_MAX_SAMPLES) {
                    int i = st.n_samples++;
                    st.sample_masks[i] = enum_mask;
                    for (int j = 0; j < t; j++) st.sample_ords[i * t + j] = (uint8_t)ord[j];
                }
            }
            st.agg_sum += h;
            st.agg_xor ^= h;
        }
        st.next_rank++;
        st.combos_done++;
        combos_this_run++;
        since_ckpt++;
        if (st.next_rank >= total) {
            /* layer exhausted for this shard */
        } else if (st.next_rank % block_combos == 0) {
            /* block finished: jump to this shard's next owned block */
            st.next_rank += (uint64_t)(shards - 1) * block_combos;
            if (st.next_rank < total && k > 0)
                pos_mask = unrank_colex(st.next_rank, k, n);
        } else if (k > 0) {
            pos_mask = gosper_next(pos_mask);
        }
        if (limit_combos && combos_this_run >= limit_combos) break;
        if (since_ckpt >= checkpoint_every || (sweep_stop && since_ckpt >= 1024)) {
            st.elapsed_sec = elapsed_base + (now_sec() - t0);
            if (ckpt_path && sweep_write_checkpoint(&st, ckpt_path) != 0)
                fprintf(stderr, "WARNING: checkpoint write failed\n");
            double dt = now_sec() - t0;
            double rate = dt > 0 ? combos_this_run / dt : 0;
            uint64_t remaining = st.expected_combos - st.combos_done;
            fprintf(stderr,
                    "shard %d/%d combos %llu/%llu (%.2f%%) orbits=%llu failures=%llu "
                    "rate=%.0f combos/s eta=%.0fs\n",
                    shard, shards, (unsigned long long)st.combos_done,
                    (unsigned long long)st.expected_combos,
                    st.expected_combos ? 100.0 * (double)st.combos_done /
                        (double)st.expected_combos : 100.0,
                    (unsigned long long)st.orbits,
                    (unsigned long long)st.failures_count, rate,
                    rate > 0 ? remaining / rate : 0);
            since_ckpt = 0;
            if (sweep_stop) { interrupted = 1; break; }
        }
    }
    st.elapsed_sec = elapsed_base + (now_sec() - t0);
    int complete = (st.combos_done >= st.expected_combos);
    if (ckpt_path && sweep_write_checkpoint(&st, ckpt_path) != 0)
        fprintf(stderr, "WARNING: final checkpoint write failed\n");
    if (out_path && sweep_write_receipt(&st, out_path, complete) != 0) {
        fprintf(stderr, "receipt write failed\n"); return 2;
    }
    printf("sweep p=%d t=%d complement=%d shard=%d/%d complete=%d combos=%llu "
           "orbits=%llu failures=%llu hard=%llu max_restarts=%llu "
           "agg_sum=%016llx agg_xor=%016llx seconds=%.3f\n",
           P, t, complement, shard, shards, complete,
           (unsigned long long)st.combos_done, (unsigned long long)st.orbits,
           (unsigned long long)st.failures_count, (unsigned long long)st.hard_count,
           (unsigned long long)st.max_restarts, (unsigned long long)st.agg_sum,
           (unsigned long long)st.agg_xor, st.elapsed_sec);
    if (interrupted) return 3;
    return st.failures_count ? 1 : 0;
}

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: see header\n"); return 2; }
    P = atoi(argv[2]);
    int t = atoi(argv[3]);
    if (P < 3 || P > 62 || t < 1 || t > P - 1) { fprintf(stderr, "bad p/t\n"); return 2; }
    build_tables();
    double t0 = now_sec();

    if (!strcmp(argv[1], "sweep")) return run_sweep(t, argc, argv);

    if (!strcmp(argv[1], "count")) {
        COMPLEMENT = 0; LIMIT = 0;
        for (int i = 4; i < argc; i++) {
            if (!strcmp(argv[i], "--complement")) COMPLEMENT = 1;
            else if (!strcmp(argv[i], "--limit") && i + 1 < argc)
                LIMIT = strtoull(argv[++i], NULL, 10);
        }
        T_ENUM = COMPLEMENT ? (P - 1 - t) : t;
        hash_chain = 0xcbf29ce484222325ULL;
        if (T_ENUM == 0) {
            combos = 1;
            handle_rep(0);
        } else {
            enumerate_rec(2, 1, 0b10ULL); /* element 1 fixed in nonempty set */
        }
        double dt = now_sec() - t0;
        printf("p=%d t=%d complement=%d combos=%llu orbits=%llu failures=%llu "
               "max_greedy_restarts=%llu hash=%016llx seconds=%.3f "
               "combos_per_sec=%.0f orbits_per_sec=%.0f%s\n",
               P, t, COMPLEMENT, (unsigned long long)combos,
               (unsigned long long)orbits, (unsigned long long)failures,
               (unsigned long long)max_restarts_seen,
               (unsigned long long)hash_chain, dt,
               combos / dt, orbits / dt, LIMIT ? " [LIMITED: counts meaningless]" : "");
        return failures ? 1 : 0;
    }

    if (!strcmp(argv[1], "bench")) {
        long N = atol(argv[4]);
        uint64_t rng = strtoull(argv[5], NULL, 10) | 1;
        long canon = 0, witnessed = 0;
        long long restarts_sum = 0;
        int pool[64], elems[64], ord[64];
        for (long iter = 0; iter < N; iter++) {
            for (int a = 2; a < P; a++) pool[a - 2] = a;
            uint64_t mask = 0b10ULL;
            for (int i = 0; i < t - 1; i++) { /* partial Fisher-Yates */
                int j = i + rng_next(&rng) % (P - 2 - i);
                int tmp = pool[i]; pool[i] = pool[j]; pool[j] = tmp;
                mask |= 1ULL << pool[i];
            }
            if (!is_canonical(mask)) continue;
            canon++;
            int n = 0;
            for (int a = 1; a < P; a++) if (mask >> a & 1ULL) elems[n++] = a;
            int r = greedy_ordering(mask, t, mask ^ 0x47541ULL, 10000, ord);
            if (r && verify_ordering(elems, t, ord)) { witnessed++; restarts_sum += r; }
        }
        double dt = now_sec() - t0;
        printf("bench p=%d t=%d N=%ld canonical=%ld (%.4f) witnessed=%ld "
               "mean_restarts=%.2f seconds=%.3f sets_per_sec=%.0f "
               "canonical_per_sec=%.0f\n",
               P, t, N, canon, (double)canon / N, witnessed,
               canon ? (double)restarts_sum / canon : 0, dt, N / dt, canon / dt);
        return 0;
    }

    fprintf(stderr, "unknown mode %s\n", argv[1]);
    return 2;
}
