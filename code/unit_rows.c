/*
 * Independent enumeration of normalized unit rows over GF(p^f).
 *
 * A row s in {+-1}^4 with s_1 = +1.  Entries V_j = s_j U_j with U_1 = 1 and
 * U_2, U_3, U_4 nonzero fourth powers.  We impose
 *   - the twelve one-flip tests lambda_i (lambda_j V_j + lambda_k V_k), squares
 *     with zero allowed, and
 *   - the four aligned products (sum lambda_j V_j)(sum lambda_j / V_j), squares
 *     with zero allowed (flag -a to drop these),
 * and classify survivors by the cancellation graph of the V_j (edgeless or
 * connected) and by which aligned sums vanish.  For edgeless survivors the output lists the masks of
 * vanishing sums sum lambda_j V_j, the number with some vanishing reciprocal sum
 * sum lambda_j / V_j, and the number with no aligned cancellation of either kind.
 *
 * Field arithmetic uses Zech logarithms built from a primitive element found by
 * brute force for a modulus found by brute force (first monic irreducible in
 * lexicographic order of coefficients), so the representation is unrelated to
 * the repository's code.
 *
 * usage: unit_rows p f [-a] [-e]     (q = p^f must be 1 mod 4)
 *   build: gcc -O3 -o unit_rows code/unit_rows.c
 *   -a   omit the aligned products
 *   -e   print every edgeless survivor (logs of U_2,U_3,U_4)
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

static int P, F, Q, QM1;
static int *EXP, *LOG, *ZECH;  /* ZECH[k] = log(1+g^k), -1 if 1+g^k = 0 */
#define ZERO (-1)

static int poly_mulmod(const int *a, const int *b, const int *mod, int *out) {
    int tmp[64];
    memset(tmp, 0, sizeof tmp);
    for (int i = 0; i < F; i++)
        for (int j = 0; j < F; j++)
            tmp[i + j] = (tmp[i + j] + a[i] * b[j]) % P;
    for (int d = 2 * F - 2; d >= F; d--) {
        int c = tmp[d];
        if (!c) continue;
        for (int i = 0; i <= F; i++)
            tmp[d - F + i] = ((tmp[d - F + i] - c * mod[i]) % P + P) % P;
    }
    for (int i = 0; i < F; i++) out[i] = tmp[i];
    return 0;
}

static int encode(const int *a) { int v = 0; for (int i = F - 1; i >= 0; i--) v = v * P + a[i]; return v; }
static void decode(int v, int *a) { for (int i = 0; i < F; i++) { a[i] = v % P; v /= P; } }

static int is_irreducible(const int *mod) {
    /* brute force: no factor of degree <= F/2, by testing x^(p^k) - x */
    /* simpler: check element x has multiplicative order dividing p^F - 1 and that
       x^(p^k) != x for 0<k<F, which characterizes irreducibility for squarefree
       polynomials; we additionally check squarefreeness by the order test below. */
    int x[64] = {0}, cur[64], tmp[64];
    if (F == 1) return 1;
    x[1] = 1;
    memcpy(cur, x, sizeof cur);
    for (int k = 1; k <= F; k++) {
        /* cur = cur^p */
        int base[64]; memcpy(base, cur, sizeof base);
        int res[64] = {0}; res[0] = 1;
        for (int e = 0; e < P; e++) { poly_mulmod(res, base, mod, tmp); memcpy(res, tmp, sizeof res); }
        memcpy(cur, res, sizeof cur);
        int same = 1;
        for (int i = 0; i < F; i++) if (cur[i] != x[i]) same = 0;
        if (k < F && same) return 0;
        if (k == F && !same) return 0;
    }
    /* x^(p^F) = x and x^(p^k) != x for k<F with F prime power not guaranteed; check gcd-type
       condition: for each prime divisor r of F, x^(p^(F/r)) != x */
    for (int r = 2; r <= F; r++) {
        if (F % r) continue;
        int isprime = 1; for (int d = 2; d * d <= r; d++) if (r % d == 0) isprime = 0;
        if (!isprime) continue;
        int kk = F / r;
        memcpy(cur, x, sizeof cur);
        for (int k = 0; k < kk; k++) {
            int base[64]; memcpy(base, cur, sizeof base);
            int res[64] = {0}; res[0] = 1;
            for (int e = 0; e < P; e++) { poly_mulmod(res, base, mod, tmp); memcpy(res, tmp, sizeof res); }
            memcpy(cur, res, sizeof cur);
        }
        int same = 1; for (int i = 0; i < F; i++) if (cur[i] != x[i]) same = 0;
        if (same) return 0;
    }
    return 1;
}

static void build_field(void) {
    int mod[65];
    Q = 1; for (int i = 0; i < F; i++) Q *= P;
    QM1 = Q - 1;
    /* find irreducible monic modulus */
    int found = 0;
    for (int code = 0; code < Q && !found; code++) {
        decode(code, mod); mod[F] = 1;
        if (F > 1 && mod[0] == 0) continue;
        if (F == 1) { mod[0] = 0; found = 1; break; }
        if (is_irreducible(mod)) found = 1;
    }
    if (!found) { fprintf(stderr, "no modulus\n"); exit(1); }
    EXP = malloc(sizeof(int) * 2 * Q); LOG = malloc(sizeof(int) * Q); ZECH = malloc(sizeof(int) * Q);
    /* find primitive element */
    for (int g = 1; g < Q; g++) {
        int a[64], cur[64], tmp[64];
        decode(g, a);
        memset(cur, 0, sizeof cur); cur[0] = 1;
        for (int i = 0; i < Q; i++) LOG[i] = -2;
        int ok = 1;
        for (int k = 0; k < QM1; k++) {
            int v = encode(cur);
            if (F == 1) v = cur[0];
            if (LOG[v] != -2) { ok = 0; break; }
            LOG[v] = k; EXP[k] = v;
            if (F == 1) cur[0] = cur[0] * g % P;
            else { poly_mulmod(cur, a, mod, tmp); memcpy(cur, tmp, sizeof cur); }
        }
        if (ok) break;
    }
    for (int k = QM1; k < 2 * Q; k++) EXP[k] = EXP[k - QM1];
    LOG[0] = ZERO;
    /* Zech: 1 + g^k */
    for (int k = 0; k < QM1; k++) {
        int a[64], b[64], c[64];
        decode(EXP[k], a); decode(1, b);
        if (F == 1) { int v = (EXP[k] + 1) % P; ZECH[k] = v ? LOG[v] : ZERO; continue; }
        for (int i = 0; i < F; i++) c[i] = (a[i] + b[i]) % P;
        int v = encode(c);
        ZECH[k] = v ? LOG[v] : ZERO;
    }
}

/* logs, ZERO means 0 */
static inline int lmul(int a, int b) { if (a == ZERO || b == ZERO) return ZERO; int s = a + b; return s >= QM1 ? s - QM1 : s; }
static inline int ladd(int a, int b) {
    if (a == ZERO) return b;
    if (b == ZERO) return a;
    int d = b - a; if (d < 0) d += QM1;
    int z = ZECH[d]; if (z == ZERO) return ZERO;
    int s = a + z; return s >= QM1 ? s - QM1 : s;
}
static inline int linv(int a) { return a == 0 ? 0 : QM1 - a; }
static int LOGM1, LOG2;
static inline int is_sq(int a) { return a == ZERO || (a % 2 == 0); }
static inline int lscale(int c, int a) {   /* c in {1,-1,2,-2} */
    if (a == ZERO) return ZERO;
    int r = a;
    if (c < 0) r = lmul(r, LOGM1);
    if (c == 2 || c == -2) r = lmul(r, LOG2);
    return r;
}

static const int LAM[4][4] = {{-1,-1,1,0},{-1,1,0,1},{2,0,-1,-1},{0,2,-1,1}};

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: %s p f [-a] [-e]\n", argv[0]); return 1; }
    P = atoi(argv[1]); F = atoi(argv[2]);
    int use_aligned = 1, print_edgeless = 0;
    for (int i = 3; i < argc; i++) { if (!strcmp(argv[i], "-a")) use_aligned = 0; if (!strcmp(argv[i], "-e")) print_edgeless = 1; }
    build_field();
    LOGM1 = QM1 / 2;
    LOG2 = LOG[2 % P];
    if (F > 1) { int a[64] = {0}; a[0] = 2 % P; LOG2 = LOG[encode(a)]; }
    if (QM1 % 4) { fprintf(stderr, "need q = 1 mod 4\n"); return 1; }
    printf("p=%d f=%d q=%d  -1 %s fourth power, 2 %s square\n", P, F, Q,
           (LOGM1 % 4 == 0) ? "is a" : "is not a", is_sq(LOG2) ? "is a" : "is not a");
    long long total_all = 0, total_edgeless = 0, total_connected = 0;
    for (int row = 0; row < 8; row++) {
        int s[4] = {1, (row & 4) ? -1 : 1, (row & 2) ? -1 : 1, (row & 1) ? -1 : 1};
        long long surv = 0, edgeless = 0, connected = 0, cancel_hist[16] = {0}, recip_cancel = 0, clean = 0;
        /* candidates for each slot: V_j = s_j U_j, U_j = g^(4k) */
        int ncand = QM1 / 4;
        int *cand[4];
        int nc[4];
        for (int j = 1; j < 4; j++) {
            cand[j] = malloc(sizeof(int) * ncand); nc[j] = 0;
            for (int k = 0; k < ncand; k++) {
                int v = 4 * k; if (s[j] < 0) v = lmul(v, LOGM1);
                /* necessary tests involving slot 1 (V_1 = 1) and slot j only */
                int t1, t2;
                if (j == 1) { t1 = ladd(0, v); t2 = ladd(v, LOGM1); }          /* 1+B, B-1 */
                else if (j == 2) { t1 = ladd(0, lmul(v, LOGM1)); t2 = ladd(v, lmul(LOG2, LOGM1)); } /* 1-C, C-2 */
                else { t1 = ladd(v, LOGM1); t2 = ladd(v, lmul(LOG2, LOGM1)); }  /* D-1, D-2 */
                if (!is_sq(t1) || !is_sq(t2)) continue;
                cand[j][nc[j]++] = v;
            }
        }
        for (int ib = 0; ib < nc[1]; ib++) {
            int B = cand[1][ib];
            int V[4]; V[0] = 0; V[1] = B;
            for (int ic = 0; ic < nc[2]; ic++) {
                V[2] = cand[2][ic];
                /* quick prune with tests not involving slot 4 */
                for (int id = 0; id < nc[3]; id++) {
                    V[3] = cand[3][id];
                    int ok = 1;
                    /* twelve flip tests */
                    for (int L = 0; L < 4 && ok; L++) {
                        for (int i = 0; i < 4 && ok; i++) {
                            if (!LAM[L][i]) continue;
                            int sum = ZERO;
                            for (int j = 0; j < 4; j++) {
                                if (j == i || !LAM[L][j]) continue;
                                sum = ladd(sum, lscale(LAM[L][j], V[j]));
                            }
                            int t = lscale(LAM[L][i], sum);
                            if (!is_sq(t)) ok = 0;
                        }
                    }
                    if (!ok) continue;
                    int cancel = 0, rc = 0;
                    for (int L = 0; L < 4 && ok; L++) {
                        int a = ZERO, b = ZERO;
                        for (int j = 0; j < 4; j++) {
                            if (!LAM[L][j]) continue;
                            a = ladd(a, lscale(LAM[L][j], V[j]));
                            b = ladd(b, lscale(LAM[L][j], linv(V[j])));
                        }
                        if (a == ZERO) cancel |= 1 << L;
                        if (b == ZERO) rc = 1;
                        if (use_aligned && !is_sq(lmul(a, b)) && a != ZERO && b != ZERO) ok = 0;
                    }
                    if (!ok) continue;
                    surv++;
                    /* cancellation graph: edge jk if lambda_j V_j + lambda_k V_k = 0 in a triple */
                    int edges = 0, adj[4] = {0, 0, 0, 0};
                    for (int L = 0; L < 4; L++)
                        for (int j = 0; j < 4; j++) for (int k = j + 1; k < 4; k++) {
                            if (!LAM[L][j] || !LAM[L][k]) continue;
                            if (ladd(lscale(LAM[L][j], V[j]), lscale(LAM[L][k], V[k])) == ZERO) {
                                edges++; adj[j] |= 1 << k; adj[k] |= 1 << j;
                            }
                        }
                    {   /* connectivity of the cancellation graph on the four slots */
                        int seen = 1, grow = 1;
                        while (grow) {
                            grow = 0;
                            for (int v = 0; v < 4; v++)
                                if ((seen >> v & 1) && (adj[v] | seen) != seen) { seen |= adj[v]; grow = 1; }
                        }
                        if (seen == 15) connected++;
                    }
                    if (!edges) {
                        edgeless++;
                        cancel_hist[cancel]++;
                        if (rc) recip_cancel++;
                        if (!cancel && !rc) clean++;
                        if (print_edgeless)
                            printf("  row %+d%+d%+d%+d  logV = (0,%d,%d,%d) aligned-zero mask %d\n",
                                   s[0], s[1], s[2], s[3], V[1], V[2], V[3], cancel);
                    }
                }
            }
        }
        printf("row %c%c%c%c: survivors %lld, edgeless %lld, connected %lld", '+', s[1] > 0 ? '+' : '-', s[2] > 0 ? '+' : '-', s[3] > 0 ? '+' : '-', surv, edgeless, connected);
        if (edgeless) {
            printf("  [aligned-zero masks:");
            for (int m = 0; m < 16; m++) if (cancel_hist[m]) printf(" %d:%lld", m, cancel_hist[m]);
            printf("; reciprocal zero %lld; no aligned cancellation %lld]", recip_cancel, clean);
        }
        printf("\n");
        total_all += surv; total_edgeless += edgeless; total_connected += connected;
        for (int j = 1; j < 4; j++) free(cand[j]);
    }
    printf("total survivors %lld, edgeless %lld, connected %lld\n", total_all, total_edgeless, total_connected);
    return 0;
}
