/*
 * Multi-threaded C11 CPU Zero-Float __int128 Infinite-Height Vertical Transfer
 * Matrix Program for C_38a (Square-Lattice Self-Avoiding Walk Connective Constant LB).
 *
 * Uses pure uint64_t / unsigned __int128 fixed-point integer arithmetic (SCALE = 2^52)
 * with exact floor (LB) and exact ceil (UB) rational scaling by x = P / Q, exact
 * DP ranking/unranking of 0-star, 1-star, and valid 2-star Motzkin frontiers,
 * exact integer Perron-Frobenius geometric tail bounds, and exact integer Kesten
 * irreducible-bridge renewal. Supports both right-to-left (--dir rl, default) and
 * left-to-right (--dir lr) column traversal.
 *
 * Build:
 *   gcc -O3 -std=c11 -Wall -Wextra -pthread c38a_transfer_cpu.c -o c38a_transfer_cpu
 *
 * Usage:
 *   ./c38a_transfer_cpu <s_min> <s_max> <P> <Q> [max_iter=900] [nthreads=8]
 *                       [--dir rl|lr] [--dry-steps K] [--nc]
 */
#define _POSIX_C_SOURCE 200809L

#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef uint64_t u64;
typedef unsigned __int128 u128;

#define SCALE      (1ULL << 52)
#define L_DEN      1000000000ULL
#define MAXL       22
#define MAXD       12
#define MAX_THREADS 128

static double wall_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

typedef struct {
    u64 c0[MAXL + 1][MAXD + 1];
    u64 c1[MAXL + 1][MAXD + 1][2];
    u64 c2_pre[MAXL + 1][MAXD + 1];
    u64 c2_mid[MAXL + 1][MAXD + 1][MAXD + 1];
} IntDP;

static IntDP g_dp;

static void init_dp(void) {
    memset(&g_dp, 0, sizeof(g_dp));
    g_dp.c0[0][0] = 1;
    for (int r = 1; r <= MAXL; ++r) {
        for (int d = 0; d <= MAXD; ++d) {
            g_dp.c0[r][d] = g_dp.c0[r - 1][d]
                          + (d + 1 <= MAXD ? g_dp.c0[r - 1][d + 1] : 0)
                          + (d > 0 ? g_dp.c0[r - 1][d - 1] : 0);
        }
    }
    g_dp.c1[0][0][1] = 1;
    for (int r = 1; r <= MAXL; ++r) {
        for (int d = 0; d <= MAXD; ++d) {
            for (int f = 0; f <= 1; ++f) {
                g_dp.c1[r][d][f] = g_dp.c1[r - 1][d][f]
                                 + (d + 1 <= MAXD ? g_dp.c1[r - 1][d + 1][f] : 0)
                                 + (d > 0 ? g_dp.c1[r - 1][d - 1][f] : 0)
                                 + (f == 0 ? g_dp.c1[r - 1][d][1] : 0);
            }
        }
    }
    for (int r = 1; r <= MAXL; ++r) {
        for (int o = 0; o <= MAXD; ++o) {
            for (int i = 0; i <= MAXD; ++i) {
                g_dp.c2_mid[r][o][i] = g_dp.c2_mid[r - 1][o][i]
                                     + (i + 1 <= MAXD ? g_dp.c2_mid[r - 1][o][i + 1] : 0)
                                     + (i > 0 ? g_dp.c2_mid[r - 1][o][i - 1] : 0)
                                     + (i == 0 ? g_dp.c0[r - 1][o] : 0);
            }
        }
    }
    for (int r = 1; r <= MAXL; ++r) {
        for (int d = 0; d <= MAXD; ++d) {
            g_dp.c2_pre[r][d] = g_dp.c2_pre[r - 1][d]
                              + (d + 1 <= MAXD ? g_dp.c2_pre[r - 1][d + 1] : 0)
                              + (d > 0 ? g_dp.c2_pre[r - 1][d - 1] : 0)
                              + g_dp.c2_mid[r - 1][d][0];
        }
    }
}

static inline int g2(u64 k, int i) { return (int)((k >> (2 * i)) & 3ULL); }
static inline u64 s2(u64 k, int i, int v) {
    return (k & ~(3ULL << (2 * i))) | ((u64)v << (2 * i));
}

static inline int match_partner(u64 k, int idx, int len) {
    int v = g2(k, idx);
    int dir = (v == 1) ? +1 : -1;
    int d = 1;
    for (int i = idx + dir; i >= 0 && i < len; i += dir) {
        int c = g2(k, i);
        if (c == v) d++;
        else if (c == (3 - v)) { if (--d == 0) return i; }
    }
    return -1;
}

static inline u64 rk0(u64 cfg, int len) {
    u64 r = 0; int d = 0;
    for (int i = 0; i < len; ++i) {
        int c = g2(cfg, i), rem = len - 1 - i;
        if (c > 0) r += g_dp.c0[rem][d];
        if (c > 1 && d + 1 <= MAXD) r += g_dp.c0[rem][d + 1];
        d += (c == 1) - (c == 2);
    }
    return r;
}

static inline u64 urk0(u64 r, int len) {
    u64 cfg = 0; int d = 0;
    for (int i = 0; i < len; ++i) {
        int rem = len - 1 - i;
        u64 w0 = g_dp.c0[rem][d];
        if (r < w0) continue;
        r -= w0;
        u64 w1 = (d + 1 <= MAXD) ? g_dp.c0[rem][d + 1] : 0;
        if (r < w1) { cfg |= (1ULL << (2 * i)); d++; continue; }
        r -= w1;
        cfg |= (2ULL << (2 * i)); d--;
    }
    return cfg;
}

static inline u64 rk1(u64 cfg, int len) {
    u64 r = 0; int d = 0, f = 0;
    for (int i = 0; i < len; ++i) {
        int c = g2(cfg, i), rem = len - 1 - i;
        if (c > 0) r += g_dp.c1[rem][d][f];
        if (c > 1 && d + 1 <= MAXD) r += g_dp.c1[rem][d + 1][f];
        if (c > 2 && d > 0) r += g_dp.c1[rem][d - 1][f];
        if (c == 1) d++; else if (c == 2) d--; else if (c == 3) f = 1;
    }
    return r;
}

static inline u64 urk1(u64 r, int len) {
    u64 cfg = 0; int d = 0, f = 0;
    for (int i = 0; i < len; ++i) {
        int rem = len - 1 - i;
        u64 w0 = g_dp.c1[rem][d][f];
        if (r < w0) continue;
        r -= w0;
        u64 w1 = (d + 1 <= MAXD) ? g_dp.c1[rem][d + 1][f] : 0;
        if (r < w1) { cfg |= (1ULL << (2 * i)); d++; continue; }
        r -= w1;
        u64 w2 = (d > 0) ? g_dp.c1[rem][d - 1][f] : 0;
        if (r < w2) { cfg |= (2ULL << (2 * i)); d--; continue; }
        r -= w2;
        cfg |= (3ULL << (2 * i)); f = 1;
    }
    return cfg;
}

static inline u64 rk2(u64 cfg, int len) {
    u64 r = 0; int ph = 0, o = 0, in = 0;
    for (int i = 0; i < len; ++i) {
        int c = g2(cfg, i), rem = len - 1 - i;
        if (ph == 0) {
            if (c > 0) r += g_dp.c2_pre[rem][o];
            if (c > 1 && o + 1 <= MAXD) r += g_dp.c2_pre[rem][o + 1];
            if (c > 2 && o > 0) r += g_dp.c2_pre[rem][o - 1];
            if (c == 1) o++; else if (c == 2) o--; else if (c == 3) { ph = 1; in = 0; }
        } else if (ph == 1) {
            if (c == 2 && in == 0) return ~0ULL;
            if (c == 3 && in != 0) return ~0ULL;
            if (c > 0) r += g_dp.c2_mid[rem][o][in];
            if (c > 1 && in + 1 <= MAXD) r += g_dp.c2_mid[rem][o][in + 1];
            if (c > 2 && in > 0) r += g_dp.c2_mid[rem][o][in - 1];
            if (c == 1) in++; else if (c == 2) in--; else if (c == 3) ph = 2;
        } else {
            if (c > 0) r += g_dp.c0[rem][o];
            if (c > 1 && o + 1 <= MAXD) r += g_dp.c0[rem][o + 1];
            o += (c == 1) - (c == 2);
        }
    }
    return (ph == 2 && o == 0) ? r : ~0ULL;
}

static inline u64 urk2(u64 r, int len) {
    u64 cfg = 0; int ph = 0, o = 0, in = 0;
    for (int i = 0; i < len; ++i) {
        int rem = len - 1 - i;
        if (ph == 0) {
            u64 w0 = g_dp.c2_pre[rem][o];
            if (r < w0) continue;
            r -= w0;
            u64 w1 = (o + 1 <= MAXD) ? g_dp.c2_pre[rem][o + 1] : 0;
            if (r < w1) { cfg |= (1ULL << (2 * i)); o++; continue; }
            r -= w1;
            u64 w2 = (o > 0) ? g_dp.c2_pre[rem][o - 1] : 0;
            if (r < w2) { cfg |= (2ULL << (2 * i)); o--; continue; }
            r -= w2;
            cfg |= (3ULL << (2 * i)); ph = 1; in = 0;
        } else if (ph == 1) {
            u64 w0 = g_dp.c2_mid[rem][o][in];
            if (r < w0) continue;
            r -= w0;
            u64 w1 = (in + 1 <= MAXD) ? g_dp.c2_mid[rem][o][in + 1] : 0;
            if (r < w1) { cfg |= (1ULL << (2 * i)); in++; continue; }
            r -= w1;
            u64 w2 = (in > 0) ? g_dp.c2_mid[rem][o][in - 1] : 0;
            if (r < w2) { cfg |= (2ULL << (2 * i)); in--; continue; }
            r -= w2;
            cfg |= (3ULL << (2 * i)); ph = 2;
        } else {
            u64 w0 = g_dp.c0[rem][o];
            if (r < w0) continue;
            r -= w0;
            u64 w1 = (o + 1 <= MAXD) ? g_dp.c0[rem][o + 1] : 0;
            if (r < w1) { cfg |= (1ULL << (2 * i)); o++; continue; }
            r -= w1;
            cfg |= (2ULL << (2 * i)); o--;
        }
    }
    return cfg;
}

static inline u64 urk_m(int mode, u64 idx, int len, u64 M) {
    if (mode == 0) return urk0(idx, len);
    if (mode == 1) return urk1(idx, len);
    return (idx < M) ? urk0(idx, len) : urk2(idx - M, len);
}

static inline u64 rk_m(int mode, u64 cfg, int len, u64 M, int two) {
    if (mode == 0) return rk0(cfg, len);
    if (mode == 1) return rk1(cfg, len);
    if (!two) return rk0(cfg, len);
    u64 r2 = rk2(cfg, len);
    return (r2 == ~0ULL) ? ~0ULL : (M + r2);
}

static inline u64 mul_rat(u64 val, u64 num, u64 den, int dir, int *ovf) {
    u128 prod = (u128)val * (u128)num;
    u128 q = (dir < 0)
           ? (prod / (u128)den)
           : ((prod + (u128)(den - 1ULL)) / (u128)den);
    if (q > (u128)UINT64_MAX) {
        *ovf = 1;
        return UINT64_MAX;
    }
    return (u64)q;
}

static inline u64 mode_size(int mode, u64 M, u64 N1, u64 N2) {
    return (mode == 0) ? M : ((mode == 1) ? N1 : (M + N2));
}

/*
 * Checked atomic accumulation: any wraparound across 2^64 guarantees that
 * the thread crossing UINT64_MAX observes old > UINT64_MAX - val, setting
 * *ovf = 1 so the caller aborts immediately rather than accepting wrapped sums.
 */
static inline void atomic_add_u64(u64 *addr, u64 val, int *ovf) {
    u64 old = __atomic_fetch_add(addr, val, __ATOMIC_RELAXED);
    if (old > UINT64_MAX - val) *ovf = 1;
}

typedef struct {
    int op; /* 0=pad_zero, 1=drop_zero, 2=cell_rtl, 3=cell_lr, 4=axpy, 5=shl, 6=max, 7=max_ratio */
    int in_mode, out_mode, dir, cell_kind, rtl;
    int j, s, allow_loop_bug, shift;
    u64 beg, end;
    u64 M_s, M_sp1;
    u64 P, Q, P2, Q2;
    u64 mult_num, mult_den;
    const u64 *in_v;
    const u64 *in_v2;
    u64 *out_v;
    u64 res_max;
    int overflow;
} WorkJob;

static void *worker_fn(void *arg) {
    WorkJob *w = (WorkJob *)arg;
    if (w->op == 0) {
        /* Pad 0 kink at boundary (len s -> len s+1) */
        for (u64 idx = w->beg; idx < w->end; ++idx) {
            u64 val = w->in_v[idx];
            if (val == 0ULL) continue;
            u64 cfg = urk_m(w->in_mode, idx, w->s, w->M_s);
            int two = (w->in_mode == 2 && idx >= w->M_s) ? 1 : 0;
            u64 nk = w->rtl ? cfg : (cfg << 2);
            u64 oidx = rk_m(w->in_mode, nk, w->s + 1, w->M_sp1, two);
            w->out_v[oidx] = val;
        }
    } else if (w->op == 1) {
        /* Drop 0 kink at boundary (len s+1 -> len s) */
        u64 mask = (1ULL << (2 * w->s)) - 1ULL;
        for (u64 idx = w->beg; idx < w->end; ++idx) {
            u64 val = w->in_v[idx];
            if (val == 0ULL) continue;
            u64 cfg = urk_m(w->out_mode, idx, w->s + 1, w->M_sp1);
            if (w->rtl) {
                if ((cfg & 3ULL) != 0ULL) continue;
            } else {
                if ((cfg >> (2 * w->s)) != 0ULL) continue;
            }
            int two = (w->out_mode == 2 && idx >= w->M_sp1) ? 1 : 0;
            u64 nk = w->rtl ? (cfg >> 2) : (cfg & mask);
            u64 oidx = rk_m(w->out_mode, nk, w->s, w->M_s, two);
            w->out_v[oidx] = val;
        }
    } else if (w->op == 2) {
        /* Right-to-left single cell transition at column j (j = s-1 .. 0) */
        int len = w->s + 1;
        int j = w->j;
        int ovf = 0;
        for (u64 idx = w->beg; idx < w->end; ++idx) {
            u64 val = w->in_v[idx];
            if (val == 0ULL) continue;
            u64 cfg = urk_m(w->in_mode, idx, len, w->M_sp1);
            int in_two = (w->in_mode == 2 && idx >= w->M_sp1) ? 1 : 0;
            int D = g2(cfg, j);
            int R = g2(cfg, j + 1);
            int deg = (D != 0) + (R != 0);
            u64 base = s2(s2(cfg, j, 0), j + 1, 0);

            if (w->cell_kind == 3) {
                if (deg == 0) {
                    u64 oidx = rk_m(w->out_mode, base, len, w->M_sp1, 0);
                    atomic_add_u64(w->out_v + oidx, val, &ovf);
                }
            } else if (w->cell_kind == 1 || w->cell_kind == 2) {
                if (deg == 1) {
                    int in_idx = D ? j : (j + 1);
                    int in_t = D ? D : R;
                    if (in_t == 3) {
                        if (w->cell_kind == 2) {
                            u64 oidx = rk_m(w->out_mode, base, len, w->M_sp1, 0);
                            atomic_add_u64(w->out_v + oidx, val, &ovf);
                        }
                    } else {
                        int p = match_partner(cfg, in_idx, len);
                        u64 nk = s2(base, p, 3);
                        int out_two = (w->cell_kind == 2) ? 1 : 0;
                        u64 oidx = rk_m(w->out_mode, nk, len, w->M_sp1, out_two);
                        if (oidx != ~0ULL) atomic_add_u64(w->out_v + oidx, val, &ovf);
                    }
                } else if (deg == 0) {
                    u64 vx = mul_rat(val, w->P, w->Q, w->dir, &ovf);
                    int out_two = (w->cell_kind == 2) ? 1 : 0;
                    {
                        u64 nk = s2(base, j + 1, 3);
                        u64 oidx = rk_m(w->out_mode, nk, len, w->M_sp1, out_two);
                        if (oidx != ~0ULL) atomic_add_u64(w->out_v + oidx, vx, &ovf);
                    }
                    if (j > 0) {
                        u64 nk = s2(base, j, 3);
                        u64 oidx = rk_m(w->out_mode, nk, len, w->M_sp1, out_two);
                        if (oidx != ~0ULL) atomic_add_u64(w->out_v + oidx, vx, &ovf);
                    }
                }
            } else {
                if (deg == 0) {
                    u64 oidx = rk_m(w->out_mode, base, len, w->M_sp1, in_two);
                    atomic_add_u64(w->out_v + oidx, val, &ovf);
                    if (j > 0) {
                        u64 vx2 = mul_rat(val, w->P2, w->Q2, w->dir, &ovf);
                        u64 nk = s2(s2(base, j, 1), j + 1, 2);
                        u64 oidx2 = rk_m(w->out_mode, nk, len, w->M_sp1, in_two);
                        if (oidx2 != ~0ULL) atomic_add_u64(w->out_v + oidx2, vx2, &ovf);
                    }
                } else if (deg == 1) {
                    int in_t = D ? D : R;
                    u64 vx = mul_rat(val, w->P, w->Q, w->dir, &ovf);
                    {
                        u64 nk = s2(base, j + 1, in_t);
                        u64 oidx = rk_m(w->out_mode, nk, len, w->M_sp1, in_two);
                        if (oidx != ~0ULL) atomic_add_u64(w->out_v + oidx, vx, &ovf);
                    }
                    if (j > 0) {
                        u64 nk = s2(base, j, in_t);
                        u64 oidx = rk_m(w->out_mode, nk, len, w->M_sp1, in_two);
                        if (oidx != ~0ULL) atomic_add_u64(w->out_v + oidx, vx, &ovf);
                    }
                } else {
                    if (D == 1 && R == 2 && !w->allow_loop_bug) continue;
                    u64 nk = base;
                    int out_two = in_two;
                    if (D == 1 && R == 1) nk = s2(nk, match_partner(cfg, j + 1, len), 1);
                    else if (D == 2 && R == 2) nk = s2(nk, match_partner(cfg, j, len), 2);
                    else if (D == 2 && R == 1) { /* outer partners stay matched */ }
                    else if (D == 1 && R == 2) { /* only reachable when allow_loop_bug != 0 */ }
                    else if (D == 3 && R == 3) { out_two = 0; }
                    else if (D == 3 || R == 3) {
                        int aidx = (D == 3) ? (j + 1) : j;
                        nk = s2(nk, match_partner(cfg, aidx, len), 3);
                    }
                    u64 oidx = rk_m(w->out_mode, nk, len, w->M_sp1, out_two);
                    if (oidx != ~0ULL) atomic_add_u64(w->out_v + oidx, val, &ovf);
                }
            }
        }
        w->overflow = ovf;
    } else if (w->op == 3) {
        /* Left-to-right single cell transition at column j (j = 0 .. s-1) */
        int len = w->s + 1;
        int j = w->j;
        int ovf = 0;
        for (u64 idx = w->beg; idx < w->end; ++idx) {
            u64 val = w->in_v[idx];
            if (val == 0ULL) continue;
            u64 cfg = urk_m(w->in_mode, idx, len, w->M_sp1);
            int in_two = (w->in_mode == 2 && idx >= w->M_sp1) ? 1 : 0;
            int L = g2(cfg, j);
            int D = g2(cfg, j + 1);
            int deg = (L != 0) + (D != 0);
            u64 base = s2(s2(cfg, j, 0), j + 1, 0);

            if (w->cell_kind == 3) {
                if (deg == 0) {
                    u64 oidx = rk_m(w->out_mode, base, len, w->M_sp1, 0);
                    atomic_add_u64(w->out_v + oidx, val, &ovf);
                }
            } else if (w->cell_kind == 1 || w->cell_kind == 2) {
                if (deg == 1) {
                    int in_idx = L ? j : (j + 1);
                    int in_t = L ? L : D;
                    if (in_t == 3) {
                        if (w->cell_kind == 2) {
                            u64 oidx = rk_m(w->out_mode, base, len, w->M_sp1, 0);
                            atomic_add_u64(w->out_v + oidx, val, &ovf);
                        }
                    } else {
                        int p = match_partner(cfg, in_idx, len);
                        u64 nk = s2(base, p, 3);
                        int out_two = (w->cell_kind == 2) ? 1 : 0;
                        u64 oidx = rk_m(w->out_mode, nk, len, w->M_sp1, out_two);
                        if (oidx != ~0ULL) atomic_add_u64(w->out_v + oidx, val, &ovf);
                    }
                } else if (deg == 0) {
                    u64 vx = mul_rat(val, w->P, w->Q, w->dir, &ovf);
                    int out_two = (w->cell_kind == 2) ? 1 : 0;
                    {
                        u64 nk = s2(base, j, 3);
                        u64 oidx = rk_m(w->out_mode, nk, len, w->M_sp1, out_two);
                        if (oidx != ~0ULL) atomic_add_u64(w->out_v + oidx, vx, &ovf);
                    }
                    if (j < w->s - 1) {
                        u64 nk = s2(base, j + 1, 3);
                        u64 oidx = rk_m(w->out_mode, nk, len, w->M_sp1, out_two);
                        if (oidx != ~0ULL) atomic_add_u64(w->out_v + oidx, vx, &ovf);
                    }
                }
            } else {
                if (deg == 0) {
                    u64 oidx = rk_m(w->out_mode, base, len, w->M_sp1, in_two);
                    atomic_add_u64(w->out_v + oidx, val, &ovf);
                    if (j < w->s - 1) {
                        u64 vx2 = mul_rat(val, w->P2, w->Q2, w->dir, &ovf);
                        u64 nk = s2(s2(base, j, 1), j + 1, 2);
                        u64 oidx2 = rk_m(w->out_mode, nk, len, w->M_sp1, in_two);
                        if (oidx2 != ~0ULL) atomic_add_u64(w->out_v + oidx2, vx2, &ovf);
                    }
                } else if (deg == 1) {
                    int in_t = L ? L : D;
                    u64 vx = mul_rat(val, w->P, w->Q, w->dir, &ovf);
                    {
                        u64 nk = s2(base, j, in_t);
                        u64 oidx = rk_m(w->out_mode, nk, len, w->M_sp1, in_two);
                        if (oidx != ~0ULL) atomic_add_u64(w->out_v + oidx, vx, &ovf);
                    }
                    if (j < w->s - 1) {
                        u64 nk = s2(base, j + 1, in_t);
                        u64 oidx = rk_m(w->out_mode, nk, len, w->M_sp1, in_two);
                        if (oidx != ~0ULL) atomic_add_u64(w->out_v + oidx, vx, &ovf);
                    }
                } else {
                    if (L == 1 && D == 2 && !w->allow_loop_bug) continue;
                    u64 nk = base;
                    int out_two = in_two;
                    if (L == 1 && D == 1) nk = s2(nk, match_partner(cfg, j + 1, len), 1);
                    else if (L == 2 && D == 2) nk = s2(nk, match_partner(cfg, j, len), 2);
                    else if (L == 2 && D == 1) { /* outer partners stay matched */ }
                    else if (L == 1 && D == 2) { /* only reachable when allow_loop_bug != 0 */ }
                    else if (L == 3 && D == 3) { out_two = 0; }
                    else if (L == 3 || D == 3) {
                        int aidx = (L == 3) ? (j + 1) : j;
                        nk = s2(nk, match_partner(cfg, aidx, len), 3);
                    }
                    u64 oidx = rk_m(w->out_mode, nk, len, w->M_sp1, out_two);
                    if (oidx != ~0ULL) atomic_add_u64(w->out_v + oidx, val, &ovf);
                }
            }
        }
        w->overflow = ovf;
    } else if (w->op == 4) {
        int ovf = 0;
        for (u64 i = w->beg; i < w->end; ++i) {
            u64 s = w->in_v[i];
            if (s == 0ULL) continue;
            u64 term = (w->mult_num == w->mult_den) ? s : mul_rat(s, w->mult_num, w->mult_den, w->dir, &ovf);
            if (ovf) break;
            u64 prev = w->out_v[i];
            if (prev > UINT64_MAX - term) { ovf = 1; break; }
            w->out_v[i] = prev + term;
        }
        w->overflow = ovf;
    } else if (w->op == 5) {
        int ovf = 0;
        int sh = w->shift;
        for (u64 i = w->beg; i < w->end; ++i) {
            u64 v = w->out_v[i];
            if (sh > 0 && (v >> (64 - sh)) != 0ULL) { ovf = 1; break; }
            w->out_v[i] = v << sh;
        }
        w->overflow = ovf;
    } else if (w->op == 6) {
        u64 mx = 0;
        for (u64 i = w->beg; i < w->end; ++i) if (w->in_v[i] > mx) mx = w->in_v[i];
        w->res_max = mx;
    } else if (w->op == 7) {
        u64 mx = 0;
        for (u64 i = w->beg; i < w->end; ++i) {
            u64 qi = w->in_v[i], pi = w->in_v2[i];
            if (qi == 0ULL) continue;
            u64 r;
            if (pi == 0ULL) {
                r = L_DEN + 1ULL;
            } else {
                u128 q128 = ((u128)qi * (u128)L_DEN + (u128)(pi - 1ULL)) / (u128)pi;
                r = (q128 >= (u128)(L_DEN + 1ULL)) ? (L_DEN + 1ULL) : (u64)q128;
            }
            if (r > mx) mx = r;
        }
        w->res_max = mx;
    }
    return NULL;
}

static void run_parallel(int nthreads, u64 n, const WorkJob *tmpl, u64 *out_max, int *out_ovf) {
    if (n == 0) {
        if (out_max) *out_max = 0;
        if (out_ovf) *out_ovf = 0;
        return;
    }
    int nt = (n < 4096ULL) ? 1 : nthreads;
    if (nt > MAX_THREADS) nt = MAX_THREADS;
    if (nt == 1) {
        WorkJob j = *tmpl;
        j.beg = 0; j.end = n; j.res_max = 0; j.overflow = 0;
        worker_fn(&j);
        if (out_max) *out_max = j.res_max;
        if (out_ovf) *out_ovf = j.overflow;
        return;
    }
    pthread_t th[MAX_THREADS];
    WorkJob jobs[MAX_THREADS];
    for (int t = 0; t < nt; ++t) {
        jobs[t] = *tmpl;
        jobs[t].beg = (n * (u64)t) / (u64)nt;
        jobs[t].end = (n * (u64)(t + 1)) / (u64)nt;
        jobs[t].res_max = 0;
        jobs[t].overflow = 0;
        int rc = pthread_create(&th[t], NULL, worker_fn, &jobs[t]);
        if (rc != 0) {
            fprintf(stderr, "FATAL: pthread_create failed for thread %d (rc=%d)\n", t, rc);
            exit(1);
        }
    }
    u64 mx = 0;
    int ovf = 0;
    for (int t = 0; t < nt; ++t) {
        int rc = pthread_join(th[t], NULL);
        if (rc != 0) {
            fprintf(stderr, "FATAL: pthread_join failed for thread %d (rc=%d)\n", t, rc);
            exit(1);
        }
        if (jobs[t].res_max > mx) mx = jobs[t].res_max;
        if (jobs[t].overflow) ovf = 1;
    }
    if (out_max) *out_max = mx;
    if (out_ovf) *out_ovf = ovf;
    else if (ovf) {
        fprintf(stderr, "FATAL: uint64 overflow detected in parallel transfer kernel\n");
        exit(3);
    }
}

static u64 vec_max(int nthreads, const u64 *v, u64 n) {
    WorkJob w; memset(&w, 0, sizeof(w));
    w.op = 6; w.in_v = v;
    u64 mx = 0;
    run_parallel(nthreads, n, &w, &mx, NULL);
    return mx;
}

static u64 vec_max_ratio(int nthreads, const u64 *q, const u64 *p, u64 n) {
    WorkJob w; memset(&w, 0, sizeof(w));
    w.op = 7; w.in_v = q; w.in_v2 = p;
    u64 mx = 0;
    run_parallel(nthreads, n, &w, &mx, NULL);
    return mx;
}

static void vec_shl(int nthreads, u64 *v, int sh, u64 n, int *ovf) {
    WorkJob w; memset(&w, 0, sizeof(w));
    w.op = 5; w.out_v = v; w.shift = sh;
    int o = 0;
    run_parallel(nthreads, n, &w, NULL, &o);
    if (o) *ovf = 1;
}

static void vec_axpy(int nthreads, u64 *dst, const u64 *src, u64 num, u64 den, int dir, u64 n, int *ovf) {
    WorkJob w; memset(&w, 0, sizeof(w));
    w.op = 4; w.out_v = dst; w.in_v = src; w.mult_num = num; w.mult_den = den; w.dir = dir;
    int o = 0;
    run_parallel(nthreads, n, &w, NULL, &o);
    if (o) *ovf = 1;
}

static void row_step_cpu(int nthreads, int rtl, int in_mode, int out_mode, int dir,
                         const u64 *in_v, u64 *out_v, u64 *bufA, u64 *bufB,
                         int s, u64 P, u64 Q, u64 P2, u64 Q2,
                         int has_start, int has_end, int allow_loop_bug, int *ovf) {
    u64 M_s = g_dp.c0[s][0], N1_s = g_dp.c1[s][0][0], N2_s = g_dp.c2_pre[s][0];
    u64 M_sp1 = g_dp.c0[s + 1][0], N1_sp1 = g_dp.c1[s + 1][0][0], N2_sp1 = g_dp.c2_pre[s + 1][0];
    u64 n_in_s = mode_size(in_mode, M_s, N1_s, N2_s);
    u64 n_out_s = mode_size(out_mode, M_s, N1_s, N2_s);
    u64 n_in_sp1 = mode_size(in_mode, M_sp1, N1_sp1, N2_sp1);
    u64 n_out_sp1 = mode_size(out_mode, M_sp1, N1_sp1, N2_sp1);

    memset(bufA, 0, (size_t)n_in_sp1 * sizeof(u64));
    {
        WorkJob w; memset(&w, 0, sizeof(w));
        w.op = 0; w.in_mode = in_mode; w.rtl = rtl; w.s = s;
        w.M_s = M_s; w.M_sp1 = M_sp1; w.in_v = in_v; w.out_v = bufA;
        run_parallel(nthreads, n_in_s, &w, NULL, NULL);
    }

    u64 *cur = bufA, *nxt = bufB;
    int cm = in_mode;
    for (int step = 0; step < s; ++step) {
        int j = rtl ? (s - 1 - step) : step;
        int is_s = has_start && (rtl ? (j == s - 1) : (j == 0));
        int is_e = has_end   && (rtl ? (j == 0)     : (j == s - 1));
        int nm = cm;
        int ckind = 0;
        if (is_s && is_e) { nm = 0; ckind = 3; }
        else if (is_s)    { nm = 1; ckind = 1; }
        else if (is_e)    { nm = 2; ckind = 2; }

        u64 nc = mode_size(cm, M_sp1, N1_sp1, N2_sp1);
        u64 nn = mode_size(nm, M_sp1, N1_sp1, N2_sp1);
        memset(nxt, 0, (size_t)nn * sizeof(u64));

        WorkJob w; memset(&w, 0, sizeof(w));
        w.op = rtl ? 2 : 3;
        w.in_mode = cm; w.out_mode = nm; w.dir = dir; w.cell_kind = ckind;
        w.j = j; w.s = s; w.M_sp1 = M_sp1;
        w.P = P; w.Q = Q; w.P2 = P2; w.Q2 = Q2;
        w.allow_loop_bug = allow_loop_bug;
        w.in_v = cur; w.out_v = nxt;
        int step_ovf = 0;
        run_parallel(nthreads, nc, &w, NULL, &step_ovf);
        if (step_ovf) {
            if (ovf) *ovf = 1;
            fprintf(stderr, "FATAL: uint64 atomic transfer overflow at s=%d col j=%d\n", s, j);
            exit(3);
        }

        cm = nm;
        u64 *tmp = cur; cur = nxt; nxt = tmp;
    }

    memset(out_v, 0, (size_t)n_out_s * sizeof(u64));
    {
        WorkJob w; memset(&w, 0, sizeof(w));
        w.op = 1; w.out_mode = out_mode; w.rtl = rtl; w.s = s;
        w.M_s = M_s; w.M_sp1 = M_sp1; w.in_v = cur; w.out_v = out_v;
        run_parallel(nthreads, n_out_sp1, &w, NULL, NULL);
    }
}

static u64 compute_Bs_cpu(int nthreads, int rtl, int dir, int s, u64 P, u64 Q,
                          int max_iter, int dry_steps, u64 *L_cert_out, int allow_loop_bug) {
    u64 P2 = P * P, Q2 = Q * Q;
    u64 M_s = g_dp.c0[s][0], N1_s = g_dp.c1[s][0][0], N2_s = g_dp.c2_pre[s][0];
    u64 M_sp1 = g_dp.c0[s + 1][0], N1_sp1 = g_dp.c1[s + 1][0][0], N2_sp1 = g_dp.c2_pre[s + 1][0];
    u64 max_sp1 = (N1_sp1 > M_sp1 + N2_sp1) ? N1_sp1 : (M_sp1 + N2_sp1);
    u64 max_s   = (N1_s   > M_s   + N2_s)   ? N1_s   : (M_s   + N2_s);

    u64 *bufA = (u64 *)calloc((size_t)max_sp1, sizeof(u64));
    u64 *bufB = (u64 *)calloc((size_t)max_sp1, sizeof(u64));
    u64 *acc  = (u64 *)calloc((size_t)max_s,   sizeof(u64));
    u64 *cur  = (u64 *)calloc((size_t)max_s,   sizeof(u64));
    u64 *nxt  = (u64 *)calloc((size_t)max_s,   sizeof(u64));
    u64 *v0   = (u64 *)calloc((size_t)M_s,     sizeof(u64));
    if (!bufA || !bufB || !acc || !cur || !nxt || !v0) {
        fprintf(stderr, "OOM allocating span s=%d buffers (max_sp1=%llu, max_s=%llu)\n",
                s, (unsigned long long)max_sp1, (unsigned long long)max_s);
        exit(1);
    }

    int ovf = 0;
    u64 max_L_cert = 0;
    int eff_iter = (dry_steps > 0) ? dry_steps : max_iter;

    /* Stage 1: Bottom cap v0 */
    v0[0] = SCALE;
    cur[0] = SCALE;
    int cert1 = (dir < 0 || dry_steps > 0);
    for (int it = 0; it < eff_iter; ++it) {
        if (dir > 0 && dry_steps == 0) {
            u64 mx_cur = vec_max(nthreads, cur, M_s);
            if (mx_cur == 0ULL) { cert1 = 1; break; }
            if (it >= 2 * s + 12 && (it == max_iter - 1 || mx_cur < (1ULL << 24))) {
                int sh = 0;
                while (sh < 24 && (mx_cur << (sh + 1)) < (1ULL << 50)) sh++;
                if (sh > 0) vec_shl(nthreads, cur, sh, M_s, &ovf);
                row_step_cpu(nthreads, rtl, 0, 0, dir, cur, nxt, bufA, bufB, s, P, Q, P2, Q2, 0, 0, allow_loop_bug, &ovf);
                nxt[0] = 0ULL;
                u64 Lnum = vec_max_ratio(nthreads, nxt, cur, M_s);
                if (Lnum < L_DEN - 10000ULL) {
                    if (Lnum > max_L_cert) max_L_cert = Lnum;
                    vec_axpy(nthreads, v0, cur, Lnum, (L_DEN - Lnum) << sh, dir, M_s, &ovf);
                    cert1 = 1;
                    break;
                }
                fprintf(stderr, "Stage 1 tail failed at s=%d: Lnum=%llu\n", s, (unsigned long long)Lnum);
                exit(2);
            }
        }
        row_step_cpu(nthreads, rtl, 0, 0, dir, cur, nxt, bufA, bufB, s, P, Q, P2, Q2, 0, 0, allow_loop_bug, &ovf);
        nxt[0] = 0ULL;
        u64 mx = vec_max(nthreads, nxt, M_s);
        if (mx == 0ULL) { cert1 = 1; break; }
        vec_axpy(nthreads, v0, nxt, 1ULL, 1ULL, dir, M_s, &ovf);
        if (dir < 0 && dry_steps == 0 && mx < 8ULL) break;
        u64 *tmp = cur; cur = nxt; nxt = tmp;
    }
    if (!cert1) { fprintf(stderr, "Stage 1 tail not certified at s=%d\n", s); exit(2); }

    /* Stage 2: Start row + intermediate rows -> end row + same-row w0 */
    u64 sz02 = M_s + N2_s;
    row_step_cpu(nthreads, rtl, 0, 1, dir, v0, cur, bufA, bufB, s, P, Q, P2, Q2, 1, 0, allow_loop_bug, &ovf);
    memcpy(acc, cur, (size_t)N1_s * sizeof(u64));
    int cert2 = (dir < 0 || dry_steps > 0);
    for (int it = 0; it < eff_iter; ++it) {
        if (dir > 0 && dry_steps == 0) {
            u64 mx_cur = vec_max(nthreads, cur, N1_s);
            if (mx_cur == 0ULL) { cert2 = 1; break; }
            if (it >= 2 * s + 12 && (it == max_iter - 1 || mx_cur < (1ULL << 24))) {
                int sh = 0;
                while (sh < 24 && (mx_cur << (sh + 1)) < (1ULL << 50)) sh++;
                if (sh > 0) vec_shl(nthreads, cur, sh, N1_s, &ovf);
                row_step_cpu(nthreads, rtl, 1, 1, dir, cur, nxt, bufA, bufB, s, P, Q, P2, Q2, 0, 0, allow_loop_bug, &ovf);
                u64 Lnum = vec_max_ratio(nthreads, nxt, cur, N1_s);
                if (Lnum < L_DEN - 10000ULL) {
                    if (Lnum > max_L_cert) max_L_cert = Lnum;
                    vec_axpy(nthreads, acc, cur, Lnum, (L_DEN - Lnum) << sh, dir, N1_s, &ovf);
                    cert2 = 1;
                    break;
                }
                fprintf(stderr, "Stage 2 tail failed at s=%d: Lnum=%llu\n", s, (unsigned long long)Lnum);
                exit(2);
            }
        }
        row_step_cpu(nthreads, rtl, 1, 1, dir, cur, nxt, bufA, bufB, s, P, Q, P2, Q2, 0, 0, allow_loop_bug, &ovf);
        u64 mx = vec_max(nthreads, nxt, N1_s);
        if (mx == 0ULL) { cert2 = 1; break; }
        vec_axpy(nthreads, acc, nxt, 1ULL, 1ULL, dir, N1_s, &ovf);
        if (dir < 0 && dry_steps == 0 && mx < 8ULL) break;
        u64 *tmp = cur; cur = nxt; nxt = tmp;
    }
    if (!cert2) { fprintf(stderr, "Stage 2 tail not certified at s=%d\n", s); exit(2); }

    row_step_cpu(nthreads, rtl, 1, 2, dir, acc, cur, bufA, bufB, s, P, Q, P2, Q2, 0, 1, allow_loop_bug, &ovf);
    if (s == 1) {
        row_step_cpu(nthreads, rtl, 0, 0, dir, v0, nxt, bufA, bufB, s, P, Q, P2, Q2, 1, 1, allow_loop_bug, &ovf);
        if (sz02 > M_s) memset(nxt + M_s, 0, (size_t)(sz02 - M_s) * sizeof(u64));
    } else {
        row_step_cpu(nthreads, rtl, 0, 2, dir, v0, nxt, bufA, bufB, s, P, Q, P2, Q2, 1, 1, allow_loop_bug, &ovf);
    }
    vec_axpy(nthreads, nxt, cur, 2ULL, 1ULL, dir, sz02, &ovf);
    { u64 *tmp = cur; cur = nxt; nxt = tmp; }

    /* Stage 3: Top cap propagation to empty state */
    u128 ans = (u128)cur[0];
    cur[0] = 0ULL;
    int cert3 = (dir < 0 || dry_steps > 0);
    for (int it = 0; it < eff_iter; ++it) {
        if (dir > 0 && dry_steps == 0) {
            u64 mx_cur = vec_max(nthreads, cur, sz02);
            if (mx_cur == 0ULL) { cert3 = 1; break; }
            if (it >= 2 * s + 12 && (it == max_iter - 1 || mx_cur < (1ULL << 24))) {
                int sh = 0;
                while (sh < 24 && (mx_cur << (sh + 1)) < (1ULL << 50)) sh++;
                if (sh > 0) vec_shl(nthreads, cur, sh, sz02, &ovf);
                row_step_cpu(nthreads, rtl, 2, 2, dir, cur, nxt, bufA, bufB, s, P, Q, P2, Q2, 0, 0, allow_loop_bug, &ovf);
                u64 e0 = nxt[0];
                nxt[0] = 0ULL;
                u64 Lnum = vec_max_ratio(nthreads, nxt, cur, sz02);
                if (Lnum < L_DEN - 10000ULL) {
                    if (Lnum > max_L_cert) max_L_cert = Lnum;
                    u128 denom_sh = ((u128)(L_DEN - Lnum)) << sh;
                    u128 tail_e0 = ((u128)e0 * (u128)L_DEN + denom_sh - 1) / denom_sh;
                    ans += tail_e0;
                    cert3 = 1;
                    break;
                }
                fprintf(stderr, "Stage 3 tail failed at s=%d: Lnum=%llu\n", s, (unsigned long long)Lnum);
                exit(2);
            }
        }
        row_step_cpu(nthreads, rtl, 2, 2, dir, cur, nxt, bufA, bufB, s, P, Q, P2, Q2, 0, 0, allow_loop_bug, &ovf);
        u64 e0 = nxt[0];
        u64 mx = vec_max(nthreads, nxt, sz02);
        ans += (u128)e0;
        nxt[0] = 0ULL;
        if (mx == 0ULL) { cert3 = 1; break; }
        if (dir < 0 && dry_steps == 0 && mx < 8ULL) break;
        u64 *tmp = cur; cur = nxt; nxt = tmp;
    }
    if (!cert3) { fprintf(stderr, "Stage 3 tail not certified at s=%d\n", s); exit(2); }
    if (ovf != 0) { fprintf(stderr, "uint64 overflow at s=%d\n", s); exit(3); }

    u128 final_q = (dir < 0)
                 ? ((ans * (u128)P) / (u128)Q)
                 : ((ans * (u128)P + (u128)(Q - 1ULL)) / (u128)Q);
    if (final_q > (u128)UINT64_MAX) { fprintf(stderr, "final_val uint64 overflow at s=%d\n", s); exit(3); }
    u64 final_val = (u64)final_q;

    free(bufA); free(bufB); free(acc); free(cur); free(nxt); free(v0);
    if (L_cert_out) *L_cert_out = max_L_cert;
    return final_val;
}

int main(int argc, char **argv) {
    if (argc < 5) {
        fprintf(stderr,
                "Usage: %s <s_min> <s_max> <P> <Q> [max_iter=900] [nthreads=8] "
                "[--dir rl|lr] [--dry-steps K] [--nc]\n",
                argv[0]);
        return 1;
    }
    int s_min = atoi(argv[1]);
    int s_max = atoi(argv[2]);
    u64 P = strtoull(argv[3], NULL, 10);
    u64 Q = strtoull(argv[4], NULL, 10);
    int max_iter = 900;
    int nthreads = 8;
    int rtl = 1;
    int dry_steps = 0;
    int run_nc = 0;

    int pos = 0;
    for (int i = 5; i < argc; ++i) {
        if (strcmp(argv[i], "--dir") == 0 && i + 1 < argc) {
            ++i;
            if (strcmp(argv[i], "lr") == 0) rtl = 0;
            else if (strcmp(argv[i], "rl") == 0) rtl = 1;
            else { fprintf(stderr, "Invalid --dir value: %s\n", argv[i]); return 1; }
        } else if (strcmp(argv[i], "--dry-steps") == 0 && i + 1 < argc) {
            dry_steps = atoi(argv[++i]);
        } else if (strcmp(argv[i], "--nc") == 0) {
            run_nc = 1;
        } else {
            if (pos == 0) max_iter = atoi(argv[i]);
            else if (pos == 1) nthreads = atoi(argv[i]);
            pos++;
        }
    }
    if (nthreads < 1) nthreads = 1;
    if (nthreads > MAX_THREADS) nthreads = MAX_THREADS;
    if (s_min < 1 || s_max > 20 || s_min > s_max) {
        fprintf(stderr, "Span range must satisfy 1 <= s_min <= s_max <= 20\n");
        return 1;
    }
    if (P == 0ULL || Q == 0ULL || P >= Q || Q > 3000000000ULL) {
        fprintf(stderr, "Rational weight x=P/Q must satisfy 0 < P < Q <= 3e9 (prevents Q^2 overflow)\n");
        return 1;
    }

    init_dp();
    printf("=== C11 CPU Zero-Float __int128 Transfer Matrix for C_38a (%s) ===\n",
           rtl ? "RTL" : "LTR");
    printf("  x = %llu / %llu | SCALE = 2^52 = %llu | threads=%d | max_iter=%d%s\n",
           (unsigned long long)P, (unsigned long long)Q, (unsigned long long)SCALE,
           nthreads, max_iter, dry_steps > 0 ? " (dry-step mode)" : "");
    fflush(stdout);

    u64 B_lo[25], B_hi[25], I_lo[25], I_hi[25];
    memset(B_lo, 0, sizeof(B_lo)); memset(B_hi, 0, sizeof(B_hi));
    memset(I_lo, 0, sizeof(I_lo)); memset(I_hi, 0, sizeof(I_hi));
    u128 sumI_lo = 0, sumI_hi = 0;

    for (int s = s_min; s <= s_max; ++s) {
        double ts = wall_sec();
        u64 L_cert = 0;
        u64 blo = compute_Bs_cpu(nthreads, rtl, -1, s, P, Q, max_iter, dry_steps, NULL, 0);
        if (dry_steps > 0) {
            u64 M_s = g_dp.c0[s][0], N1_s = g_dp.c1[s][0][0], N2_s = g_dp.c2_pre[s][0];
            u64 M_p = g_dp.c0[s + 1][0], N1_p = g_dp.c1[s + 1][0][0], N2_p = g_dp.c2_pre[s + 1][0];
            u64 max_p = (N1_p > M_p + N2_p) ? N1_p : (M_p + N2_p);
            printf("s=%2d: DRY-STEP(%d) PASS [DRY-RUN: upper-tail skipped; NOT a full span-s enclosure] | M_s=%llu N1_s=%llu M+N2_s=%llu max_sp1=%llu | B_partial=%llu | ovf=0 (%.2fs)\n",
                   s, dry_steps, (unsigned long long)M_s, (unsigned long long)N1_s,
                   (unsigned long long)(M_s + N2_s), (unsigned long long)max_p,
                   (unsigned long long)blo, wall_sec() - ts);
            fflush(stdout);
            continue;
        }
        u64 bhi = compute_Bs_cpu(nthreads, rtl, +1, s, P, Q, max_iter, 0, &L_cert, 0);
        if (blo > bhi) { fprintf(stderr, "Interval inversion at s=%d\n", s); return 4; }
        B_lo[s] = blo; B_hi[s] = bhi;
        if (s_min == 1) {
            u128 sub_hi = 0, sub_lo = 0;
            for (int r = 1; r < s; ++r) {
                sub_hi += ((u128)I_hi[r] * (u128)B_hi[s - r] + (u128)(SCALE - 1ULL)) / (u128)SCALE;
                sub_lo += ((u128)I_lo[r] * (u128)B_lo[s - r]) / (u128)SCALE;
            }
            if ((u128)blo <= sub_hi) { fprintf(stderr, "Non-positive I_lo at s=%d\n", s); return 5; }
            I_lo[s] = (u64)((u128)blo - sub_hi);
            I_hi[s] = (u64)((u128)bhi - sub_lo);
            sumI_lo += (u128)I_lo[s];
            sumI_hi += (u128)I_hi[s];
        }
        if (s_min == 1) {
            printf("s=%2d: B_int=[%llu, %llu] (diff=%llu) | I_int=[%llu, %llu] | sumI_lo=%llu/%llu | L_cert=%llu/%llu (%.2fs)\n",
                   s, (unsigned long long)blo, (unsigned long long)bhi, (unsigned long long)(bhi - blo),
                   (unsigned long long)I_lo[s], (unsigned long long)I_hi[s],
                   (unsigned long long)sumI_lo, (unsigned long long)SCALE,
                   (unsigned long long)L_cert, (unsigned long long)L_DEN, wall_sec() - ts);
        } else {
            printf("s=%2d: B_int=[%llu, %llu] (diff=%llu) | L_cert=%llu/%llu (%.2fs) [renewal skipped: s_min=%d != 1]\n",
                   s, (unsigned long long)blo, (unsigned long long)bhi, (unsigned long long)(bhi - blo),
                   (unsigned long long)L_cert, (unsigned long long)L_DEN, wall_sec() - ts, s_min);
        }
        fflush(stdout);
    }

    if (dry_steps == 0 && s_min == 1) {
        printf("\n=== ZERO-FLOAT __int128 SUMMARY (s=1..%d, x=%llu/%llu) ===\n",
               s_max, (unsigned long long)P, (unsigned long long)Q);
        printf("  sumI_lo = %llu / %llu (%.15f) -> %s\n",
               (unsigned long long)sumI_lo, (unsigned long long)SCALE,
               (double)sumI_lo / (double)SCALE,
               (sumI_lo > (u128)SCALE) ? "STRICTLY > 1 (CERTIFIED)" : "BELOW 1");
    }

    if (run_nc && dry_steps == 0 && s_min == 1 && s_max >= 3) {
        printf("\n=== Perturbation Rejection Checks ===\n");
        {
            u64 b1[10], i1[10];
            memset(b1, 0, sizeof(b1)); memset(i1, 0, sizeof(i1));
            u128 s1 = 0;
            for (int s = 1; s <= 6; ++s) {
                b1[s] = compute_Bs_cpu(nthreads, rtl, -1, s, 1000, 2650, 300, 0, NULL, 0);
                u128 sub = 0;
                for (int r = 1; r < s; ++r) sub += ((u128)i1[r] * b1[s - r]) / SCALE;
                i1[s] = (u64)((u128)b1[s] - sub);
                s1 += i1[s];
            }
            printf("  [NC1: Over-claimed mu=2.65 (s=1..6)] sumI=%llu < SCALE=%llu -> %s\n",
                   (unsigned long long)s1, (unsigned long long)SCALE,
                   (s1 < SCALE) ? "REJECTED (PASS)" : "FAIL");
            if (s1 >= SCALE) return 10;
        }
        {
            u128 dropped = sumI_lo - (u128)I_lo[s_max];
            printf("  [NC2: Drop top span s=%d] sumI_lo=%llu (margin lost=%llu) -> %s\n",
                   s_max, (unsigned long long)dropped, (unsigned long long)I_lo[s_max],
                   (dropped < sumI_lo) ? "STRICTLY DEGRADED (PASS)" : "FAIL");
            if (dropped >= sumI_lo) return 11;
        }
        {
            u64 b_tamper = B_hi[2] + (SCALE / 20ULL);
            u128 sub_hi_3 = ((u128)I_hi[1] * b_tamper + SCALE - 1) / SCALE
                          + ((u128)I_hi[2] * B_hi[1] + SCALE - 1) / SCALE;
            int rejected = ((u128)B_lo[3] <= sub_hi_3);
            printf("  [NC3: Perturb B_2_hi +5%%] B_lo[3] <= sub_hi[3] -> %s\n",
                   rejected ? "REJECTED (PASS)" : "FAIL");
            if (!rejected) return 12;
        }
        {
            u64 b3_bug = compute_Bs_cpu(nthreads, rtl, -1, 3, P, Q, 300, 0, NULL, 1);
            int caught = (b3_bug > B_hi[3]);
            printf("  [NC4: Disable loop-forbid on s=3] B_3_bug=%llu > B_3_cert_hi=%llu -> %s\n",
                   (unsigned long long)b3_bug, (unsigned long long)B_hi[3],
                   caught ? "CAUGHT OVERCOUNT (PASS)" : "FAIL");
            if (!caught) return 13;
        }
        {
            u64 huge_q[2] = { 1ULL << 63, 1ULL << 62 };
            u64 finite_p[2] = { 1ULL, 3ULL };
            u64 r_fin = vec_max_ratio(1, huge_q, finite_p, 2);
            int ok_fin = (r_fin == L_DEN + 1ULL);
            printf("  [NC5a: 128-bit finite-ratio saturation (qi=2^63, pi=1; qi=2^62, pi=3)] Lnum=%llu == %llu -> %s\n",
                   (unsigned long long)r_fin, (unsigned long long)(L_DEN + 1ULL),
                   ok_fin ? "SATURATED (PASS)" : "FAIL");
            if (!ok_fin) return 14;
        }
        {
            u64 pos_q[1] = { 1ULL };
            u64 zero_p[1] = { 0ULL };
            u64 r_zero = vec_max_ratio(1, pos_q, zero_p, 1);
            int ok_zero = (r_zero == L_DEN + 1ULL);
            printf("  [NC5b: Zero-denominator saturation (qi=1, pi=0)] Lnum=%llu == %llu -> %s\n",
                   (unsigned long long)r_zero, (unsigned long long)(L_DEN + 1ULL),
                   ok_zero ? "SATURATED (PASS)" : "FAIL");
            if (!ok_zero) return 15;
        }
        printf("6/6 PERTURBATION CHECKS PASSED\n");
    }
    return 0;
}
