/* Zero-libm IEEE-754 binary64 directed-rounding interval certifier for W14-B6:
 * Catenoid / Ellis wormhole kink stability, geometric potential drop, and
 * Birman-Schwinger kernel monotonicity.
 *
 * Strictly zero external math library calls (no -lm, no libm math functions,
 * no FMA, no x87). Uses x86_64 SSE2 MXCSR upward rounding (RC = +inf) with
 * negated-operand downward bounds and exact %a hexadecimal binary64 output.
 */
#if !defined(__x86_64__) && !defined(_M_X64)
#error "x86_64 SSE2 MXCSR directed rounding is required"
#endif

#include <float.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* --------------------------------------------------------------------------
 * 1. x86_64 SSE2 MXCSR directed rounding (+inf) without libm
 * -------------------------------------------------------------------------- */
static uint32_t get_mxcsr(void) {
    uint32_t csr = 0;
    __asm__ __volatile__("stmxcsr %0" : "=m"(csr));
    return csr;
}

static void set_mxcsr(uint32_t csr) {
    __asm__ __volatile__("ldmxcsr %0" : : "m"(csr));
}

/* Force compiler not to constant-fold across rounding mode boundaries */
static volatile double g_sink_barrier = 0.0;
static double up_add(double a, double b) {
    volatile double va = a;
    volatile double vb = b;
    return va + vb;
}
static double up_sub(double a, double b) {
    volatile double va = a;
    volatile double vb = b;
    return va - vb;
}
static double up_mul(double a, double b) {
    volatile double va = a;
    volatile double vb = b;
    return va * vb;
}
static double up_div(double a, double b) {
    volatile double va = a;
    volatile double vb = b;
    return va / vb;
}

static uint32_t enter_upward_rounding(void) {
    uint32_t old_csr = get_mxcsr();
    /* Bits 14:13 = 10b (round toward +infinity), mask RC = 0x6000 */
    uint32_t new_csr = (old_csr & ~0x6000u) | 0x4000u;
    set_mxcsr(new_csr);
    if ((get_mxcsr() & 0x6000u) != 0x4000u) {
        fprintf(stderr, "FATAL: MXCSR upward rounding mode readback failed\n");
        exit(2);
    }
    /* Runtime rounding-mode verification: under RC=+inf, 1 + 2^-54 > 1 and
     * -((-1) + (-2^-54)) == 1, while under round-to-nearest 1 + 2^-54 == 1. */
    double r_up = up_add(1.0, 0x1.0p-54);
    double r_dn = -up_add(-1.0, -0x1.0p-54);
    if (!(r_up > 1.0 && r_dn == 1.0)) {
        fprintf(stderr, "FATAL: runtime upward-rounding probe failed\n");
        exit(2);
    }
    return old_csr;
}

static void restore_rounding(uint32_t old_csr) {
    set_mxcsr(old_csr);
}

/* --------------------------------------------------------------------------
 * 2. Interval arithmetic [lo, hi] stored as ordinary endpoints (lo, hi),
 *    using upward-rounded addition/subtraction via -((-a) +_up (-b)) and
 *    min/max endpoint case splits for products and quotients.
 * -------------------------------------------------------------------------- */
typedef struct {
    double lo;
    double hi;
} iv_t;

static iv_t iv_point(double x) {
    iv_t r;
    r.lo = x;
    r.hi = x;
    return r;
}

static iv_t iv_make(double lo, double hi) {
    iv_t r;
    r.lo = lo;
    r.hi = hi;
    return r;
}

static iv_t iv_neg(iv_t a) {
    return iv_make(-a.hi, -a.lo);
}

static iv_t iv_add(iv_t a, iv_t b) {
    double lo = -up_add(-a.lo, -b.lo);
    double hi = up_add(a.hi, b.hi);
    return iv_make(lo, hi);
}

static iv_t iv_sub(iv_t a, iv_t b) {
    double lo = -up_add(-a.lo, b.hi);
    double hi = up_sub(a.hi, b.lo);
    return iv_make(lo, hi);
}

static double dmin4(double a, double b, double c, double d) {
    double m1 = a < b ? a : b;
    double m2 = c < d ? c : d;
    return m1 < m2 ? m1 : m2;
}

static double dmax4(double a, double b, double c, double d) {
    double m1 = a > b ? a : b;
    double m2 = c > d ? c : d;
    return m1 > m2 ? m1 : m2;
}

static iv_t iv_mul(iv_t a, iv_t b) {
    /* Downward product p_down(x, y) = -up_mul(-x, y) */
    double l1 = -up_mul(-a.lo, b.lo);
    double l2 = -up_mul(-a.lo, b.hi);
    double l3 = -up_mul(-a.hi, b.lo);
    double l4 = -up_mul(-a.hi, b.hi);
    double u1 = up_mul(a.lo, b.lo);
    double u2 = up_mul(a.lo, b.hi);
    double u3 = up_mul(a.hi, b.lo);
    double u4 = up_mul(a.hi, b.hi);
    return iv_make(dmin4(l1, l2, l3, l4), dmax4(u1, u2, u3, u4));
}

static iv_t iv_sq(iv_t a) {
    if (a.lo >= 0.0) {
        return iv_make(-up_mul(-a.lo, a.lo), up_mul(a.hi, a.hi));
    }
    if (a.hi <= 0.0) {
        return iv_make(-up_mul(-a.hi, a.hi), up_mul(a.lo, a.lo));
    }
    double u1 = up_mul(a.lo, a.lo);
    double u2 = up_mul(a.hi, a.hi);
    return iv_make(0.0, u1 > u2 ? u1 : u2);
}

static iv_t iv_div(iv_t a, iv_t b) {
    if (b.lo <= 0.0 && b.hi >= 0.0) {
        fprintf(stderr, "FATAL: interval division straddles zero [%a, %a]\n", b.lo, b.hi);
        exit(2);
    }
    if (b.lo > 0.0) {
        double l1 = -up_div(-a.lo, b.lo);
        double l2 = -up_div(-a.lo, b.hi);
        double l3 = -up_div(-a.hi, b.lo);
        double l4 = -up_div(-a.hi, b.hi);
        double u1 = up_div(a.lo, b.lo);
        double u2 = up_div(a.lo, b.hi);
        double u3 = up_div(a.hi, b.lo);
        double u4 = up_div(a.hi, b.hi);
        return iv_make(dmin4(l1, l2, l3, l4), dmax4(u1, u2, u3, u4));
    }
    return iv_div(iv_neg(a), iv_neg(b));
}

/* Zero-libm interval square root via monotone binary search + directed square check */
static double sqrt_down(double x) {
    if (x <= 0.0) return 0.0;
    double lo = 0.0;
    double hi = x < 1.0 ? 1.0 : x;
    for (int it = 0; it < 64; it++) {
        double mid = 0.5 * (lo + hi);
        if (mid == lo || mid == hi) break;
        double sq_hi = up_mul(mid, mid);
        if (sq_hi <= x) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    return lo;
}

static double sqrt_up(double x) {
    if (x <= 0.0) return 0.0;
    double lo = 0.0;
    double hi = x < 1.0 ? 1.0 : up_add(x, 1.0);
    for (int it = 0; it < 64; it++) {
        double mid = 0.5 * (lo + hi);
        if (mid == lo || mid == hi) break;
        double sq_lo = -up_mul(-mid, mid);
        if (sq_lo >= x) {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    return hi;
}

static iv_t iv_sqrt(iv_t a) {
    if (a.lo < 0.0) {
        fprintf(stderr, "FATAL: iv_sqrt negative lower bound %a\n", a.lo);
        exit(2);
    }
    return iv_make(sqrt_down(a.lo), sqrt_up(a.hi));
}

/* Zero-libm interval exponential exp(x):
 * ln(2) enclosed in [0x1.62e42fefa39efp-1, 0x1.62e42fefa39f0p-1].
 */
static iv_t iv_ln2(void) {
    return iv_make(0x1.62e42fefa39efp-1, 0x1.62e42fefa39f0p-1);
}

static iv_t iv_exp_point(double x) {
    if (x == 0.0) return iv_point(1.0);
    if (!(x >= -340.0 && x <= 340.0)) {
        fprintf(stderr, "FATAL: exp argument out of certified range %a\n", x);
        exit(2);
    }
    double approx = x / 0.6931471805599453;
    int k = (int)(approx >= 0.0 ? approx + 0.5 : approx - 0.5);
    iv_t ln2 = iv_ln2();
    iv_t r = iv_sub(iv_point(x), iv_mul(iv_point((double)k), ln2));
    double abs_r = (-r.lo > r.hi) ? -r.lo : r.hi;
    if (abs_r > 0.5) {
        fprintf(stderr, "FATAL: reduced exp argument |r|=%a > 0.5\n", abs_r);
        exit(2);
    }
    /* For |r| <= 0.5, exp(|r|) < 2, so Lagrange remainder at degree 18 satisfies
     * |r|^19 * exp(|r|) / 19! <= (0.5)^19 * 2 / 19! < 3.2e-23 < 1e-18. */
    iv_t sum = iv_point(1.0);
    iv_t term = iv_point(1.0);
    for (int n = 1; n <= 18; n++) {
        term = iv_div(iv_mul(term, r), iv_point((double)n));
        sum = iv_add(sum, term);
    }
    sum = iv_add(sum, iv_make(-1.0e-18, 1.0e-18));
    double scale = 1.0;
    if (k > 0) {
        for (int i = 0; i < k; i++) scale *= 2.0;
    } else if (k < 0) {
        for (int i = 0; i < -k; i++) scale *= 0.5;
    }
    return iv_mul(sum, iv_point(scale));
}

static iv_t iv_exp(iv_t a) {
    iv_t el = iv_exp_point(a.lo);
    iv_t eh = iv_exp_point(a.hi);
    return iv_make(el.lo, eh.hi);
}

/* --------------------------------------------------------------------------
 * 3. Certified Formulas matching Lean/Paper
 * -------------------------------------------------------------------------- */
static iv_t iv_geom(iv_t k, iv_t s, iv_t t) {
    iv_t st = iv_add(s, t);
    iv_t term1 = iv_div(k, st);
    iv_t num2 = iv_sub(iv_mul(iv_point(2.0), s), t);
    iv_t den2 = iv_mul(iv_point(4.0), iv_sq(st));
    iv_t term2 = iv_div(num2, den2);
    return iv_add(term1, term2);
}

static iv_t iv_geom_lower_cap(iv_t S, iv_t t) {
    return iv_div(iv_point(3.0), iv_mul(iv_point(4.0), iv_add(S, t)));
}

static iv_t iv_kernel_val(iv_t weight_prod, iv_t dist, iv_t q) {
    iv_t sq = iv_sqrt(weight_prod);
    iv_t ex = iv_exp(iv_mul(iv_neg(q), dist));
    return iv_div(iv_mul(sq, ex), iv_mul(iv_point(2.0), q));
}

static iv_t iv_dCm_ds_num(iv_t m2, iv_t s, iv_t t) {
    iv_t c1 = iv_sub(iv_point(2.0), iv_mul(iv_point(2.0), m2));
    iv_t c2 = iv_add(iv_point(1.0), iv_mul(iv_point(2.0), m2));
    return iv_sub(iv_mul(c1, t), iv_mul(c2, s));
}

static iv_t iv_bprime_minus_invR2(iv_t R, iv_t r) {
    /* Exact algebraic identity: b'(r) - 1/R^2 = -r^2*(3*R^2 + r^2) / (R^2*(R^2 + r^2)^2) */
    iv_t R2 = iv_sq(R);
    iv_t r2 = iv_sq(r);
    iv_t a2 = iv_add(R2, r2);
    iv_t num = iv_mul(r2, iv_add(iv_mul(iv_point(3.0), R2), r2));
    iv_t den = iv_mul(R2, iv_sq(a2));
    return iv_neg(iv_div(num, den));
}

/* --------------------------------------------------------------------------
 * 4. Exact 128-bit Rational Verification for geom_drop on grid
 * -------------------------------------------------------------------------- */
static int check_exact_geom_drop_int(int64_t k, int64_t s, int64_t S, int64_t t) {
    __int128 num_cap = ((__int128)(4 * k - 1) * S) + ((__int128)(4 * k - 4) * t);
    __int128 diff_S_s = S - s;
    __int128 poly = (__int128)(4 * k + 2) * S * s
                  + (__int128)(4 * k - 1) * S * t
                  + (__int128)(4 * k - 1) * s * t
                  + (__int128)(4 * k - 4) * t * t;
    return (num_cap >= 0) && (diff_S_s > 0) && (poly > 0);
}

/* --------------------------------------------------------------------------
 * 5. Certified Checks & Paired Control / Sabotage Harness
 * -------------------------------------------------------------------------- */
static int run_geom_drop_cert(int k_min, int k_max, int swap_s_S) {
    int count = 0;
    const double s_grid[] = {0.0625, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0};
    const double t_grid[] = {0.0, 0.125, 0.5, 1.0, 4.0, 16.0};
    const int ns = (int)(sizeof(s_grid) / sizeof(s_grid[0]));
    const int nt = (int)(sizeof(t_grid) / sizeof(t_grid[0]));

    for (int m = k_min; m <= k_max; m++) {
        int64_t k = (int64_t)m * (int64_t)m;
        iv_t k_iv = iv_point((double)k);
        for (int i = 0; i < ns - 1; i++) {
            double s_lo = s_grid[i];
            double s_hi = s_lo + 0.015625;
            double S_lo = s_grid[i + 1];
            double S_hi = S_lo + 0.015625;
            if (swap_s_S) {
                double tmp_lo = s_lo;
                double tmp_hi = s_hi;
                s_lo = S_lo;
                s_hi = S_hi;
                S_lo = tmp_lo;
                S_hi = tmp_hi;
            }
            iv_t s_iv = iv_make(s_lo, s_hi);
            iv_t S_iv = iv_make(S_lo, S_hi);
            for (int j = 0; j < nt; j++) {
                iv_t t_iv = iv_make(t_grid[j], t_grid[j] + 0.0625);
                iv_t cap = iv_geom_lower_cap(S_iv, t_iv);
                iv_t gS = iv_geom(k_iv, S_iv, t_iv);
                iv_t gs = iv_geom(k_iv, s_iv, t_iv);

                /* Unconditional exact 128-bit rational verification at grid corners */
                if (!check_exact_geom_drop_int(k, (int64_t)(s_hi * 64.0), (int64_t)(S_lo * 64.0), (int64_t)(t_grid[j] * 64.0))) {
                    return 0;
                }

                /* Factored difference over continuous boxes (s_iv, S_iv, t_iv) */
                iv_t S_minus_s = iv_sub(S_iv, s_iv);
                iv_t c4k2 = iv_add(iv_mul(iv_point(4.0), k_iv), iv_point(2.0));
                iv_t c4k1 = iv_sub(iv_mul(iv_point(4.0), k_iv), iv_point(1.0));
                iv_t c4k4 = iv_sub(iv_mul(iv_point(4.0), k_iv), iv_point(4.0));
                iv_t poly_iv = iv_add(
                    iv_add(iv_mul(iv_mul(c4k2, S_iv), s_iv), iv_mul(iv_mul(c4k1, S_iv), t_iv)),
                    iv_add(iv_mul(iv_mul(c4k1, s_iv), t_iv), iv_mul(c4k4, iv_sq(t_iv))));
                iv_t den_iv = iv_mul(iv_point(4.0), iv_mul(iv_sq(iv_add(S_iv, t_iv)), iv_sq(iv_add(s_iv, t_iv))));
                iv_t drop_diff_iv = iv_div(iv_mul(S_minus_s, poly_iv), den_iv);
                if (!(drop_diff_iv.lo > 0.0) || gS.lo <= 0.0 || gs.lo <= 0.0 || cap.lo <= 0.0) {
                    return 0;
                }

                /* Point-interval ordering and continuous lower-cap numerator */
                iv_t gS_pt = iv_geom(k_iv, iv_point(S_lo), iv_point(t_grid[j]));
                iv_t cap_pt = iv_geom_lower_cap(iv_point(S_lo), iv_point(t_grid[j]));
                iv_t gs_pt = iv_geom(k_iv, iv_point(s_hi), iv_point(t_grid[j]));
                if (!(gS_pt.lo >= cap_pt.hi) || !(gs_pt.lo > gS_pt.hi)) {
                    return 0;
                }
                iv_t num_cap_iv = iv_add(
                    iv_mul(iv_sub(iv_mul(iv_point(4.0), k_iv), iv_point(1.0)), S_iv),
                    iv_mul(iv_sub(iv_mul(iv_point(4.0), k_iv), iv_point(4.0)), t_iv));
                if (num_cap_iv.lo < 0.0) {
                    return 0;
                }
                iv_t dCm = iv_dCm_ds_num(k_iv, S_iv, t_iv);
                if (dCm.hi >= 0.0) {
                    return 0;
                }
                count++;
            }
        }
    }
    return count;
}

static int run_kernel_gain_cert(int mode) {
    /* mode 0: valid control (A < B, y <= x)
     * mode 1: sabotage holding weights fixed (A < B) and reversing distance only (x < y)
     * mode 2: sabotage equal weights and distances (A == B, x == y) */
    int count = 0;
    const double A_vals[] = {0.25, 1.0, 2.5, 4.0};
    const double q_vals[] = {0.5, 1.0, 2.0, 3.0};
    const double dist_vals[] = {0.0, 0.25, 1.0, 2.5};
    for (int ia = 0; ia < 4; ia++) {
        double A0 = A_vals[ia];
        double B0 = (mode == 2) ? A0 : (A0 + 0.25);
        iv_t A_iv = iv_make(A0, A0 + 0.0078125);
        iv_t B_iv = (mode == 2) ? A_iv : iv_make(B0, B0 + 0.0078125);
        for (int iq = 0; iq < 4; iq++) {
            iv_t q_iv = iv_make(q_vals[iq], q_vals[iq] + 0.015625);
            for (int id = 0; id < 4; id++) {
                double x0 = dist_vals[id] + 0.5;
                double y0 = dist_vals[id];
                if (mode == 1) {
                    double tmp = x0;
                    x0 = y0;
                    y0 = tmp;
                } else if (mode == 2) {
                    x0 = dist_vals[id];
                    y0 = dist_vals[id];
                }
                iv_t x_iv = iv_make(x0, x0 + 0.015625);
                iv_t y_iv = (mode == 2) ? x_iv : iv_make(y0, y0 + 0.015625);
                iv_t k_small = iv_kernel_val(A_iv, x_iv, q_iv);
                iv_t k_big = iv_kernel_val(B_iv, y_iv, q_iv);
                if (!(k_small.hi < k_big.lo)) {
                    return 0;
                }
                count++;
            }
        }
    }
    return count;
}

static int run_barta_pinning_cert(int violate_r0) {
    int count = 0;
    const double R_vals[] = {0.15, 0.25, 0.4, 0.7, 1.0, 1.5, 2.5};
    const double r_edges[] = {0.0, 0.0625, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0};
    for (int iR = 0; iR < 7; iR++) {
        iv_t R_iv = iv_make(R_vals[iR], R_vals[iR] + 0.0078125);
        int start_ir = violate_r0 ? 0 : 1;
        for (int ir = start_ir; ir < 8; ir++) {
            iv_t r_iv = iv_make(r_edges[ir], r_edges[ir + 1]);
            iv_t diff = iv_bprime_minus_invR2(R_iv, r_iv);
            if (!(diff.hi < 0.0)) {
                return 0;
            }
            count++;
        }
    }
    return count;
}

static int run_all_checks(int verbose) {
    int n_geom = run_geom_drop_cert(1, 5, 0);
    int n_kern = run_kernel_gain_cert(0);
    int n_barta = run_barta_pinning_cert(0);
    if (n_geom != 180 || n_kern != 64 || n_barta != 49) {
        return 0;
    }

    iv_t g1 = iv_geom(iv_point(1.0), iv_point(1.0), iv_point(0.5));
    /* True value of geom(1, 1, 0.5) is 5/6, which is not binary64 exact: width must be > 0 */
    if (!(g1.lo < g1.hi)) {
        fprintf(stderr, "FATAL: directed rounding produced singleton for non-representable 5/6\n");
        return 0;
    }

    if (verbose) {
        iv_t g2 = iv_geom(iv_point(1.0), iv_point(2.0), iv_point(0.5));
        iv_t k1 = iv_kernel_val(iv_point(1.0), iv_point(1.0), iv_point(1.0));
        iv_t k2 = iv_kernel_val(iv_point(1.25), iv_point(0.5), iv_point(1.0));
        iv_t bp = iv_bprime_minus_invR2(iv_point(1.0), iv_make(0.5, 1.0));
        printf("geom_drop_boxes=%d\n", n_geom);
        printf("kernel_gain_boxes=%d\n", n_kern);
        printf("barta_pinning_boxes=%d\n", n_barta);
        printf("sample_geom_k1_s1_t05=[%a, %a]\n", g1.lo, g1.hi);
        printf("sample_geom_k1_s2_t05=[%a, %a]\n", g2.lo, g2.hi);
        printf("sample_kernel_lo=[%a, %a]\n", k1.lo, k1.hi);
        printf("sample_kernel_hi=[%a, %a]\n", k2.lo, k2.hi);
        printf("sample_bprime_minus_invR2_R1_r05_10=[%a, %a]\n", bp.lo, bp.hi);
    }
    return 1;
}

static int run_sabotage_suite(void) {
    /* Paired control + sabotage tests: unsabotaged control MUST pass;
     * all 5 sabotaged mutants MUST fail (return 0). */
    int control_ok = run_all_checks(0);
    if (!control_ok) return 1;
    int sab1 = run_geom_drop_cert(0, 0, 0);      /* k=0 violates k >= 1 */
    int sab2 = run_geom_drop_cert(1, 2, 1);      /* swapped s > S violates s < S */
    int sab3 = run_kernel_gain_cert(1);          /* fixed weights A < B, reversed x < y */
    int sab4 = run_kernel_gain_cert(2);          /* equal weights and equal distance */
    int sab5 = run_barta_pinning_cert(1);        /* r=0 box hits equality b'(0) = 1/R^2 */

    if (sab1 != 0 || sab2 != 0 || sab3 != 0 || sab4 != 0 || sab5 != 0) return 1;
    printf("control_pass=1\n");
    printf("sabotage_1_k0_rejected=1\n");
    printf("sabotage_2_swap_sS_rejected=1\n");
    printf("sabotage_3_reverse_xy_fixed_weights_rejected=1\n");
    printf("sabotage_4_equal_kernel_rejected=1\n");
    printf("sabotage_5_r0_boundary_rejected=1\n");
    return 0;
}

int main(int argc, char **argv) {
    uint32_t old_csr = enter_upward_rounding();
    int rc = 0;
    if (argc > 1 && strcmp(argv[1], "--sabotage") == 0) {
        rc = run_sabotage_suite();
    } else if (argc > 1 && strcmp(argv[1], "--selftest") == 0) {
        int ok = run_all_checks(1);
        int sab = run_sabotage_suite();
        rc = (ok && sab == 0) ? 0 : 1;
    } else {
        int ok = run_all_checks(1);
        rc = ok ? 0 : 1;
    }
    restore_rounding(old_csr);
    (void)g_sink_barrier;
    return rc;
}
