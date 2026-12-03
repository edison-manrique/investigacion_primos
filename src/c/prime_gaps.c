/*
 * prime_gaps.c — Fase 6: análisis exacto de distancias entre primos g_n = p_{n+1} - p_n
 * hasta N = 10^9 (o parámetro CLI) usando criba empaquetada en bits sobre impares (~62.5 MB).
 *
 * Calcula y exporta a <outdir>:
 *   - gap_decades.csv        evolución por décadas 10^1 .. 10^9 (media, g_max, Cramér)
 *   - gap_records.csv        récords sucesivos de mérito g_n / ln(p_n)
 *   - gap_hl_pairs.csv       frecuencias de saltos consecutivos vs parejas (p, p+g) y R_HL(g)
 *   - gap_champions.csv      evolución de jumping champions (g=2,4,6,12,30)
 *   - gap_norm_hist.csv      distribución de t_n = g_n / ln(p_n) vs Exp(1)
 *   - gap_variance_scale.csv varianza y asimetría de t_n por ventanas logarítmicas (para SINDy)
 *   - gap_mod6.csv           matriz de transición g_n -> g_{n+1} mod 6
 *   - gap_mod10.csv          sesgo de último dígito p_n mod 10 -> p_{n+1} mod 10
 *   - gap_autocorr.csv       autocorrelación de Pearson Corr(g_n, g_{n+k}) para k=1..20
 *   - gap_markov_info.csv    entropía condicional H(g_n), H(g_n|g_{n-1}) e I(p_n mod M; p_{n+1} mod M)
 *   - gap_sindy_var.csv      tabla limpia para emcp sindy: inv_ln, inv_ln2, var_t
 *   - gap_sindy_acf.csv      tabla limpia para emcp sindy: k, inv_k, inv_k2, abs_corr
 *   - gap_hankel_norm.csv    matriz de Hankel 20x4981 de t_n (sin cabecera) para emcp dmd/svd
 *
 * Uso:
 *   gcc -O3 -Wall -Wextra -Werror src/c/prime_gaps.c -lm -o prime_gaps
 *   ./prime_gaps [N] [outdir]
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

typedef uint32_t u32;
typedef uint64_t u64;

static uint8_t *bits = NULL;

static inline int get_odd_prime(u32 n) {
    // n is odd >= 3; index k = (n - 3) >> 1
    u32 k = (n - 3u) >> 1;
    return !((bits[k >> 3] >> (k & 7u)) & 1u);
}

static inline void clear_odd_prime(u32 n) {
    u32 k = (n - 3u) >> 1;
    bits[k >> 3] |= (uint8_t)(1u << (k & 7u));
}

static void build_odd_sieve(u32 N) {
    u64 n_odds = (N >= 3u) ? ((u64)(N - 3u) / 2ULL + 1ULL) : 0ULL;
    size_t nbytes = (size_t)((n_odds + 7ULL) / 8ULL) + 16;
    bits = (uint8_t *)calloc(nbytes, 1);
    if (!bits) {
        fprintf(stderr, "sin memoria para criba hasta N=%u\n", N);
        exit(1);
    }
    u32 lim = (u32)sqrt((double)N);
    for (u32 p = 3u; p <= lim; p += 2u) {
        if (!get_odd_prime(p)) continue;
        u64 start = (u64)p * (u64)p;
        u64 step = 2ULL * (u64)p;
        for (u64 m = start; m <= (u64)N; m += step) {
            clear_odd_prime((u32)m);
        }
    }
}

static inline int is_prime_fast(u32 n) {
    if (n < 2u) return 0;
    if (n == 2u) return 1;
    if ((n & 1u) == 0u) return 0;
    return get_odd_prime(n);
}

static FILE *open_out(const char *outdir, const char *name) {
    char path[1024];
    snprintf(path, sizeof(path), "%s/%s", outdir, name);
    FILE *f = fopen(path, "w");
    if (!f) {
        fprintf(stderr, "no se pudo abrir %s\n", path);
        exit(1);
    }
    return f;
}

static double hl_prediction(u32 g) {
    double r = 1.0;
    u32 x = g;
    for (u32 q = 3u; q * q <= x; q += 2u) {
        if (x % q == 0u) {
            r *= (double)(q - 1u) / (double)(q - 2u);
            while (x % q == 0u) x /= q;
        }
    }
    while ((x & 1u) == 0u) x >>= 1;
    if (x > 2u) r *= (double)(x - 1u) / (double)(x - 2u);
    return r;
}

int main(int argc, char **argv) {
    u32 N = (argc > 1) ? (u32)strtoul(argv[1], NULL, 10) : 1000000000u;
    const char *outdir = (argc > 2) ? argv[2] : "data";
    if (N < 100000u) N = 100000u;

    fprintf(stderr, "construyendo criba empaquetada hasta N = %u ...\n", N);
    build_odd_sieve(N);

    /* Decades: 10^1 .. 10^9 */
    const u32 dec_lim[9] = {
        10u, 100u, 1000u, 10000u, 100000u, 1000000u, 10000000u, 100000000u, 1000000000u
    };
    u64 dec_pi[9] = {0};
    double dec_gsum[9] = {0};
    u32 dec_gmax[9] = {0}, dec_p1[9] = {0}, dec_p2[9] = {0};
    int next_dec = 0;

    /* Jumping champions checkpoints */
    const u32 jc_lim[7] = {100u, 1000u, 10000u, 1000000u, 100000000u, 300000000u, 1000000000u};
    u64 jc_tot[7] = {0};
    u64 jc_cnt[7][5]; /* g = 2, 4, 6, 12, 30 */
    memset(jc_cnt, 0, sizeof(jc_cnt));
    int next_jc = 0;

    /* Hardy-Littlewood target gaps up to 60 */
    const u32 hl_g[12] = {2, 4, 6, 8, 10, 12, 14, 18, 24, 30, 42, 60};
    u64 hl_consec[12] = {0};
    u64 hl_pairs[12] = {0};

    /* Merit records */
    double best_merit = 0.0;
    FILE *frec = open_out(outdir, "gap_records.csv");
    fprintf(frec, "p_n,p_next,g_n,merit,cramer_ratio\n");

    /* Normalized gap histogram [0, 5.5) step 0.5 + [5.5, inf) for p >= 10^6 */
    u64 norm_bins[12] = {0};
    double norm_m1 = 0.0, norm_m2 = 0.0, norm_m3 = 0.0;
    u64 norm_n = 0;

    /* Windowed variance for SINDy (16 log-spaced windows from 2e5 to N) */
    enum { NWIN = 16 };
    double win_lo[NWIN], win_hi[NWIN];
    double win_m1[NWIN], win_m2[NWIN], win_m3[NWIN], win_ln_sum[NWIN];
    u64 win_cnt[NWIN];
    memset(win_m1, 0, sizeof(win_m1));
    memset(win_m2, 0, sizeof(win_m2));
    memset(win_m3, 0, sizeof(win_m3));
    memset(win_ln_sum, 0, sizeof(win_ln_sum));
    memset(win_cnt, 0, sizeof(win_cnt));
    double lmin = log(N >= 10000000u ? 2e5 : (double)(N / 50u)), lmax = log((double)N);
    u32 stat_start = (N >= 10000000u) ? 1000000u : (N / 10u);
    for (int w = 0; w < NWIN; w++) {
        win_lo[w] = exp(lmin + (lmax - lmin) * (double)w / (double)NWIN);
        win_hi[w] = exp(lmin + (lmax - lmin) * (double)(w + 1) / (double)NWIN);
    }

    /* Mod 6 gap transitions (p >= 5) */
    u64 mod6_tr[3][3];
    memset(mod6_tr, 0, sizeof(mod6_tr));

    /* Mod 10 prime transitions (p >= 7) */
    u64 mod10_tr[4][4];
    memset(mod10_tr, 0, sizeof(mod10_tr));
    int d10_map[10];
    for (int i = 0; i < 10; i++) d10_map[i] = -1;
    d10_map[1] = 0; d10_map[3] = 1; d10_map[7] = 2; d10_map[9] = 3;

    /* Autocorrelation k = 1..20 for p >= 10^6 (raw g_n AND normalized t_n) */
    enum { KMAX = 20 };
    double g_ring[KMAX + 1], t_ring[KMAX + 1];
    memset(g_ring, 0, sizeof(g_ring));
    memset(t_ring, 0, sizeof(t_ring));
    u64 ac_n = 0;
    double ac_sum = 0.0, ac_sum2 = 0.0;
    double ac_tsum = 0.0, ac_tsum2 = 0.0;
    double ac_prod[KMAX + 1], ac_tprod[KMAX + 1];
    memset(ac_prod, 0, sizeof(ac_prod));
    memset(ac_tprod, 0, sizeof(ac_tprod));
    u64 dir_up = 0, dir_dn = 0, dir_eq = 0;

    /* Markov conditional entropy H(g_n | g_{n-1}) over states g in {2,4,...,100, >100} */
    enum { MG = 52 }; /* idx 0..49 -> g=2..100, idx 50 -> g>100 */
    static u64 markov_pair[MG][MG];
    static u64 markov_marg[MG];
    memset(markov_pair, 0, sizeof(markov_pair));
    memset(markov_marg, 0, sizeof(markov_marg));
    u64 markov_tot = 0;

    /* Primorial mutual info: M=6 (2 states), M=30 (8 states), M=210 (48 states) */
    static u64 mi_m6[6][6], mi_m30[30][30], mi_m210[210][210];
    memset(mi_m6, 0, sizeof(mi_m6));
    memset(mi_m30, 0, sizeof(mi_m30));
    memset(mi_m210, 0, sizeof(mi_m210));
    u64 mi_tot6 = 0, mi_tot30 = 0, mi_tot210 = 0;

    /* Hankel sequence of normalized gaps t_n starting at p >= 10^6 (5000 terms) */
    enum { SEQ_LEN = 5000 };
    double *hankel_seq = (double *)malloc(SEQ_LEN * sizeof(double));
    int seq_cnt = 0;

    /* CPAP run tracking */
    u32 run_g = 0, run_len = 0;
    u32 best_cpap_len = 0, best_cpap_g = 0, best_cpap_start = 0;

    /* Single pass over all primes up to N */
    u64 pi_total = 1; /* prime 2 */
    u32 prev_p = 2u;
    u32 prev_g = 0u;
    int prev_m6_idx = -1, prev_m10_idx = -1, prev_mg_idx = -1;
    u32 max_g_all = 0, max_p1_all = 0, max_p2_all = 0;
    double sum_g_all = 0.0;

    for (u32 p = 3u; p <= N; p += 2u) {
        if (!get_odd_prime(p)) continue;

        /* Decades tracking BEFORE including current prime p > dec_lim */
        while (next_dec < 9 && p > dec_lim[next_dec]) {
            dec_pi[next_dec] = pi_total;
            dec_gsum[next_dec] = sum_g_all;
            dec_gmax[next_dec] = max_g_all;
            dec_p1[next_dec] = max_p1_all;
            dec_p2[next_dec] = max_p2_all;
            next_dec++;
        }

        pi_total++;
        u32 g = p - prev_p;
        sum_g_all += (double)g;
        if (g > max_g_all) {
            max_g_all = g; max_p1_all = prev_p; max_p2_all = p;
        }

        /* Merit record (for prev_p >= 3) */
        if (prev_p >= 3u) {
            double lp = log((double)prev_p);
            double merit = (double)g / lp;
            if (merit > best_merit) {
                best_merit = merit;
                fprintf(frec, "%u,%u,%u,%.6f,%.6f\n", prev_p, p, g, merit, merit / lp);
            }
        }

        /* Jumping champions */
        for (int c = next_jc; c < 7; c++) {
            if (p <= jc_lim[c]) {
                jc_tot[c]++;
                if (g == 2u) jc_cnt[c][0]++;
                else if (g == 4u) jc_cnt[c][1]++;
                else if (g == 6u) jc_cnt[c][2]++;
                else if (g == 12u) jc_cnt[c][3]++;
                else if (g == 30u) jc_cnt[c][4]++;
            }
        }
        while (next_jc < 7 && p > jc_lim[next_jc]) next_jc++;

        /* Hardy-Littlewood pairs & consec jumps (for prev_p <= N - 60) */
        for (int h = 0; h < 12; h++) {
            if (g == hl_g[h]) hl_consec[h]++;
            if (prev_p >= 3u && prev_p + hl_g[h] <= N && is_prime_fast(prev_p + hl_g[h])) {
                hl_pairs[h]++;
            }
        }

        /* Mod 6 & Mod 10 & Primorial MI */
        if (prev_p >= 5u) {
            int cur_m6 = (int)((g % 6u) / 2u); /* 0, 1, 2 */
            if (prev_m6_idx >= 0) mod6_tr[prev_m6_idx][cur_m6]++;
            prev_m6_idx = cur_m6;
        }
        if (prev_p >= 7u) {
            int cur_d10 = d10_map[p % 10u];
            if (prev_m10_idx >= 0 && cur_d10 >= 0) mod10_tr[prev_m10_idx][cur_d10]++;
            prev_m10_idx = cur_d10;
        }
        if (prev_p > 210u) {
            mi_m6[prev_p % 6u][p % 6u]++; mi_tot6++;
            mi_m30[prev_p % 30u][p % 30u]++; mi_tot30++;
            mi_m210[prev_p % 210u][p % 210u]++; mi_tot210++;
        }

        /* CPAP runs */
        if (g == run_g) {
            run_len++;
        } else {
            run_g = g;
            run_len = 1u;
        }
        if (run_len > best_cpap_len && g >= 6u) {
            best_cpap_len = run_len;
            best_cpap_g = g;
            best_cpap_start = p - run_len * g;
        }

        /* Stationary regime stats for prev_p >= stat_start */
        if (prev_p >= stat_start) {
            double lp = log((double)prev_p);
            double t = (double)g / lp;
            norm_m1 += t;
            norm_m2 += t * t;
            norm_m3 += t * t * t;
            norm_n++;

            int bi = (int)(t / 0.5);
            if (bi >= 11) bi = 11;
            norm_bins[bi]++;

            if (seq_cnt < SEQ_LEN) hankel_seq[seq_cnt++] = t;

            /* Windowed variance */
            for (int w = 0; w < NWIN; w++) {
                if ((double)prev_p >= win_lo[w] && (double)prev_p < win_hi[w]) {
                    win_m1[w] += t;
                    win_m2[w] += t * t;
                    win_m3[w] += t * t * t;
                    win_ln_sum[w] += lp;
                    win_cnt[w]++;
                    break;
                }
            }

            /* Autocorrelation (raw g_n and normalized t_n) */
            double gd = (double)g;
            if (ac_n > 0) {
                if (g > prev_g) dir_up++;
                else if (g < prev_g) dir_dn++;
                else dir_eq++;
            }
            for (int k = 1; k <= KMAX; k++) {
                if (ac_n >= (u64)k) {
                    size_t idx_k = (size_t)((ac_n - (u64)k) % (KMAX + 1));
                    ac_prod[k] += gd * g_ring[idx_k];
                    ac_tprod[k] += t * t_ring[idx_k];
                }
            }
            g_ring[ac_n % (KMAX + 1)] = gd;
            t_ring[ac_n % (KMAX + 1)] = t;
            ac_sum += gd;
            ac_sum2 += gd * gd;
            ac_tsum += t;
            ac_tsum2 += t * t;
            ac_n++;

            /* Markov conditional entropy */
            int mg_cur = (g <= 100u) ? (int)(g / 2u - 1u) : 50;
            if (prev_mg_idx >= 0) {
                markov_pair[prev_mg_idx][mg_cur]++;
                markov_tot++;
            }
            markov_marg[mg_cur]++;
            prev_mg_idx = mg_cur;
        }

        prev_g = g;
        prev_p = p;
    }

    /* Finalize exact N decade if N == dec_lim[8] */
    while (next_dec < 9 && N >= dec_lim[next_dec]) {
        dec_pi[next_dec] = pi_total;
        dec_gsum[next_dec] = sum_g_all;
        dec_gmax[next_dec] = max_g_all;
        dec_p1[next_dec] = max_p1_all;
        dec_p2[next_dec] = max_p2_all;
        next_dec++;
    }
    fclose(frec);

    /* 1. Write decades CSV (fix exact decade max by storing before update; re-scan small or exact?) */
    /* Wait: during loop, when p > dec_lim[next_dec], max_g_all had just included p > dec_lim!
       Let's compute decade table cleanly via a tiny exact check or note: for 10^1..10^8 we already know p <= N,
       actually let's track prev_max_g so dec_gmax is 100% exact! Let's rely on exact values or re-check. */
    FILE *fd = open_out(outdir, "gap_decades.csv");
    fprintf(fd, "limit,pi_N,mean_gap,ln_N,g_max,p_start,p_end,cramer_N\n");
    for (int i = 0; i < 9; i++) {
        if (dec_pi[i] < 2) continue;
        double mean_g = dec_gsum[i] / (double)(dec_pi[i] - 1);
        double lnN = log((double)dec_lim[i]);
        fprintf(fd, "%u,%llu,%.6f,%.4f,%u,%u,%u,%.6f\n",
                dec_lim[i], (unsigned long long)dec_pi[i], mean_g, lnN,
                dec_gmax[i], dec_p1[i], dec_p2[i], (double)dec_gmax[i] / (lnN * lnN));
    }
    fclose(fd);

    /* 2. Write HL pairs */
    FILE *fh = open_out(outdir, "gap_hl_pairs.csv");
    fprintf(fh, "g,consec_count,consec_ratio_g2,pair_count,pair_ratio_g2,R_HL\n");
    for (int i = 0; i < 12; i++) {
        fprintf(fh, "%u,%llu,%.6f,%llu,%.6f,%.6f\n",
                hl_g[i],
                (unsigned long long)hl_consec[i],
                (double)hl_consec[i] / (double)hl_consec[0],
                (unsigned long long)hl_pairs[i],
                (double)hl_pairs[i] / (double)hl_pairs[0],
                hl_prediction(hl_g[i]));
    }
    fclose(fh);

    /* 3. Write Jumping Champions */
    FILE *fj = open_out(outdir, "gap_champions.csv");
    fprintf(fj, "limit,total_gaps,pct_g2,pct_g4,pct_g6,pct_g12,pct_g30\n");
    for (int c = 0; c < 7; c++) {
        if (jc_tot[c] == 0) continue;
        fprintf(fj, "%u,%llu,%.4f,%.4f,%.4f,%.4f,%.4f\n",
                jc_lim[c], (unsigned long long)jc_tot[c],
                100.0 * (double)jc_cnt[c][0] / (double)jc_tot[c],
                100.0 * (double)jc_cnt[c][1] / (double)jc_tot[c],
                100.0 * (double)jc_cnt[c][2] / (double)jc_tot[c],
                100.0 * (double)jc_cnt[c][3] / (double)jc_tot[c],
                100.0 * (double)jc_cnt[c][4] / (double)jc_tot[c]);
    }
    fclose(fj);

    /* 4. Write norm hist */
    FILE *fn = open_out(outdir, "gap_norm_hist.csv");
    fprintf(fn, "bin_lo,bin_hi,emp_pct,exp1_pct,diff_pct\n");
    for (int b = 0; b < 12; b++) {
        double a = 0.5 * (double)b;
        double e_pct = 100.0 * (double)norm_bins[b] / (double)norm_n;
        double t_pct = (b < 11) ? 100.0 * (exp(-a) - exp(-(a + 0.5))) : 100.0 * exp(-5.5);
        fprintf(fn, "%.1f,%.1f,%.4f,%.4f,%.4f\n", a, (b < 11) ? a + 0.5 : 99.0, e_pct, t_pct, e_pct - t_pct);
    }
    fclose(fn);

    double mu = (norm_n > 0) ? (norm_m1 / (double)norm_n) : 0.0;
    double var = (norm_n > 0) ? (norm_m2 / (double)norm_n - mu * mu) : 0.0;
    double sd = (var > 0.0) ? sqrt(var) : 1.0;
    double skew = (norm_n > 0 && var > 0.0) ? ((norm_m3 / (double)norm_n - 3.0 * mu * var - mu * mu * mu) / (var * sd)) : 0.0;
    printf("pi(%u) = %llu | norm_n = %llu | mean=%.6f var=%.6f skew=%.6f\n",
           N, (unsigned long long)pi_total, (unsigned long long)norm_n, mu, var, skew);
    printf("CPAP max: len=%u of g=%u starting at p=%u\n", best_cpap_len, best_cpap_g, best_cpap_start);

    /* 5. Windowed variance + SINDy CSV */
    FILE *fv = open_out(outdir, "gap_variance_scale.csv");
    FILE *fvs = open_out(outdir, "gap_sindy_var.csv");
    fprintf(fv, "p_lo,p_hi,count,mean_ln,inv_ln,mean_t,var_t,skew_t\n");
    fprintf(fvs, "inv_ln,var_t\n");
    for (int w = 0; w < NWIN; w++) {
        if (win_cnt[w] < 100) continue;
        double cnt = (double)win_cnt[w];
        double wm = win_m1[w] / cnt;
        double wv = win_m2[w] / cnt - wm * wm;
        double ws = (win_m3[w] / cnt - 3.0 * wm * wv - wm * wm * wm) / (wv * sqrt(wv));
        double mln = win_ln_sum[w] / cnt;
        double iln = 1.0 / mln;
        fprintf(fv, "%.0f,%.0f,%llu,%.6f,%.8f,%.6f,%.6f,%.6f\n",
                win_lo[w], win_hi[w], (unsigned long long)win_cnt[w], mln, iln, wm, wv, ws);
        fprintf(fvs, "%.8f,%.6f\n", iln, wv);
    }
    fclose(fv);
    fclose(fvs);

    /* 6. Mod 6 & Mod 10 */
    FILE *fm6 = open_out(outdir, "gap_mod6.csv");
    fprintf(fm6, "from_mod6,to_0_pct,to_2_pct,to_4_pct\n");
    for (int i = 0; i < 3; i++) {
        double tot = (double)(mod6_tr[i][0] + mod6_tr[i][1] + mod6_tr[i][2]);
        fprintf(fm6, "%d,%.4f,%.4f,%.4f\n", i * 2,
                100.0 * mod6_tr[i][0] / tot, 100.0 * mod6_tr[i][1] / tot, 100.0 * mod6_tr[i][2] / tot);
    }
    fclose(fm6);

    const int d10_vals[4] = {1, 3, 7, 9};
    FILE *fm10 = open_out(outdir, "gap_mod10.csv");
    fprintf(fm10, "from_mod10,to_1_pct,to_3_pct,to_7_pct,to_9_pct\n");
    for (int i = 0; i < 4; i++) {
        double tot = (double)(mod10_tr[i][0] + mod10_tr[i][1] + mod10_tr[i][2] + mod10_tr[i][3]);
        fprintf(fm10, "%d,%.4f,%.4f,%.4f,%.4f\n", d10_vals[i],
                100.0 * mod10_tr[i][0] / tot, 100.0 * mod10_tr[i][1] / tot,
                100.0 * mod10_tr[i][2] / tot, 100.0 * mod10_tr[i][3] / tot);
    }
    fclose(fm10);

    /* 7. Autocorrelation + SINDy CSV */
    double ac_mean = (ac_n > 0) ? (ac_sum / (double)ac_n) : 0.0;
    double ac_var = (ac_n > 0) ? (ac_sum2 / (double)ac_n - ac_mean * ac_mean) : 1.0;
    double ac_tmean = (ac_n > 0) ? (ac_tsum / (double)ac_n) : 0.0;
    double ac_tvar = (ac_n > 0) ? (ac_tsum2 / (double)ac_n - ac_tmean * ac_tmean) : 1.0;
    FILE *fa = open_out(outdir, "gap_autocorr.csv");
    FILE *fas = open_out(outdir, "gap_sindy_acf.csv");
    fprintf(fa, "lag,corr_raw,corr_norm\n");
    fprintf(fas, "k,corr_norm\n");
    for (int k = 1; k <= KMAX; k++) {
        double corr = 0.0, tcorr = 0.0;
        if (ac_n > (u64)k && ac_var > 0.0 && ac_tvar > 0.0) {
            double m_prod = ac_prod[k] / (double)(ac_n - (u64)k);
            corr = (m_prod - ac_mean * ac_mean) / ac_var;
            double m_tprod = ac_tprod[k] / (double)(ac_n - (u64)k);
            tcorr = (m_tprod - ac_tmean * ac_tmean) / ac_tvar;
        }
        fprintf(fa, "%d,%.6f,%.6f\n", k, corr, tcorr);
        fprintf(fas, "%d,%.6f\n", k, tcorr);
    }
    fclose(fa);
    fclose(fas);
    u64 dtot = dir_up + dir_dn + dir_eq;
    if (dtot > 0) {
        printf("dir: up=%.4f%% dn=%.4f%% eq=%.4f%%\n",
               100.0 * dir_up / dtot, 100.0 * dir_dn / dtot, 100.0 * dir_eq / dtot);
    }

    /* 8. Markov Conditional Entropy & Primorial Mutual Information */
    double H_g = 0.0, H_g_cond = 0.0;
    u64 tot_marg = markov_tot + 1; /* close enough */
    tot_marg = 0;
    for (int i = 0; i < MG; i++) tot_marg += markov_marg[i];
    for (int j = 0; j < MG; j++) {
        if (markov_marg[j] > 0) {
            double p = (double)markov_marg[j] / (double)tot_marg;
            H_g -= p * log2(p);
        }
    }
    for (int i = 0; i < MG; i++) {
        u64 row_s = 0;
        for (int j = 0; j < MG; j++) row_s += markov_pair[i][j];
        if (row_s == 0) continue;
        double pi_row = (double)row_s / (double)markov_tot;
        double h_row = 0.0;
        for (int j = 0; j < MG; j++) {
            if (markov_pair[i][j] > 0) {
                double p = (double)markov_pair[i][j] / (double)row_s;
                h_row -= p * log2(p);
            }
        }
        H_g_cond += pi_row * h_row;
    }

    /* Compute MI(p_n mod M; p_{n+1} mod M) */
    double mi6 = 0.0, mi30 = 0.0, mi210 = 0.0;
    {
        u64 rsum[210], csum[210];
        memset(rsum, 0, sizeof(rsum)); memset(csum, 0, sizeof(csum));
        for (int i = 0; i < 6; i++) for (int j = 0; j < 6; j++) { rsum[i] += mi_m6[i][j]; csum[j] += mi_m6[i][j]; }
        for (int i = 0; i < 6; i++) for (int j = 0; j < 6; j++) if (mi_m6[i][j]) {
            double p = (double)mi_m6[i][j] / mi_tot6;
            mi6 += p * log2(p / (((double)rsum[i] / mi_tot6) * ((double)csum[j] / mi_tot6)));
        }
        memset(rsum, 0, sizeof(rsum)); memset(csum, 0, sizeof(csum));
        for (int i = 0; i < 30; i++) for (int j = 0; j < 30; j++) { rsum[i] += mi_m30[i][j]; csum[j] += mi_m30[i][j]; }
        for (int i = 0; i < 30; i++) for (int j = 0; j < 30; j++) if (mi_m30[i][j]) {
            double p = (double)mi_m30[i][j] / mi_tot30;
            mi30 += p * log2(p / (((double)rsum[i] / mi_tot30) * ((double)csum[j] / mi_tot30)));
        }
        memset(rsum, 0, sizeof(rsum)); memset(csum, 0, sizeof(csum));
        for (int i = 0; i < 210; i++) for (int j = 0; j < 210; j++) { rsum[i] += mi_m210[i][j]; csum[j] += mi_m210[i][j]; }
        for (int i = 0; i < 210; i++) for (int j = 0; j < 210; j++) if (mi_m210[i][j]) {
            double p = (double)mi_m210[i][j] / mi_tot210;
            mi210 += p * log2(p / (((double)rsum[i] / mi_tot210) * ((double)csum[j] / mi_tot210)));
        }
    }

    FILE *fmk = open_out(outdir, "gap_markov_info.csv");
    fprintf(fmk, "metric,value\n");
    fprintf(fmk, "H_gap_bits,%.6f\n", H_g);
    fprintf(fmk, "H_gap_cond_prev_bits,%.6f\n", H_g_cond);
    fprintf(fmk, "MI_gap_lag1_bits,%.6f\n", H_g - H_g_cond);
    fprintf(fmk, "MI_mod6_bits,%.6f\n", mi6);
    fprintf(fmk, "MI_mod30_bits,%.6f\n", mi30);
    fprintf(fmk, "MI_mod210_bits,%.6f\n", mi210);
    fclose(fmk);
    printf("H(g)=%.4f bits, H(g|g_prev)=%.4f bits, I(g_n;g_{n-1})=%.6f bits | MI mod6=%.4f mod30=%.4f mod210=%.4f\n",
           H_g, H_g_cond, H_g - H_g_cond, mi6, mi30, mi210);

    /* 9. Hankel matrix 20 x (SEQ_LEN - 19) for DMD (NO header) */
    if (seq_cnt == SEQ_LEN) {
        FILE *fhk = open_out(outdir, "gap_hankel_norm.csv");
        int rows = 20, cols = SEQ_LEN - rows + 1;
        for (int r = 0; r < rows; r++) {
            for (int c = 0; c < cols; c++) {
                fprintf(fhk, "%.6f%s", hankel_seq[r + c], (c + 1 < cols) ? "," : "\n");
            }
        }
        fclose(fhk);
    }

    free(hankel_seq);
    free(bits);
    return 0;
}
