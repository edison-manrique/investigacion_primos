/*
 * neighbors.c — Fase 4: el primo como "vacío" entre sus adyacentes p-1 y p+1.
 *
 * Genera:
 *   data/neighbor_examples.csv        primeros primos con la factorización de p-1 y p+1
 *   data/neighbor_signature.csv       firma (v2(p-1), v2(p+1), 3 | p-1, 3 | p+1)
 *   data/neighbor_omega_hist.csv      histogramas de Omega(p-1), Omega(p+1), Omega(p-1)+Omega(p+1)
 *   data/neighbor_smallprime.csv      densidad de primos según cuántos primos pequeños dividen a p-1 o p+1
 *   data/neighbor_band.csv            banda [N/2, N/2+BANDA) de candidatos n = +/-1 (mod 6) con features de n-1, n+1
 *   data/neighbor_sindy.csv           submuestra de la banda para SINDy (última columna = label)
 *   data/neighbor_svd.csv             submuestra estandarizada sin cabecera para SVD/pinv
 *   data/neighbor_gap.csv             estadística de gaps entre primos consecutivos frente a los muros p+1, q-1
 *   data/neighbor_gap_sindy.csv       submuestra para SINDy del gap frente a features de los muros
 *   data/neighbor_density_band.csv    densidad empírica de primos por score de primos pequeños en la banda
 *
 * Uso:
 *   gcc -O3 -Wall -Wextra -Werror src/c/neighbors.c -lm -o neighbors
 *   ./neighbors [N] [outdir]
 *
 * Por defecto N = 10^7 y outdir = "data".
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

typedef unsigned int u32;
typedef unsigned long long u64;

static u32 *lp = NULL;       /* lp[x] = menor factor primo de x */
static u32 *primes = NULL;
static u32 nprimes = 0;

static void build_sieve(u32 N) {
    lp = (u32 *)calloc((size_t)N + 2, sizeof(u32));
    primes = (u32 *)malloc(((size_t)N / 10 + 100) * sizeof(u32));
    if (!lp || !primes) {
        fprintf(stderr, "sin memoria para la criba hasta N=%u\n", N);
        exit(1);
    }
    for (u32 i = 2; i <= N; i++) {
        if (!lp[i]) {
            lp[i] = i;
            primes[nprimes++] = i;
        }
        for (u32 j = 0; j < nprimes && primes[j] <= lp[i]; j++) {
            u64 v = (u64)i * primes[j];
            if (v > N) break;
            lp[(u32)v] = primes[j];
        }
    }
}

typedef struct {
    int omega;      /* número de primos distintos */
    int Omega;      /* número de primos con multiplicidad */
    int v2;         /* exponente de 2 */
    int v3;         /* exponente de 3 */
    int sqfree;     /* 1 si es libre de cuadrados */
    u32 Pmax;       /* mayor factor primo */
    double logP;    /* log(Pmax) */
} Fac;

static Fac factor(u32 x) {
    Fac f;
    f.omega = f.Omega = f.v2 = f.v3 = 0;
    f.sqfree = 1;
    f.Pmax = 1;
    f.logP = 0.0;
    while (x > 1) {
        u32 q = lp[x];
        int e = 0;
        while (x % q == 0) { x /= q; e++; }
        f.omega++;
        f.Omega += e;
        if (q == 2) f.v2 = e;
        if (q == 3) f.v3 = e;
        if (e > 1) f.sqfree = 0;
        if (q > f.Pmax) f.Pmax = q;
    }
    f.logP = (f.Pmax > 1) ? log((double)f.Pmax) : 0.0;
    return f;
}

static int is_prime(u32 n) {
    return n >= 2 && lp[n] == n;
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

/* Primos pequeños usados para el "score de vacío" en los muros. */
static const int Q[] = {5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47};
#define NQ ((int)(sizeof(Q) / sizeof(Q[0])))

static int smallprime_score(u32 n) {
    int s = 0;
    for (int i = 0; i < NQ; i++) {
        if ((n - 1) % (u32)Q[i] == 0 || (n + 1) % (u32)Q[i] == 0) s++;
    }
    return s;
}

int main(int argc, char **argv) {
    u32 N = (argc > 1) ? (u32)strtoul(argv[1], NULL, 10) : 10000000u;
    const char *outdir = (argc > 2) ? argv[2] : "data";
    if (N < 1000) N = 1000;

    fprintf(stderr, "criba hasta N = %u ...\n", N);
    build_sieve(N);
    fprintf(stderr, "primos hasta N: %u\n", nprimes);

    /* ---------- 1. Ejemplos: primeros 500 primos >= 5 ---------- */
    {
        FILE *f = open_out(outdir, "neighbor_examples.csv");
        fprintf(f, "p,p_minus_1,p_plus_1,omega_minus,Omega_minus,Pmax_minus,v2_minus,v3_minus,"
                   "omega_plus,Omega_plus,Pmax_plus,v2_plus,v3_plus\n");
        int shown = 0;
        for (u32 p = 5; p + 1 <= N && shown < 500; p++) {
            if (!is_prime(p)) continue;
            Fac a = factor(p - 1), b = factor(p + 1);
            fprintf(f, "%u,%u,%u,%d,%d,%u,%d,%d,%d,%d,%u,%d,%d\n",
                    p, p - 1, p + 1,
                    a.omega, a.Omega, a.Pmax, a.v2, a.v3,
                    b.omega, b.Omega, b.Pmax, b.v2, b.v3);
            shown++;
        }
        fclose(f);
    }

    /* ---------- 2. Firma de los adyacentes + leyes deterministas ---------- */
    long long npr = 0, ok24 = 0, one3 = 0, one4 = 0, both_composite = 0, gcd2 = 0;
    long long sig[7][7][2][2];
    memset(sig, 0, sizeof(sig));

    /* Histogramas de Omega */
    int Hm[64], Hp[64], Hs[64];
    memset(Hm, 0, sizeof(Hm));
    memset(Hp, 0, sizeof(Hp));
    memset(Hs, 0, sizeof(Hs));

    /* Estadística de la densidad de primos por score, entre candidatos n = +/-1 (mod 6) */
    long long score_cnt[64][2];   /* [score][0=compuesto,1=primo] */
    memset(score_cnt, 0, sizeof(score_cnt));
    double sumOm_prime = 0, sumOm2_prime = 0, sumOm_comp = 0, sumOm2_comp = 0;
    long long nprime_cand = 0, ncomp_cand = 0;

    /* Gaps */
    const int GB[] = {2, 4, 6, 8, 10, 12, 14, 16, 18, 20, 24, 30, 36, 48, 60, 100};
    const int NG = (int)(sizeof(GB) / sizeof(GB[0]));
    long long gap_cnt[32];
    double gap_sum[32], gap_om[32], gap_logp[32], gap_lognorm[32];
    memset(gap_cnt, 0, sizeof(gap_cnt));
    memset(gap_sum, 0, sizeof(gap_sum));
    memset(gap_om, 0, sizeof(gap_om));
    memset(gap_logp, 0, sizeof(gap_logp));
    memset(gap_lognorm, 0, sizeof(gap_lognorm));

    long long twins = 0, twins_mid_div6 = 0, gap_pairs = 0;
    double sxy_gap_om = 0, sx_gap = 0, sy_om = 0, sx2_gap = 0, sy2_om = 0;

    /* Secuencia de Omega(p-1)+Omega(p+1) para los primeros primos (control DMD/Koopman) */
    enum { SEQ_MAX = 5000 };
    static int seq_omega[SEQ_MAX];
    static u32 seq_p[SEQ_MAX];
    int seq_n = 0;

    u32 prev_prime = 0;
    u32 prev_fac_plus_omega = 0; /* no usado: se recalcula abajo */

    for (u32 n = 5; n + 1 <= N; n++) {
        int candidate = (n % 6 == 1 || n % 6 == 5);
        if (!candidate) {
            if (is_prime(n)) prev_prime = n;
            continue;
        }

        Fac a = factor(n - 1);
        Fac b = factor(n + 1);
        int prime = is_prime(n);

        int sc = smallprime_score(n);
        if (sc > 63) sc = 63;
        score_cnt[sc][prime ? 1 : 0]++;

        int omsum = a.Omega + b.Omega;
        if (prime) {
            sumOm_prime += omsum;
            sumOm2_prime += (double)omsum * omsum;
            nprime_cand++;
        } else {
            sumOm_comp += omsum;
            sumOm2_comp += (double)omsum * omsum;
            ncomp_cand++;
        }

        if (prime) {
            npr++;
            u64 prod = (u64)(n - 1) * (u64)(n + 1);
            if (prod % 24 == 0) ok24++;
            if ((a.v3 > 0) != (b.v3 > 0)) one3++;
            if ((a.v2 >= 2) != (b.v2 >= 2)) one4++;
            if (!is_prime(n - 1) && !is_prime(n + 1)) both_composite++;
            if (((n - 1) % 2 == 0) && ((n + 1) % 2 == 0)) {
                /* gcd(n-1, n+1) = gcd(n-1, 2) = 2 para n par/impar adecuado */
                u32 x = n - 1, y = n + 1;
                while (y) { u32 t = x % y; x = y; y = t; }
                if (x == 2) gcd2++;
            }

            int v2a = a.v2 > 6 ? 6 : a.v2;
            int v2b = b.v2 > 6 ? 6 : b.v2;
            sig[v2a][v2b][a.v3 > 0 ? 1 : 0][b.v3 > 0 ? 1 : 0]++;

            int hm = a.Omega < 63 ? a.Omega : 63;
            int hp = b.Omega < 63 ? b.Omega : 63;
            int hs = omsum < 63 ? omsum : 63;
            Hm[hm]++;
            Hp[hp]++;
            Hs[hs]++;

            if (seq_n < SEQ_MAX) {
                seq_p[seq_n] = n;
                seq_omega[seq_n] = omsum;
                seq_n++;
            }

            if (prev_prime) {
                u32 g = n - prev_prime;
                int bidx = NG;
                for (int i = 0; i < NG; i++) {
                    if (g <= (u32)GB[i]) { bidx = i; break; }
                }
                if (bidx < NG) {
                    /* muro izquierdo = prev_prime+1; muro derecho = n-1 */
                    Fac wl = factor(prev_prime + 1);
                    Fac wr = factor(n - 1);
                    double lsum = wl.logP + wr.logP;
                    double lognorm = lsum - log((double)prev_prime) - log((double)n);
                    int oms = wl.Omega + wr.Omega;
                    gap_cnt[bidx]++;
                    gap_sum[bidx] += g;
                    gap_om[bidx] += oms;
                    gap_logp[bidx] += lsum;
                    gap_lognorm[bidx] += lognorm;

                    gap_pairs++;
                    double xg = (double)g, yo = (double)oms;
                    sx_gap += xg; sy_om += yo;
                    sx2_gap += xg * xg; sy2_om += yo * yo;
                    sxy_gap_om += xg * yo;
                }
                if (g == 2) {
                    twins++;
                    if ((prev_prime + 1) % 6 == 0) twins_mid_div6++;
                }
            }
            prev_prime = n;
        }
    }
    (void)prev_fac_plus_omega;

    /* Escribir firma */
    {
        FILE *f = open_out(outdir, "neighbor_signature.csv");
        fprintf(f, "v2_pm1,v2_pp1,three_divides_pm1,three_divides_pp1,count,freq\n");
        for (int i = 0; i <= 6; i++) {
            for (int j = 0; j <= 6; j++) {
                for (int u = 0; u < 2; u++) {
                    for (int v = 0; v < 2; v++) {
                        long long c = sig[i][j][u][v];
                        if (c) fprintf(f, "%d,%d,%d,%d,%lld,%.10f\n", i, j, u, v, c, (double)c / npr);
                    }
                }
            }
        }
        fclose(f);
    }

    /* Escribir histogramas de Omega */
    {
        FILE *f = open_out(outdir, "neighbor_omega_hist.csv");
        fprintf(f, "Omega_pm1,count_pm1,Omega_pp1,count_pp1,Omega_sum,count_sum\n");
        int maxo = 0;
        for (int i = 0; i < 64; i++) if (Hm[i] || Hp[i] || Hs[i]) maxo = i;
        for (int i = 0; i <= maxo; i++) {
            fprintf(f, "%d,%d,%d,%d,%d,%d\n", i, Hm[i], i, Hp[i], i, Hs[i]);
        }
        fclose(f);
    }

    /* Escribir densidad de primos por score */
    int maxscore = 0;
    for (int s = 0; s < 64; s++) if (score_cnt[s][0] + score_cnt[s][1]) maxscore = s;
    {
        FILE *f = open_out(outdir, "neighbor_smallprime.csv");
        fprintf(f, "score,composite,prime,total,prime_density\n");
        for (int s = 0; s <= maxscore; s++) {
            long long c = score_cnt[s][0], p = score_cnt[s][1];
            if (c + p == 0) continue;
            fprintf(f, "%d,%lld,%lld,%lld,%.10f\n", s, c, p, c + p, (double)p / (double)(c + p));
        }
        fclose(f);
    }

    /* ---------- 3. Banda para ML ---------- */
    u32 band_lo = N / 2;
    u32 band_hi = band_lo + 200000;
    if (band_hi > N - 1) band_hi = N - 1;
    if (band_hi <= band_lo + 1000) { band_lo = N / 4; band_hi = band_lo + 100000; }
    if (band_hi > N - 1) band_hi = N - 1;

    typedef struct {
        u32 n;
        int label;
        int om_m, Om_m, v2_m, v3_m, sqf_m;
        int om_p, Om_p, v2_p, v3_p, sqf_p;
        double logP_m, logP_p;
        int score;
        int omsum, omsum_omega;
        int mod6;
    } Row;

    u32 max_rows = band_hi - band_lo + 1;
    Row *rows = (Row *)malloc((size_t)max_rows * sizeof(Row));
    if (!rows) { fprintf(stderr, "sin memoria para la banda\n"); return 1; }
    u32 nrows = 0;

    for (u32 n = band_lo; n <= band_hi; n++) {
        if (!(n % 6 == 1 || n % 6 == 5)) continue;
        Fac a = factor(n - 1);
        Fac b = factor(n + 1);
        Row r;
        r.n = n;
        r.label = is_prime(n) ? 1 : 0;
        r.om_m = a.omega; r.Om_m = a.Omega; r.v2_m = a.v2; r.v3_m = a.v3; r.sqf_m = a.sqfree;
        r.om_p = b.omega; r.Om_p = b.Omega; r.v2_p = b.v2; r.v3_p = b.v3; r.sqf_p = b.sqfree;
        r.logP_m = log10((double)(a.Pmax > 1 ? a.Pmax : 1));
        r.logP_p = log10((double)(b.Pmax > 1 ? b.Pmax : 1));
        r.score = smallprime_score(n);
        r.omsum = a.Omega + b.Omega;
        r.omsum_omega = a.omega + b.omega;
        r.mod6 = n % 6;
        rows[nrows++] = r;
    }

    {
        FILE *f = open_out(outdir, "neighbor_band.csv");
        fprintf(f, "n,label,om_m,Om_m,logP_m,v2_m,v3_m,sqf_m,om_p,Om_p,logP_p,v2_p,v3_p,sqf_p,"
                   "score,Omega_sum,omega_sum,n_mod6\n");
        for (u32 i = 0; i < nrows; i++) {
            Row *r = &rows[i];
            fprintf(f, "%.0f,%d,%d,%d,%.6f,%d,%d,%d,%d,%d,%.6f,%d,%d,%d,%d,%d,%d,%d\n",
                    (double)r->n, r->label,
                    r->om_m, r->Om_m, r->logP_m, r->v2_m, r->v3_m, r->sqf_m,
                    r->om_p, r->Om_p, r->logP_p, r->v2_p, r->v3_p, r->sqf_p,
                    r->score, r->omsum, r->omsum_omega, r->mod6);
        }
        fclose(f);
    }

    /* SINDy: submuestra de hasta 20000 filas, última columna = label */
    {
        u32 target = 20000;
        u32 stride = nrows > target ? (nrows + target - 1) / target : 1;
        FILE *f = open_out(outdir, "neighbor_sindy.csv");
        fprintf(f, "om_m,Om_m,logP_m,v2_m,v3_m,sqf_m,om_p,Om_p,logP_p,v2_p,v3_p,sqf_p,"
                   "score,Omega_sum,omega_sum,label\n");
        for (u32 i = 0; i < nrows; i += stride) {
            Row *r = &rows[i];
            fprintf(f, "%d,%d,%.6f,%d,%d,%d,%d,%d,%.6f,%d,%d,%d,%d,%d,%d,%d\n",
                    r->om_m, r->Om_m, r->logP_m, r->v2_m, r->v3_m, r->sqf_m,
                    r->om_p, r->Om_p, r->logP_p, r->v2_p, r->v3_p, r->sqf_p,
                    r->score, r->omsum, r->omsum_omega, r->label);
        }
        fclose(f);
    }

    /* SVD: 4000 filas estandarizadas, 13 columnas, sin cabecera */
    {
        u32 target = 4000;
        u32 stride = nrows > target ? (nrows + target - 1) / target : 1;
        double mean[13] = {0}, var[13] = {0};
        u32 m = 0;
        for (u32 i = 0; i < nrows; i += stride) {
            Row *r = &rows[i];
            double x[13] = {(double)r->om_m, (double)r->Om_m, r->logP_m,
                            (double)r->v2_m, (double)r->v3_m, (double)r->sqf_m,
                            (double)r->om_p, (double)r->Om_p, r->logP_p,
                            (double)r->v2_p, (double)r->v3_p, (double)r->sqf_p,
                            (double)r->score};
            for (int j = 0; j < 13; j++) { mean[j] += x[j]; var[j] += x[j] * x[j]; }
            m++;
        }
        for (int j = 0; j < 13; j++) { mean[j] /= m; var[j] = var[j] / m - mean[j] * mean[j]; }
        FILE *f = open_out(outdir, "neighbor_svd.csv");
        for (u32 i = 0; i < nrows; i += stride) {
            Row *r = &rows[i];
            double x[13] = {(double)r->om_m, (double)r->Om_m, r->logP_m,
                            (double)r->v2_m, (double)r->v3_m, (double)r->sqf_m,
                            (double)r->om_p, (double)r->Om_p, r->logP_p,
                            (double)r->v2_p, (double)r->v3_p, (double)r->sqf_p,
                            (double)r->score};
            for (int j = 0; j < 13; j++) {
                double sd = sqrt(var[j] > 0 ? var[j] : 1.0);
                fprintf(f, "%.8f%s", (x[j] - mean[j]) / sd, (j == 12) ? "\n" : ",");
            }
        }
        fclose(f);
    }

    /* Densidad de la banda por score */
    {
        long long bc[64][2];
        memset(bc, 0, sizeof(bc));
        for (u32 i = 0; i < nrows; i++) {
            int s = rows[i].score;
            if (s > 63) s = 63;
            bc[s][rows[i].label]++;
        }
        FILE *f = open_out(outdir, "neighbor_density_band.csv");
        fprintf(f, "score,composite,prime,total,prime_density\n");
        for (int s = 0; s < 64; s++) {
            long long c = bc[s][0], p = bc[s][1];
            if (!(c + p)) continue;
            fprintf(f, "%d,%lld,%lld,%lld,%.10f\n", s, c, p, c + p, (double)p / (double)(c + p));
        }
        fclose(f);
    }

    /* ---------- 4. Gaps frente a los muros ---------- */
    {
        FILE *f = open_out(outdir, "neighbor_gap.csv");
        fprintf(f, "gap_bucket,count,mean_gap,mean_Omega_walls,mean_logP_walls,mean_logP_walls_norm\n");
        for (int i = 0; i < NG; i++) {
            if (!gap_cnt[i]) continue;
            fprintf(f, "%d,%lld,%.6f,%.6f,%.6f,%.10f\n",
                    GB[i], gap_cnt[i], gap_sum[i] / gap_cnt[i],
                    gap_om[i] / gap_cnt[i], gap_logp[i] / gap_cnt[i],
                    gap_lognorm[i] / gap_cnt[i]);
        }
        fclose(f);

        double corr = 0.0;
        if (gap_pairs > 2) {
            double n = (double)gap_pairs;
            double cov = sxy_gap_om / n - (sx_gap / n) * (sy_om / n);
            double sdx = sqrt(sx2_gap / n - (sx_gap / n) * (sx_gap / n));
            double sdy = sqrt(sy2_om / n - (sy_om / n) * (sy_om / n));
            if (sdx > 0 && sdy > 0) corr = cov / (sdx * sdy);
        }
        printf("gap_pairs=%lld corr(gap, Omega_walls)=%.6f\n", gap_pairs, corr);
    }

    /* Gap SINDy: submuestra de pares consecutivos, características de los muros + log(p) */
    {
        FILE *f = open_out(outdir, "neighbor_gap_sindy.csv");
        fprintf(f, "log_p,Omega_walls,logP_walls_norm,score_walls,gap\n");
        u32 prev = 0;
        u32 written = 0, seen = 0;
        for (u32 n = 5; n + 1 <= N; n++) {
            if (!is_prime(n)) continue;
            if (prev) {
                if ((seen++ % 20) == 0) { /* ~1 de cada 20 pares */
                    Fac wl = factor(prev + 1);
                    Fac wr = factor(n - 1);
                    double lsum = wl.logP + wr.logP;
                    double lognorm = lsum - log((double)prev) - log((double)n);
                    int sc = 0;
                    for (int i = 0; i < NQ; i++) {
                        if ((prev + 1) % (u32)Q[i] == 0 || (n - 1) % (u32)Q[i] == 0) sc++;
                    }
                    fprintf(f, "%.8f,%d,%.8f,%d,%u\n",
                            log10((double)prev), wl.Omega + wr.Omega, lognorm, sc, n - prev);
                    written++;
                    if (written >= 20000) { prev = n; break; }
                }
            }
            prev = n;
        }
        fclose(f);
    }

    /* ---------- 5. Secuencia de suavidad de los muros para DMD/Koopman ---------- */
    {
        FILE *f = open_out(outdir, "neighbor_omega_sequence.csv");
        fprintf(f, "k,p,Omega_walls\n");
        for (int i = 0; i < seq_n; i++) fprintf(f, "%d,%u,%d\n", i + 1, seq_p[i], seq_omega[i]);
        fclose(f);

        int rows = 20;
        int cols = seq_n - rows + 1;
        if (cols > 0) {
            FILE *fh = open_out(outdir, "neighbor_omega_hankel.csv");
            for (int r = 0; r < rows; r++) {
                for (int c = 0; c < cols; c++) {
                    fprintf(fh, "%d%s", seq_omega[r + c], (c + 1 < cols) ? "," : "\n");
                }
            }
            fclose(fh);

            FILE *fk = open_out(outdir, "neighbor_omega_koopman.csv");
            for (int i = 0; i + 1 < seq_n; i++) {
                fprintf(fk, "%d,%d\n", seq_omega[i], seq_omega[i + 1]);
            }
            fclose(fk);
        }

        FILE *fa = open_out(outdir, "neighbor_omega_acf.csv");
        fprintf(fa, "lag,autocorrelation\n");
        double m = 0.0;
        for (int i = 0; i < seq_n; i++) m += seq_omega[i];
        m /= seq_n;
        double var = 0.0;
        for (int i = 0; i < seq_n; i++) { double d = seq_omega[i] - m; var += d * d; }
        for (int lag = 0; lag <= 20; lag++) {
            double s = 0.0;
            for (int i = 0; i + lag < seq_n; i++) s += (seq_omega[i] - m) * (seq_omega[i + lag] - m);
            fprintf(fa, "%d,%.10f\n", lag, s / var);
        }
        fclose(fa);
        printf("secuencia Omega_walls: %d primos (DMD/Hankel %dx%d)\n", seq_n, rows, cols > 0 ? cols : 0);
    }

    /* ---------- 6. SINDy de la curva densidad(score) ---------- */
    {
        FILE *f = open_out(outdir, "neighbor_density_sindy.csv");
        fprintf(f, "score,score_sq,inv_logN,prime_density\n");
        double invlogN = 1.0 / log((double)N);
        for (int s = 0; s <= maxscore; s++) {
            long long c = score_cnt[s][0], p = score_cnt[s][1];
            if (c + p < 1000) continue;
            fprintf(f, "%d,%d,%.10f,%.10f\n", s, s * s, invlogN, (double)p / (double)(c + p));
        }
        fclose(f);
    }

    /* ---------- Resumen por consola ---------- */
    printf("=== Fase 4: adyacentes p-1, p+1 (N = %u) ===\n", N);
    printf("primos p in [5, N-1]: %lld\n", npr);
    printf("24 | (p-1)(p+1): %lld (%.8f)\n", ok24, (double)ok24 / npr);
    printf("exactamente un vecino divisible por 3: %lld (%.8f)\n", one3, (double)one3 / npr);
    printf("exactamente un vecino divisible por 4: %lld (%.8f)\n", one4, (double)one4 / npr);
    printf("ambos vecinos compuestos: %lld (%.8f)\n", both_composite, (double)both_composite / npr);
    printf("gcd(p-1,p+1)=2: %lld (%.8f)\n", gcd2, (double)gcd2 / npr);
    printf("gemelos: %lld, punto medio divisible por 6: %lld\n", twins, twins_mid_div6);
    printf("candidatos n=+-1 mod 6: primos=%lld compuestos=%lld\n", nprime_cand, ncomp_cand);
    printf("Omega(p-1)+Omega(p+1): primos mean=%.4f sd=%.4f | compuestos mean=%.4f sd=%.4f | dif=%.4f\n",
           sumOm_prime / nprime_cand,
           sqrt(sumOm2_prime / nprime_cand - (sumOm_prime / nprime_cand) * (sumOm_prime / nprime_cand)),
           sumOm_comp / ncomp_cand,
           sqrt(sumOm2_comp / ncomp_cand - (sumOm_comp / ncomp_cand) * (sumOm_comp / ncomp_cand)),
           sumOm_prime / nprime_cand - sumOm_comp / ncomp_cand);
    printf("banda ML: [%u, %u], candidatos=%u\n", band_lo, band_hi, nrows);

    free(rows);
    free(lp);
    free(primes);
    return 0;
}
