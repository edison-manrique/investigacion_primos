/*
 * wall_ceiling.c — Fase 5: el techo de información de los muros n-1 y n+1.
 *
 * Pregunta: si añadimos cada vez más primos pequeños q a la criba de los
 * adyacentes, ¿cuánto mejora la predicción de primalidad de n? ¿Se satura?
 *
 * Para cada corte Qmax se calcula:
 *   - LLR de los muros: suma de log-verosimilitudes de los eventos
 *     q | n-1 o q | n+1, con q primo, 5 <= q <= Qmax.
 *   - AUC de ese LLR sobre TODOS los candidatos n = +/-1 (mod 6) hasta N.
 *   - AUC de una criba directa de referencia: "ningún primo q <= Qmax divide n".
 *     Es lo que se podría hacer si se mirara n directamente, no sus muros.
 *   - Estadísticas por primo q: tasas de acierto en primos/compuestos y
 *     ganancia KL(primo || compuesto) por primo.
 *
 * Genera:
 *   data/wall_ceiling_global.csv    AUC frente a Qmax en toda la población
 *   data/wall_ceiling_qgain.csv     diagnóstico por primo q
 *   data/wall_ceiling_band_a.csv    banda [N/5, N/5+B) con n,label,spf
 *   data/wall_ceiling_band_b.csv    banda [N/2, N/2+B)
 *   data/wall_ceiling_band_c.csv    banda [4N/5, 4N/5+B)
 *
 * Uso:
 *   gcc -O3 -Wall -Wextra -Werror src/c/wall_ceiling.c -lm -o wall_ceiling
 *   ./wall_ceiling [N] [outdir]
 *
 * Por defecto N = 10^7 y outdir = "data".
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

typedef unsigned int u32;
typedef unsigned long long u64;
typedef unsigned char u8;

static u32 *lp = NULL;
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

/* Cortes de Qmax. Todos son primos y están en la lista qlist. */
static const u32 QCUT[] = {5, 13, 23, 47, 73, 97, 151, 199, 317, 499,
                           733, 997, 1499, 1999, 2903};
#define NCUT ((int)(sizeof(QCUT) / sizeof(QCUT[0])))
static const u32 QABS = 2903u;

typedef struct {
    double score;
    int label;
} Pair;

static int cmp_pair(const void *a, const void *b) {
    double x = ((const Pair *)a)->score;
    double y = ((const Pair *)b)->score;
    if (x < y) return -1;
    if (x > y) return 1;
    return 0;
}

/* AUC con empates: suma de rangos medios de los positivos. */
static double auc_from_scores(const float *scores, const u8 *labels, long n,
                              long npos, Pair *pairs) {
    long nneg = n - npos;
    if (npos == 0 || nneg == 0) return 0.5;
    for (long i = 0; i < n; i++) {
        pairs[i].score = (double)scores[i];
        pairs[i].label = labels[i];
    }
    qsort(pairs, (size_t)n, sizeof(Pair), cmp_pair);
    double sum_ranks_pos = 0.0;
    long rank = 1;
    long i = 0;
    while (i < n) {
        long j = i + 1;
        while (j < n && pairs[j].score == pairs[i].score) j++;
        double avg_rank = (double)rank + (double)(j - i - 1) / 2.0;
        for (long k = i; k < j; k++) {
            if (pairs[k].label) sum_ranks_pos += avg_rank;
        }
        rank += j - i;
        i = j;
    }
    return (sum_ranks_pos - (double)npos * (npos + 1) / 2.0) /
           ((double)npos * nneg);
}

static void write_band(const char *outdir, const char *name, u32 lo, u32 hi, u32 N) {
    if (lo < 5) lo = 5;
    if (hi > N - 1) hi = N - 1;
    FILE *f = open_out(outdir, name);
    fprintf(f, "n,label,spf\n");
    for (u32 n = lo; n <= hi; n++) {
        if (!(n % 6 == 1 || n % 6 == 5)) continue;
        int p = is_prime(n);
        fprintf(f, "%u,%d,%u\n", n, p, p ? n : lp[n]);
    }
    fclose(f);
}

int main(int argc, char **argv) {
    u32 N = (argc > 1) ? (u32)strtoul(argv[1], NULL, 10) : 10000000u;
    const char *outdir = (argc > 2) ? argv[2] : "data";
    if (N < 1000) N = 1000;

    fprintf(stderr, "criba hasta N = %u ...\n", N);
    build_sieve(N);

    /* Lista de primos pequeños q >= 5 hasta QABS. */
    u32 *qlist = (u32 *)malloc(((size_t)nprimes + 1) * sizeof(u32));
    if (!qlist) { fprintf(stderr, "sin memoria para qlist\n"); return 1; }
    int nq = 0;
    for (u32 i = 0; i < nprimes && primes[i] <= QABS; i++) {
        if (primes[i] >= 5) qlist[nq++] = primes[i];
    }
    if (nq == 0 || qlist[nq - 1] != QABS) {
        fprintf(stderr, "QABS=%u no está en la lista de primos\n", QABS);
        return 1;
    }

    /* Índices de los cortes dentro de qlist. */
    int cut_idx[NCUT];
    for (int k = 0; k < NCUT; k++) {
        cut_idx[k] = -1;
        for (int j = 0; j < nq; j++) {
            if (qlist[j] == QCUT[k]) { cut_idx[k] = j; break; }
        }
        if (cut_idx[k] < 0) {
            fprintf(stderr, "corte %u no encontrado\n", QCUT[k]);
            return 1;
        }
    }

    /* Candidatos n = +/-1 (mod 6), n > QABS para que q < n siempre. */
    u32 n0 = QABS + 1;
    if (n0 < 5) n0 = 5;
    long ncand = 0, npos = 0;
    for (u32 n = n0; n + 1 <= N; n++) {
        if (!(n % 6 == 1 || n % 6 == 5)) continue;
        ncand++;
        if (is_prime(n)) npos++;
    }
    long nneg = ncand - npos;
    fprintf(stderr, "candidatos=%ld primos=%ld compuestos=%ld\n", ncand, npos, nneg);

    u32 *cand = (u32 *)malloc((size_t)ncand * sizeof(u32));
    u8 *label = (u8 *)malloc((size_t)ncand * sizeof(u8));
    u32 *spf = (u32 *)malloc((size_t)ncand * sizeof(u32));
    float *scores = (float *)malloc((size_t)NCUT * (size_t)ncand * sizeof(float));
    Pair *pairs = (Pair *)malloc((size_t)ncand * sizeof(Pair));
    long long *hitp = (long long *)calloc((size_t)nq, sizeof(long long));
    long long *hitc = (long long *)calloc((size_t)nq, sizeof(long long));
    if (!cand || !label || !spf || !scores || !pairs || !hitp || !hitc) {
        fprintf(stderr, "sin memoria para las estructuras de la Fase 5\n");
        return 1;
    }

    long idx = 0;
    for (u32 n = n0; n + 1 <= N; n++) {
        if (!(n % 6 == 1 || n % 6 == 5)) continue;
        cand[idx] = n;
        int p = is_prime(n);
        label[idx] = (u8)p;
        spf[idx] = p ? n : lp[n];
        idx++;
    }

    /* Pesos teóricos por primo. */
    double *w_hit = (double *)malloc((size_t)nq * sizeof(double));
    double *w_miss = (double *)malloc((size_t)nq * sizeof(double));
    if (!w_hit || !w_miss) { fprintf(stderr, "sin memoria para pesos\n"); return 1; }
    for (int j = 0; j < nq; j++) {
        double q = (double)qlist[j];
        w_hit[j] = log(q / (q - 1.0));
        w_miss[j] = log((q * (q - 3.0)) / ((q - 1.0) * (q - 2.0)));
    }

    /* Una sola pasada: LLR en cada corte, tasas por q y sumas por corte. */
    double sum_hits_p[NCUT], sum_hits_c[NCUT];
    double sum_llr_p[NCUT], sum_llr_c[NCUT];
    memset(sum_hits_p, 0, sizeof(sum_hits_p));
    memset(sum_hits_c, 0, sizeof(sum_hits_c));
    memset(sum_llr_p, 0, sizeof(sum_llr_p));
    memset(sum_llr_c, 0, sizeof(sum_llr_c));

    fprintf(stderr, "calculando LLR para %d cortes ...\n", NCUT);
    for (long i = 0; i < ncand; i++) {
        u32 n = cand[i];
        double llr = 0.0;
        int hits = 0;
        int k = 0;
        for (int j = 0; j < nq; j++) {
            u32 q = qlist[j];
            int hit = ((n - 1) % q == 0 || (n + 1) % q == 0);
            if (hit) {
                llr += w_hit[j];
                hits++;
                if (label[i]) hitp[j]++; else hitc[j]++;
            } else {
                llr += w_miss[j];
            }
            if (k < NCUT && j == cut_idx[k]) {
                scores[(size_t)k * (size_t)ncand + (size_t)i] = (float)llr;
                if (label[i]) {
                    sum_hits_p[k] += hits;
                    sum_llr_p[k] += llr;
                } else {
                    sum_hits_c[k] += hits;
                    sum_llr_c[k] += llr;
                }
                k++;
            }
        }
    }

    /* AUC global por corte + criba directa de referencia. */
    FILE *fg = open_out(outdir, "wall_ceiling_global.csv");
    fprintf(fg, "qmax,n_candidates,n_primes,n_composites,auc_llr,auc_direct,"
                "mean_hits_prime,mean_hits_composite,mean_llr_prime,mean_llr_composite,"
                "delta_llr,frac_comp_small_factor\n");
    for (int k = 0; k < NCUT; k++) {
        double a = auc_from_scores(scores + (size_t)k * (size_t)ncand, label, ncand, npos, pairs);
        long long comp_small = 0;
        for (long i = 0; i < ncand; i++) {
            if (!label[i] && spf[i] <= QCUT[k]) comp_small++;
        }
        double frac_small = (double)comp_small / (double)nneg;
        double auc_direct = 0.5 + 0.5 * frac_small;
        double mhp = sum_hits_p[k] / (double)npos;
        double mhc = sum_hits_c[k] / (double)nneg;
        double mlp = sum_llr_p[k] / (double)npos;
        double mlc = sum_llr_c[k] / (double)nneg;
        fprintf(fg, "%u,%ld,%ld,%ld,%.8f,%.8f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f\n",
                QCUT[k], ncand, npos, nneg, a, auc_direct, mhp, mhc, mlp, mlc,
                mlp - mlc, frac_small);
        printf("Qmax=%4u  AUC_LLR=%.6f  AUC_directa=%.6f  frac_comp_con_factor=%.4f\n",
               QCUT[k], a, auc_direct, frac_small);
    }
    fclose(fg);

    /* Ganancia por primo q. */
    FILE *fq = open_out(outdir, "wall_ceiling_qgain.csv");
    fprintf(fq, "q,p_hit_prime,p_hit_composite,delta_hit,weight_hit,weight_miss,kl_bits\n");
    double total_kl = 0.0;
    for (int j = 0; j < nq; j++) {
        double ph = (double)hitp[j] / (double)npos;
        double pc = (double)hitc[j] / (double)nneg;
        double delta = ph - pc;
        double kl = 0.0;
        if (ph > 0.0 && pc > 0.0 && ph < 1.0 && pc < 1.0) {
            kl = ph * log2(ph / pc) + (1.0 - ph) * log2((1.0 - ph) / (1.0 - pc));
        }
        total_kl += kl;
        fprintf(fq, "%u,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f\n",
                qlist[j], ph, pc, delta, w_hit[j], w_miss[j], kl);
    }
    fclose(fq);
    printf("KL total (suma por q, bits) = %.6f\n", total_kl);

    /* Bandas independientes para validación cruzada en TypeScript. */
    u32 band_w = N / 10;
    if (band_w > 200000u) band_w = 200000u;
    if (band_w < 10000u) band_w = 10000u;
    u32 lo_a = N / 5, lo_b = N / 2, lo_c = (4u * N) / 5;
    write_band(outdir, "wall_ceiling_band_a.csv", lo_a, lo_a + band_w, N);
    write_band(outdir, "wall_ceiling_band_b.csv", lo_b, lo_b + band_w, N);
    write_band(outdir, "wall_ceiling_band_c.csv", lo_c, lo_c + band_w, N);
    printf("bandas: A=[%u,%u] B=[%u,%u] C=[%u,%u]\n",
           lo_a, lo_a + band_w, lo_b, lo_b + band_w, lo_c, lo_c + band_w);

    free(cand); free(label); free(spf); free(scores); free(pairs);
    free(hitp); free(hitc); free(w_hit); free(w_miss); free(qlist);
    free(lp); free(primes);
    return 0;
}
