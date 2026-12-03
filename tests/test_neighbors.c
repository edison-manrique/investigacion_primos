/*
 * test_neighbors.c — Regresión de la Fase 4 (adyacentes p-1, p+1).
 *
 * Verifica para todos los primos p en [5, LIMIT]:
 *   - p-1 y p+1 son compuestos.
 *   - 24 | (p-1)(p+1).
 *   - Exactamente un vecino divisible por 3 y exactamente uno por 4.
 *   - gcd(p-1, p+1) = 2.
 *   - La ley geométrica de v2: P(max(v2)=k) = 2^{-(k-1)} (k=2..5) y 1/16 para k>=6.
 *   - Gemelos: el punto medio es divisible por 6.
 * También contrasta data/neighbor_examples.csv con una factorización recalculada.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define LIMIT 200000

typedef struct {
    int omega, Omega, v2, v3;
    unsigned int Pmax;
} Fac;

static int is_prime_trial(unsigned int n) {
    if (n < 2) return 0;
    if (n % 2 == 0) return n == 2;
    if (n % 3 == 0) return n == 3;
    for (unsigned int d = 5; d * d <= n; d += 6) {
        if (n % d == 0) return 0;
        if (n % (d + 2) == 0) return 0;
    }
    return 1;
}

static Fac factor_trial(unsigned int x_in) {
    Fac f;
    f.omega = f.Omega = f.v2 = f.v3 = 0;
    f.Pmax = 1;
    unsigned int x = x_in;
    for (unsigned int q = 2; q * q <= x; q++) {
        if (x % q != 0) continue;
        int e = 0;
        while (x % q == 0) { x /= q; e++; }
        f.omega++;
        f.Omega += e;
        if (q == 2) f.v2 = e;
        if (q == 3) f.v3 = e;
        f.Pmax = q;
    }
    if (x > 1) {
        f.omega++;
        f.Omega++;
        if (x == 2) f.v2++;
        if (x == 3) f.v3++;
        f.Pmax = x;
    }
    return f;
}

static unsigned int gcd_u(unsigned int a, unsigned int b) {
    while (b) { unsigned int t = a % b; a = b; b = t; }
    return a;
}

int main(void) {
    long long npr = 0, ok24 = 0, one3 = 0, one4 = 0, bothc = 0, g2 = 0;
    long long twins = 0, twins6 = 0;
    long long v2cnt[7] = {0, 0, 0, 0, 0, 0, 0};

    for (unsigned int p = 5; p + 1 <= LIMIT; p++) {
        if (!is_prime_trial(p)) continue;
        npr++;
        Fac a = factor_trial(p - 1);
        Fac b = factor_trial(p + 1);

        if (!is_prime_trial(p - 1) && !is_prime_trial(p + 1)) bothc++;
        if (((unsigned long long)(p - 1) * (p + 1)) % 24 == 0) ok24++;
        if ((a.v3 > 0) != (b.v3 > 0)) one3++;
        if ((a.v2 >= 2) != (b.v2 >= 2)) one4++;
        if (gcd_u(p - 1, p + 1) == 2) g2++;

        unsigned int mx = a.v2 > b.v2 ? a.v2 : b.v2;
        if (mx > 6) mx = 6;
        if (mx >= 2) v2cnt[mx]++;

        if (p + 2 <= LIMIT && is_prime_trial(p + 2)) {
            twins++;
            if ((p + 1) % 6 == 0) twins6++;
        }
    }

    if (ok24 != npr || one3 != npr || one4 != npr || bothc != npr || g2 != npr) {
        fprintf(stderr, "FAIL invariantes: npr=%lld ok24=%lld one3=%lld one4=%lld bothc=%lld g2=%lld\n",
                npr, ok24, one3, one4, bothc, g2);
        return 1;
    }
    if (twins != twins6) {
        fprintf(stderr, "FAIL gemelos: twins=%lld midpoint_div6=%lld\n", twins, twins6);
        return 1;
    }
    printf("[PASS] invariantes p±1 para %lld primos en [5,%d].\n", npr, LIMIT);

    double maxerr = 0.0;
    for (int k = 2; k <= 6; k++) {
        double obs = (double)v2cnt[k] / (double)npr;
        double theo = (k < 6) ? pow(0.5, k - 1) : 0.0625;
        double err = fabs(obs - theo);
        if (err > maxerr) maxerr = err;
        printf("       v2_max=%d: obs=%.5f teoria=%.5f\n", k, obs, theo);
    }
    if (maxerr > 0.01) {
        fprintf(stderr, "FAIL ley 2-ádica: error máximo %.5f > 0.01\n", maxerr);
        return 1;
    }
    printf("[PASS] ley 2-ádica geométrica, error máximo %.5f.\n", maxerr);
    printf("[PASS] gemelos: %lld, punto medio divisible por 6: %lld.\n", twins, twins6);

    /* Contrastar data/neighbor_examples.csv con la factorización recalculada. */
    FILE *f = fopen("data/neighbor_examples.csv", "r");
    if (!f) {
        fprintf(stderr, "FAIL: no se pudo abrir data/neighbor_examples.csv\n");
        return 1;
    }
    char line[512];
    if (!fgets(line, sizeof(line), f)) { fclose(f); return 1; }
    int rows = 0;
    while (fgets(line, sizeof(line), f)) {
        unsigned int p, pm, pp, Pmax_m, Pmax_p;
        int om_m, Om_m, v2_m, v3_m, om_p, Om_p, v2_p, v3_p;
        int nf = sscanf(line, "%u,%u,%u,%d,%d,%u,%d,%d,%d,%d,%u,%d,%d",
                        &p, &pm, &pp, &om_m, &Om_m, &Pmax_m, &v2_m, &v3_m,
                        &om_p, &Om_p, &Pmax_p, &v2_p, &v3_p);
        if (nf != 13) {
            fprintf(stderr, "FAIL: fila CSV mal formada (%d campos)\n", nf);
            fclose(f);
            return 1;
        }
        if (!is_prime_trial(p) || pm != p - 1 || pp != p + 1) {
            fprintf(stderr, "FAIL: fila CSV inconsistente en p=%u\n", p);
            fclose(f);
            return 1;
        }
        Fac a = factor_trial(pm), b = factor_trial(pp);
        if (a.omega != om_m || a.Omega != Om_m || a.Pmax != Pmax_m || a.v2 != v2_m || a.v3 != v3_m ||
            b.omega != om_p || b.Omega != Om_p || b.Pmax != Pmax_p || b.v2 != v2_p || b.v3 != v3_p) {
            fprintf(stderr, "FAIL: factorización CSV no coincide en p=%u\n", p);
            fclose(f);
            return 1;
        }
        rows++;
    }
    fclose(f);
    if (rows < 500) {
        fprintf(stderr, "FAIL: se esperaban 500 ejemplos, hay %d\n", rows);
        return 1;
    }
    printf("[PASS] neighbor_examples.csv: %d filas contrastadas con factorización recalculada.\n", rows);

    /* Verificar coherencia física/estadística de data/neighbor_ml_results.csv. */
    FILE *fm = fopen("data/neighbor_ml_results.csv", "r");
    if (!fm) {
        fprintf(stderr, "FAIL: no se pudo abrir data/neighbor_ml_results.csv\n");
        return 1;
    }
    if (!fgets(line, sizeof(line), fm)) { fclose(fm); return 1; }
    double auc_sieve = -1.0, auc_ctrl = -1.0, mi_bits = -1.0;
    while (fgets(line, sizeof(line), fm)) {
        char key[128];
        double val = 0.0;
        if (sscanf(line, "%127[^,],%lf", key, &val) == 2) {
            if (strcmp(key, "auc_sieve_walls") == 0) auc_sieve = val;
            else if (strcmp(key, "auc_shuffled_control_mean") == 0) auc_ctrl = val;
            else if (strcmp(key, "mutual_info_bits_score_label") == 0) mi_bits = val;
        }
    }
    fclose(fm);
    if (!(auc_sieve > 0.55 && auc_sieve < 0.65)) {
        fprintf(stderr, "FAIL: auc_sieve_walls=%.6f fuera de rango\n", auc_sieve);
        return 1;
    }
    if (!(auc_ctrl > 0.45 && auc_ctrl < 0.55)) {
        fprintf(stderr, "FAIL: auc_shuffled_control_mean=%.6f fuera de rango\n", auc_ctrl);
        return 1;
    }
    if (!(mi_bits > 0.0 && mi_bits < 0.1)) {
        fprintf(stderr, "FAIL: mutual_info_bits_score_label=%.6f fuera de rango (debe ser <= H(Y) < 1)\n", mi_bits);
        return 1;
    }
    printf("[PASS] neighbor_ml_results.csv: AUC=%.4f, ctrl=%.4f, MI=%.6f bits.\n", auc_sieve, auc_ctrl, mi_bits);

    /* Verificar monotonicidad de la densidad de primos en data/neighbor_smallprime.csv. */
    FILE *fs = fopen("data/neighbor_smallprime.csv", "r");
    if (!fs) {
        fprintf(stderr, "FAIL: no se pudo abrir data/neighbor_smallprime.csv\n");
        return 1;
    }
    if (!fgets(line, sizeof(line), fs)) { fclose(fs); return 1; }
    double prev_dens = -1.0;
    int srows = 0;
    while (fgets(line, sizeof(line), fs)) {
        int sc;
        long long comp, pr, tot;
        double dens;
        if (sscanf(line, "%d,%lld,%lld,%lld,%lf", &sc, &comp, &pr, &tot, &dens) == 5) {
            if (tot >= 100 && dens <= prev_dens) {
                fprintf(stderr, "FAIL: densidad no creciente en score=%d (%.6f <= %.6f)\n", sc, dens, prev_dens);
                fclose(fs);
                return 1;
            }
            if (tot >= 100) prev_dens = dens;
            srows++;
        }
    }
    fclose(fs);
    if (srows < 6) {
        fprintf(stderr, "FAIL: pocas filas en neighbor_smallprime.csv (%d)\n", srows);
        return 1;
    }
    printf("[PASS] neighbor_smallprime.csv: densidad estrictamente creciente en %d niveles.\n", srows);
    return 0;
}
