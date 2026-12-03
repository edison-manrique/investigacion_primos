/*
 * test_gaps.c — Regresión de la Fase 6 (distancias entre primos hasta 10^9).
 *
 * Verifica:
 *   - data/gap_decades.csv: pi(10^9) = 50 847 534 y g_max = 282.
 *   - data/gap_hl_pairs.csv: coincidencia con R_HL(g) (< 0.005 error).
 *   - data/gap_mod6.csv: transiciones prohibidas 2->2 = 0 y 4->4 = 0.
 *   - data/gap_autocorr.csv: corr_norm estrictamente negativa en lags 1..20.
 *   - data/gap_markov_info.csv: H(g|g_prev) < H(g) e I(g_n; g_{n-1}) en (0, 1) bits.
 *   - data/gap_variance_scale.csv: subdispersión var_t < 1 y tendencia creciente.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static int fail(const char *msg) {
    fprintf(stderr, "[FAIL] %s\n", msg);
    return 1;
}

int main(void) {
    char line[512];

    /* 1. Decades */
    FILE *fd = fopen("data/gap_decades.csv", "r");
    if (!fd) return fail("no se pudo abrir data/gap_decades.csv");
    if (!fgets(line, sizeof(line), fd)) { fclose(fd); return fail("decades vacio"); }
    unsigned long long last_lim = 0, last_pi = 0;
    unsigned last_gmax = 0;
    int drows = 0;
    while (fgets(line, sizeof(line), fd)) {
        unsigned long long lim, pi;
        double mg, lnN, cr;
        unsigned gm, p1, p2;
        if (sscanf(line, "%llu,%llu,%lf,%lf,%u,%u,%u,%lf",
                   &lim, &pi, &mg, &lnN, &gm, &p1, &p2, &cr) == 8) {
            last_lim = lim; last_pi = pi; last_gmax = gm;
            drows++;
        }
    }
    fclose(fd);
    if (drows != 9 || last_lim != 1000000000ULL || last_pi != 50847534ULL || last_gmax != 282u) {
        return fail("gap_decades.csv no coincide con pi(10^9)=50847534, g_max=282");
    }
    printf("[PASS] gap_decades.csv: 9 decadas hasta 10^9, pi=%llu, g_max=%u.\n", last_pi, last_gmax);

    /* 2. Hardy-Littlewood */
    FILE *fh = fopen("data/gap_hl_pairs.csv", "r");
    if (!fh) return fail("no se pudo abrir data/gap_hl_pairs.csv");
    if (!fgets(line, sizeof(line), fh)) { fclose(fh); return fail("hl vacio"); }
    int hrows = 0;
    double max_hl_err = 0.0;
    while (fgets(line, sizeof(line), fh)) {
        unsigned g;
        unsigned long long cc, pc;
        double cr, pr, rhl;
        if (sscanf(line, "%u,%llu,%lf,%llu,%lf,%lf", &g, &cc, &cr, &pc, &pr, &rhl) == 6) {
            double err = fabs(pr - rhl);
            if (err > max_hl_err) max_hl_err = err;
            hrows++;
        }
    }
    fclose(fh);
    if (hrows != 12 || max_hl_err > 0.005) {
        return fail("gap_hl_pairs.csv excede tolerancia frente a R_HL(g)");
    }
    printf("[PASS] gap_hl_pairs.csv: %d gaps, error max vs R_HL = %.6f <= 0.005.\n", hrows, max_hl_err);

    /* 3. Mod 6 */
    FILE *fm6 = fopen("data/gap_mod6.csv", "r");
    if (!fm6) return fail("no se pudo abrir data/gap_mod6.csv");
    if (!fgets(line, sizeof(line), fm6)) { fclose(fm6); return fail("mod6 vacio"); }
    double to22 = -1.0, to44 = -1.0;
    while (fgets(line, sizeof(line), fm6)) {
        int fr; double t0, t2, t4;
        if (sscanf(line, "%d,%lf,%lf,%lf", &fr, &t0, &t2, &t4) == 4) {
            if (fr == 2) to22 = t2;
            if (fr == 4) to44 = t4;
        }
    }
    fclose(fm6);
    if (fabs(to22) > 1e-6 || fabs(to44) > 1e-6) {
        return fail("transiciones prohibidas mod 6 deben ser 0.0000");
    }
    printf("[PASS] gap_mod6.csv: transiciones prohibidas 2->2=0%% y 4->4=0%%.\n");

    /* 4. Normalized autocorrelation */
    FILE *fa = fopen("data/gap_autocorr.csv", "r");
    if (!fa) return fail("no se pudo abrir data/gap_autocorr.csv");
    if (!fgets(line, sizeof(line), fa)) { fclose(fa); return fail("autocorr vacio"); }
    int arows = 0;
    double c1 = 0.0;
    while (fgets(line, sizeof(line), fa)) {
        int lag; double craw, cnorm;
        if (sscanf(line, "%d,%lf,%lf", &lag, &craw, &cnorm) == 3) {
            if (cnorm >= 0.0) { fclose(fa); return fail("corr_norm debe ser negativa en lags 1..20"); }
            if (lag == 1) c1 = cnorm;
            arows++;
        }
    }
    fclose(fa);
    if (arows != 20 || !(c1 < -0.025 && c1 > -0.040)) {
        return fail("gap_autocorr.csv lag 1 o conteo fuera de rango");
    }
    printf("[PASS] gap_autocorr.csv: %d lags, corr_norm(1)=%.6f < 0.\n", arows, c1);

    /* 5. Markov info */
    FILE *fmk = fopen("data/gap_markov_info.csv", "r");
    if (!fmk) return fail("no se pudo abrir data/gap_markov_info.csv");
    if (!fgets(line, sizeof(line), fmk)) { fclose(fmk); return fail("markov vacio"); }
    double hg = -1.0, hgc = -1.0, mig = -1.0;
    while (fgets(line, sizeof(line), fmk)) {
        char k[64]; double v;
        if (sscanf(line, "%63[^,],%lf", k, &v) == 2) {
            if (strcmp(k, "H_gap_bits") == 0) hg = v;
            else if (strcmp(k, "H_gap_cond_prev_bits") == 0) hgc = v;
            else if (strcmp(k, "MI_gap_lag1_bits") == 0) mig = v;
        }
    }
    fclose(fmk);
    if (!(hgc < hg && mig > 0.0 && mig < 1.0)) {
        return fail("gap_markov_info.csv inconsistente");
    }
    printf("[PASS] gap_markov_info.csv: H=%.4f, H|prev=%.4f, I=%.4f bits.\n", hg, hgc, mig);

    /* 6. Variance scaling */
    FILE *fv = fopen("data/gap_variance_scale.csv", "r");
    if (!fv) return fail("no se pudo abrir data/gap_variance_scale.csv");
    if (!fgets(line, sizeof(line), fv)) { fclose(fv); return fail("var vacio"); }
    double vfirst = 0.0, vlast = 0.0;
    int vrows = 0;
    while (fgets(line, sizeof(line), fv)) {
        double p1, p2, mln, iln, mt, vt, sk;
        unsigned long long cnt;
        if (sscanf(line, "%lf,%lf,%llu,%lf,%lf,%lf,%lf,%lf",
                   &p1, &p2, &cnt, &mln, &iln, &mt, &vt, &sk) == 8) {
            if (vrows == 0) vfirst = vt;
            vlast = vt;
            vrows++;
        }
    }
    fclose(fv);
    if (vrows < 10 || !(vlast > vfirst && vlast < 1.0)) {
        return fail("gap_variance_scale.csv no muestra crecimiento subdisperso hacia 1");
    }
    printf("[PASS] gap_variance_scale.csv: var_t %.4f -> %.4f (< 1.0).\n", vfirst, vlast);

    return 0;
}

