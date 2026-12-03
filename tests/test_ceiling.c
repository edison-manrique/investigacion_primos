/*
 * test_ceiling.c — Regresión de la Fase 5.
 *
 * Comprueba que los agregados de data/wall_ceiling_global.csv y
 * data/wall_ceiling_qgain.csv mantienen las invariantes del experimento:
 *   - el AUC de los muros se satura en ~0.584;
 *   - la criba directa llega a ~1;
 *   - q=5 domina la ganancia KL y q<=47 concentra >99%.
 *
 * Uso:
 *   gcc -O3 -Wall -Wextra -Werror tests/test_ceiling.c -lm -o test_ceiling
 *   ./test_ceiling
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
    FILE *f = fopen("data/wall_ceiling_global.csv", "r");
    if (!f) return fail("no se pudo abrir data/wall_ceiling_global.csv");

    char line[1024];
    if (!fgets(line, sizeof(line), f)) { fclose(f); return fail("global vacío"); }

    int rows = 0;
    unsigned first_q = 0, last_q = 0;
    long ncand0 = 0, npos0 = 0, nneg0 = 0;
    double first_auc = 0.0, last_auc = 0.0, auc47 = 0.0, last_direct = 0.0;
    int saw47 = 0;

    while (fgets(line, sizeof(line), f)) {
        unsigned q;
        long ncand, npos, nneg;
        double auc_llr, auc_direct;
        if (sscanf(line, "%u,%ld,%ld,%ld,%lf,%lf",
                   &q, &ncand, &npos, &nneg, &auc_llr, &auc_direct) != 6) {
            continue;
        }
        if (rows == 0) {
            first_q = q;
            first_auc = auc_llr;
            ncand0 = ncand;
            npos0 = npos;
            nneg0 = nneg;
        }
        if (ncand != ncand0 || npos != npos0 || nneg != nneg0) {
            fclose(f);
            return fail("las filas no comparten la misma población");
        }
        if (ncand != npos + nneg) { fclose(f); return fail("ncand != npos+nneg"); }
        if (auc_llr < 0.55 || auc_llr > 0.60) {
            fclose(f);
            return fail("AUC de muros fuera del rango esperado");
        }
        if (q == 47) { auc47 = auc_llr; saw47 = 1; }
        last_q = q;
        last_auc = auc_llr;
        last_direct = auc_direct;
        rows++;
    }
    fclose(f);

    if (rows != 15) return fail("se esperaban 15 cortes Qmax");
    if (first_q != 5 || last_q != 2903) return fail("cortes primero/último inesperados");
    if (!saw47) return fail("falta el corte Qmax=47");
    if (!(last_auc > first_auc + 0.02)) return fail("el AUC no crece lo suficiente");
    if (!(last_auc - auc47 < 0.001)) return fail("el AUC no se satura tras Qmax=47");
    if (!(last_direct > 0.999)) return fail("la criba directa no llega a ~1");

    f = fopen("data/wall_ceiling_qgain.csv", "r");
    if (!f) return fail("no se pudo abrir data/wall_ceiling_qgain.csv");
    if (!fgets(line, sizeof(line), f)) { fclose(f); return fail("qgain vacío"); }

    double total_kl = 0.0, kl5 = 0.0, kl7 = 0.0, kl_le47 = 0.0;
    int qrows = 0;
    while (fgets(line, sizeof(line), f)) {
        unsigned q;
        double ph, pc, delta, wh, wm, kl;
        if (sscanf(line, "%u,%lf,%lf,%lf,%lf,%lf,%lf",
                   &q, &ph, &pc, &delta, &wh, &wm, &kl) != 7) {
            continue;
        }
        total_kl += kl;
        if (q == 5) kl5 = kl;
        if (q == 7) kl7 = kl;
        if (q <= 47) kl_le47 += kl;
        qrows++;
    }
    fclose(f);

    if (qrows < 400) return fail("faltan filas en qgain");
    if (!(kl5 > kl7 && kl7 > 0.0)) return fail("q=5 debería dominar a q=7");
    if (!(kl5 / total_kl > 0.70 && kl5 / total_kl < 0.75)) {
        return fail("la fracción de q=5 no está en el rango esperado");
    }
    if (!(kl_le47 / total_kl > 0.99)) {
        return fail("q<=47 debería concentrar >99% de la KL");
    }
    if (!(total_kl > 0.05 && total_kl < 0.08)) {
        return fail("KL total fuera del rango esperado");
    }

    printf("[PASS] Fase 5: %d cortes, AUC %.6f -> %.6f, saturación tras q=47.\n",
           rows, first_auc, last_auc);
    printf("       criba directa final=%.6f; KL total=%.6f bits; q=5=%.2f%%; q<=47=%.2f%%.\n",
           last_direct, total_kl, 100.0 * kl5 / total_kl, 100.0 * kl_le47 / total_kl);
    return 0;
}
