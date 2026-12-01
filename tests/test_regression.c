#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>

static double li(double x) {
    const double gamma_e = 0.57721566490153286061;
    double lx = log(x);
    double sum = gamma_e + log(lx);
    double term = lx;
    for (int k = 1; k <= 80; k++) {
        double add = term / (double)k;
        sum += add;
        if (fabs(add) < 1e-16 * fabs(sum)) break;
        term *= lx / (double)(k + 1);
    }
    return sum;
}

static int mobius(int n) {
    if (n == 1) return 1;
    int m = n, cnt = 0;
    for (int p = 2; p * p <= m; p++) {
        if (m % p == 0) {
            m /= p;
            if (m % p == 0) return 0;
            cnt++;
        }
    }
    if (m > 1) cnt++;
    return (cnt % 2 == 0) ? 1 : -1;
}

static double riemannR(double x) {
    double sum = 0.0;
    for (int n = 1; n <= 100; n++) {
        double xn = pow(x, 1.0 / (double)n);
        if (xn < 1.0001) break;
        int mu = mobius(n);
        if (mu != 0) sum += ((double)mu / (double)n) * li(xn);
    }
    return sum;
}

int main(void) {
    // 1. Verify zeros_10000.txt integrity
    FILE *fz = fopen("data/zeros_10000.txt", "r");
    if (!fz) { fprintf(stderr, "FAIL: cannot open data/zeros_10000.txt\n"); return 1; }
    double *zeros = (double*)malloc(20000 * sizeof(double));
    int nz = 0;
    while (nz < 20000 && fscanf(fz, "%lf", &zeros[nz]) == 1) {
        if (nz > 0 && zeros[nz] <= zeros[nz - 1]) {
            fprintf(stderr, "FAIL: zeros not strictly increasing at index %d\n", nz);
            return 1;
        }
        nz++;
    }
    fclose(fz);

    if (nz != 10142) {
        fprintf(stderr, "FAIL: expected 10142 zeros, got %d\n", nz);
        return 1;
    }

    const double known5[5] = {
        14.1347251417, 21.0220396388, 25.0108575801, 30.4248761259, 32.9350615877
    };
    for (int i = 0; i < 5; i++) {
        if (fabs(zeros[i] - known5[i]) > 1e-9) {
            fprintf(stderr, "FAIL: zero[%d] = %.10f != %.10f\n", i, zeros[i], known5[i]);
            return 1;
        }
    }
    printf("[PASS] zeros_10000.txt: %d zeros, strictly increasing, first 5 < 1e-9 error.\n", nz);

    // 2. Verify RMSE on riemann_points.csv
    FILE *fp = fopen("data/riemann_points.csv", "r");
    if (!fp) { fprintf(stderr, "FAIL: cannot open data/riemann_points.csv\n"); return 1; }
    char line[512];
    if (!fgets(line, sizeof(line), fp)) return 1;

    int m = 0;
    double sse_r = 0.0, sse_10k = 0.0;
    while (fgets(line, sizeof(line), fp)) {
        double tv, xv, piv, liv, rv;
        if (sscanf(line, "%lf,%lf,%lf,%lf,%lf", &tv, &xv, &piv, &liv, &rv) == 5) {
            double sq = sqrt(xv) / tv;
            double corr = 0.0;
            for (int j = 0; j < nz; j++) {
                double g = zeros[j];
                corr += sq * (cos(g * tv) + 2.0 * g * sin(g * tv)) / (0.25 + g * g);
            }
            double e_r = piv - rv;
            double e_10k = piv - (rv - corr);
            sse_r += e_r * e_r;
            sse_10k += e_10k * e_10k;
            m++;
        }
    }
    fclose(fp);

    if (m != 2000) {
        fprintf(stderr, "FAIL: expected 2000 points, got %d\n", m);
        return 1;
    }
    double rmse_r = sqrt(sse_r / m);
    double rmse_10k = sqrt(sse_10k / m);
    if (fabs(rmse_r - 40.2604) > 0.01) {
        fprintf(stderr, "FAIL: RMSE(R) = %.4f, expected ~40.2604\n", rmse_r);
        return 1;
    }
    if (rmse_10k > 3.10) {
        fprintf(stderr, "FAIL: RMSE(R+10142) = %.4f > 3.10\n", rmse_10k);
        return 1;
    }
    printf("[PASS] riemann_points.csv (2000 pts): RMSE(R)=%.4f, RMSE(R+10142)=%.4f <= 3.10.\n", rmse_r, rmse_10k);

    // 3. Verify 10^10 control point
    double x10 = 1e10, pi10 = 455052511.0;
    double t10 = log(x10), sq10 = sqrt(x10) / t10;
    double corr10 = 0.0;
    for (int j = 0; j < nz; j++) {
        double g = zeros[j];
        corr10 += sq10 * (cos(g * t10) + 2.0 * g * sin(g * t10)) / (0.25 + g * g);
    }
    double err10 = fabs(pi10 - (riemannR(x10) - corr10));
    double rel10 = err10 / pi10;
    if (rel10 > 3e-8) {
        fprintf(stderr, "FAIL: rel_err(10^10) = %.3e > 3e-8\n", rel10);
        return 1;
    }
    printf("[PASS] pi(10^10) = 455052511: abs_err=%.3f, rel_err=%.3e <= 3e-8.\n", err10, rel10);

    free(zeros);
    return 0;
}
