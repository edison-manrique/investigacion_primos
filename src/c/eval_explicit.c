#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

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
        if (mu != 0) {
            sum += ((double)mu / (double)n) * li(xn);
        }
    }
    return sum;
}

static double explicitCorr(double t, double sq, const double *zeros, int nc, int include_2nd) {
    double corr = 0.0;
    double sq_x = sqrt(exp(t));
    double x14 = sqrt(sq_x);
    for (int j = 0; j < nc; j++) {
        double g = zeros[j];
        double denom = 0.25 + g * g;
        double gt = g * t;
        double c = cos(gt);
        double s = sin(gt);
        corr += sq * (c + 2.0 * g * s) / denom;

        if (include_2nd) {
            double d2 = denom * denom;
            double re_r2 = (0.25 - g * g) / d2;
            double im_r2 = -g / d2;
            double term_2a = 2.0 * (sq_x / (t * t)) * (c * re_r2 - s * im_r2);
            double c2 = cos(0.5 * gt);
            double s2 = sin(0.5 * gt);
            double term_n2 = -(x14 / t) * (c2 + 2.0 * g * s2) / denom;
            corr += term_2a + term_n2;
        }
    }
    return corr;
}

int main(void) {
    // 1. Load zeros_10000.txt
    FILE *fz = fopen("data/zeros_10000.txt", "r");
    if (!fz) { printf("Cannot open data/zeros_10000.txt\n"); return 1; }
    double *zeros = (double*)malloc(20000 * sizeof(double));
    int n_zeros = 0;
    while (n_zeros < 20000 && fscanf(fz, "%lf", &zeros[n_zeros]) == 1) {
        n_zeros++;
    }
    fclose(fz);
    printf("Loaded %d zeros.\n", n_zeros);

    // 2. Load riemann_points.csv
    FILE *fp = fopen("data/riemann_points.csv", "r");
    if (!fp) { printf("Cannot open data/riemann_points.csv\n"); return 1; }

    double *t_arr = (double*)malloc(3000 * sizeof(double));
    double *x_arr = (double*)malloc(3000 * sizeof(double));
    double *pi_arr = (double*)malloc(3000 * sizeof(double));
    double *r_arr = (double*)malloc(3000 * sizeof(double));
    int m = 0;
    char line[512];
    if (!fgets(line, sizeof(line), fp)) { fclose(fp); return 1; } // skip header
    while (fgets(line, sizeof(line), fp)) {
        double tv, xv, piv, liv, rv;
        if (sscanf(line, "%lf,%lf,%lf,%lf,%lf", &tv, &xv, &piv, &liv, &rv) == 5) {
            t_arr[m] = tv;
            x_arr[m] = xv;
            pi_arr[m] = piv;
            r_arr[m] = rv;
            m++;
        }
    }
    fclose(fp);
    printf("Loaded %d points from riemann_points.csv.\n\n", m);

    // 3. Convergence table
    const int counts[] = {0, 32, 64, 138, 300, 649, 1000, 2500, 5000, n_zeros};
    int n_counts = sizeof(counts) / sizeof(counts[0]);

    printf("N_zeros | RMSE      | MaxAbs    | MAE\n");
    printf("--------+-----------+-----------+----------\n");

    FILE *fout = fopen("data/residuals_10142.csv", "w");
    fprintf(fout, "t,x,pi,R,est_10142,err_10142,norm_err_10142\n");

    for (int ci = 0; ci < n_counts; ci++) {
        int nc = counts[ci];
        double sse = 0.0, sae = 0.0, max_e = 0.0;
        for (int i = 0; i < m; i++) {
            double t = t_arr[i], x = x_arr[i], pi_v = pi_arr[i], r_v = r_arr[i];
            double sq = sqrt(x) / t;
            double corr = explicitCorr(t, sq, zeros, nc, 0);
            double est = r_v - corr;
            double e = pi_v - est;
            double ae = fabs(e);
            sse += e * e;
            sae += ae;
            if (ae > max_e) max_e = ae;

            if (nc == n_zeros) {
                fprintf(fout, "%.12f,%.0f,%.0f,%.10f,%.10f,%.10f,%.10f\n",
                        t, x, pi_v, r_v, est, e, e / sq);
            }
        }
        printf("%7d | %9.4f | %9.4f | %8.4f\n", nc, sqrt(sse / m), max_e, sae / m);
    }
    fclose(fout);

    // 4. Test 2nd-order + n=2 terms
    {
        double sse2 = 0.0, max2 = 0.0;
        for (int i = 0; i < m; i++) {
            double t = t_arr[i], x = x_arr[i];
            double sq = sqrt(x) / t;
            double est = r_arr[i] - explicitCorr(t, sq, zeros, n_zeros, 1);
            double e = pi_arr[i] - est;
            sse2 += e * e;
            if (fabs(e) > max2) max2 = fabs(e);
        }
        printf("\nWith 2nd-order + n=2 terms (N=%d): RMSE = %.4f, MaxAbs = %.4f\n\n",
               n_zeros, sqrt(sse2 / m), max2);
    }

    // 5. Powers of 10 from 10^3 to 10^10 (exact pi(x) from emcp prime_count)
    const double pow_x[8] = {1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10};
    const double pow_pi[8] = {168, 1229, 9592, 78498, 664579, 5761455, 50847534, 455052511};
    double li2 = li(2.0);

    printf("x       | pi(x)       | err(Li)    | err(R)     | err(R+649) | err(R+10142) | rel_err(10142)\n");
    printf("--------+-------------+------------+------------+------------+--------------+---------------\n");
    for (int i = 0; i < 8; i++) {
        double x = pow_x[i];
        double pi_v = pow_pi[i];
        double t = log(x);
        double sq = sqrt(x) / t;
        double li_v = li(x) - li2;
        double r_v = riemannR(x);
        double est649 = r_v - explicitCorr(t, sq, zeros, 649, 0);
        double est10k = r_v - explicitCorr(t, sq, zeros, n_zeros, 0);
        double err10k = pi_v - est10k;
        printf("10^%-4d | %11.0f | %10.3f | %10.3f | %10.3f | %12.3f | %.3e\n",
               i + 3, pi_v, pi_v - li_v, pi_v - r_v, pi_v - est649, err10k, fabs(err10k) / pi_v);
    }

    free(zeros); free(t_arr); free(x_arr); free(pi_arr); free(r_arr);
    return 0;
}

