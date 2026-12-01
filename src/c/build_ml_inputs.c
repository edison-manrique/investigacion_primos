#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    // 1. Load residuals_10142.csv
    FILE *fr = fopen("data/residuals_10142.csv", "r");
    if (!fr) { printf("Cannot open data/residuals_10142.csv\n"); return 1; }

    double *t_arr = (double*)malloc(2500 * sizeof(double));
    double *norm_e = (double*)malloc(2500 * sizeof(double));
    int m = 0;
    char line[512];
    if (!fgets(line, sizeof(line), fr)) { fclose(fr); return 1; }
    while (fgets(line, sizeof(line), fr)) {
        double tv, xv, piv, rv, estv, ev, nev;
        if (sscanf(line, "%lf,%lf,%lf,%lf,%lf,%lf,%lf", &tv, &xv, &piv, &rv, &estv, &ev, &nev) == 7) {
            t_arr[m] = tv;
            norm_e[m] = nev;
            m++;
        }
    }
    fclose(fr);

    // 2. Load first 32 zeros
    FILE *fz = fopen("data/zeros_10000.txt", "r");
    double zeros[32];
    for (int i = 0; i < 32; i++) {
        if (fscanf(fz, "%lf", &zeros[i]) != 1) { fclose(fz); return 1; }
    }
    fclose(fz);

    // 3. Build basis32_res10k.csv (64 cols + target = 65 cols, with header) for SINDy
    FILE *fb = fopen("data/basis32_res10k.csv", "w");
    for (int j = 0; j < 32; j++) fprintf(fb, "c%d,s%d,", j + 1, j + 1);
    fprintf(fb, "norm_err\n");
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < 32; j++) {
            fprintf(fb, "%.10f,%.10f,", cos(zeros[j] * t_arr[i]), sin(zeros[j] * t_arr[i]));
        }
        fprintf(fb, "%.10f\n", norm_e[i]);
    }
    fclose(fb);

    // 4. Build hankel_res10k.csv (20 rows x 1981 cols, NO header) for DMD / SVD
    int rows = 20, cols = m - rows + 1;
    FILE *fh = fopen("data/hankel_res10k.csv", "w");
    for (int r = 0; r < rows; r++) {
        for (int c = 0; c < cols; c++) {
            fprintf(fh, "%.10f%s", norm_e[r + c], (c + 1 < cols) ? "," : "\n");
        }
    }
    fclose(fh);

    // 5. Build koopman_res10k.csv (1999 rows, 2 cols: e_k, e_{k+1}, NO header) for Koopman
    FILE *fk = fopen("data/koopman_res10k.csv", "w");
    for (int i = 0; i < m - 1; i++) {
        fprintf(fk, "%.10f,%.10f\n", norm_e[i], norm_e[i + 1]);
    }
    fclose(fk);

    // 6. Build truncation_law.csv for SINDy: sqrt(ln(T)/T), rmse
    // From our zeros_10000.txt, let's get T_N for N = 32, 64, 138, 300, 649, 1000, 2500, 5000, 10142
    // Actually let's read all zeros to get exact T_N
    FILE *fz2 = fopen("data/zeros_10000.txt", "r");
    double *all_z = (double*)malloc(11000 * sizeof(double));
    int nz = 0;
    while (nz < 11000 && fscanf(fz2, "%lf", &all_z[nz]) == 1) nz++;
    fclose(fz2);

    const int ns[9] = {32, 64, 138, 300, 649, 1000, 2500, 5000, 10142};
    const double rmses[9] = {19.4830, 17.0362, 13.6766, 10.8142, 7.8222, 7.0261, 5.3746, 4.0790, 3.0790};
    FILE *ft = fopen("data/truncation_law.csv", "w");
    fprintf(ft, "sqrt_lnT_over_T,inv_sqrt_N,rmse\n");
    for (int i = 0; i < 9; i++) {
        double T = all_z[ns[i] - 1];
        fprintf(ft, "%.10f,%.10f,%.4f\n", sqrt(log(T) / T), 1.0 / sqrt((double)ns[i]), rmses[i]);
    }
    fclose(ft);

    // Compute basic stats of norm_e
    double mean = 0.0, var = 0.0;
    for (int i = 0; i < m; i++) mean += norm_e[i];
    mean /= m;
    for (int i = 0; i < m; i++) var += (norm_e[i] - mean) * (norm_e[i] - mean);
    var /= m;
    printf("norm_err_10142: mean=%.6e, std=%.6f (dt=%.10f)\n", mean, sqrt(var), t_arr[1] - t_arr[0]);

    free(all_z); free(t_arr); free(norm_e);
    return 0;
}

