#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846264338327950288
#endif

static double theta_asymp(double t) {
    double x = t / (2.0 * M_PI);
    return (t * 0.5) * log(x) - (t * 0.5) - (M_PI / 8.0)
         + 1.0 / (48.0 * t)
         + 7.0 / (5760.0 * t * t * t)
         + 31.0 / (80640.0 * t * t * t * t * t);
}

// High-precision Z(t) via Euler-Maclaurin for t < 100
static double Z_em(double t) {
    const int M = 40;
    double complex s = 0.5 + I * t;
    double complex sum = 0.0;
    for (int n = 1; n < M; n++) {
        sum += cpow((double)n, -s);
    }
    double complex M_ms = cpow((double)M, -s);
    sum += (M * M_ms) / (s - 1.0) + 0.5 * M_ms;

    // Bernoulli numbers B_{2k} / (2k)!
    static const double B2k_over_fact[6] = {
        1.0 / 12.0,               // B2 / 2!
        -1.0 / 720.0,             // B4 / 4!
        1.0 / 30240.0,            // B6 / 6!
        -1.0 / 1209600.0,         // B8 / 8!
        1.0 / 47900160.0,         // B10 / 10!
        -691.0 / 1307674368000.0  // B12 / 12!
    };

    double complex prod = s;
    double complex M_pow = M_ms / (double)M; // M^{-(s+1)}
    for (int k = 0; k < 6; k++) {
        sum += B2k_over_fact[k] * prod * M_pow;
        double a = (double)(2 * k + 1);
        double b = (double)(2 * k + 2);
        prod *= (s + a) * (s + b);
        M_pow /= (double)(M * M);
    }

    double th = theta_asymp(t);
    double complex z = cexp(I * th) * sum;
    return creal(z);
}

static double psi_rs(double p) {
    double c = cos(2.0 * M_PI * p);
    if (fabs(c) > 1e-6) {
        return cos(2.0 * M_PI * (p * p - p - 1.0 / 16.0)) / c;
    }
    double h = 1e-5;
    double p1 = p - h, p2 = p + h;
    double v1 = cos(2.0 * M_PI * (p1 * p1 - p1 - 1.0 / 16.0)) / cos(2.0 * M_PI * p1);
    double v2 = cos(2.0 * M_PI * (p2 * p2 - p2 - 1.0 / 16.0)) / cos(2.0 * M_PI * p2);
    return 0.5 * (v1 + v2);
}

static double psi_d3(double p) {
    double h = 1e-3;
    return (psi_rs(p + 2*h) - 2.0*psi_rs(p + h) + 2.0*psi_rs(p - h) - psi_rs(p - 2*h)) / (2.0 * h * h * h);
}

static double Z_rs(double t) {
    if (t < 100.0) return Z_em(t);
    double a = sqrt(t / (2.0 * M_PI));
    int N = (int)floor(a);
    double p = a - (double)N;
    double th = theta_asymp(t);
    double sum = 0.0;
    for (int n = 1; n <= N; n++) {
        sum += cos(th - t * log((double)n)) / sqrt((double)n);
    }
    sum *= 2.0;

    double sign = (N % 2 == 1) ? 1.0 : -1.0;
    double a_m12 = pow(t / (2.0 * M_PI), -0.25);
    double c0 = psi_rs(p);
    double c1 = -(1.0 / (96.0 * M_PI * M_PI)) * psi_d3(p);
    double R = sign * a_m12 * (c0 + c1 * pow(t / (2.0 * M_PI), -0.5));
    return sum + R;
}

static double bisect_zero(double a, double b, double fa) {
    for (int i = 0; i < 56; i++) {
        double m = 0.5 * (a + b);
        double fm = Z_rs(m);
        if (fm == 0.0) return m;
        if ((fa > 0.0 && fm > 0.0) || (fa < 0.0 && fm < 0.0)) {
            a = m;
            fa = fm;
        } else {
            b = m;
        }
    }
    return 0.5 * (a + b);
}

int main(void) {
    const double known10[10] = {
        14.134725141734693790,
        21.022039638771554993,
        25.010857580145688763,
        30.424876125859513210,
        32.935061587739189691,
        37.586178158825671257,
        40.918719012147495187,
        43.327073280914999519,
        48.005150881167159727,
        49.773832477672302181
    };

    double *zeros = (double*)malloc(20000 * sizeof(double));
    int count = 0;

    double t = 13.5;
    double dt = 0.02;
    double prev_t = t;
    double prev_z = Z_rs(t);

    while (t < 10000.0) {
        t += dt;
        double z = Z_rs(t);
        if ((prev_z > 0.0 && z < 0.0) || (prev_z < 0.0 && z > 0.0) || z == 0.0) {
            double root = (z == 0.0) ? t : bisect_zero(prev_t, t, prev_z);
            if (count < 20000) zeros[count++] = root;
        }
        prev_t = t;
        prev_z = z;
    }

    double max_err10 = 0.0;
    for (int i = 0; i < 10; i++) {
        double err = fabs(zeros[i] - known10[i]);
        if (err > max_err10) max_err10 = err;
    }

    int c300 = 0, c1000 = 0;
    for (int i = 0; i < count; i++) {
        if (zeros[i] <= 300.0) c300++;
        if (zeros[i] <= 1000.0) c1000++;
    }

    double T = 10000.0;
    double N_est = (T / (2.0 * M_PI)) * (log(T / (2.0 * M_PI)) - 1.0) + 0.875;

    printf("Total zeros in [13.5, 10000]: %d (N_est = %.2f)\n", count, N_est);
    printf("Zeros <= 300: %d, Zeros <= 1000: %d\n", c300, c1000);
    printf("Max error vs first 10 exact zeros: %.6e\n", max_err10);
    printf("First 5: %.10f, %.10f, %.10f, %.10f, %.10f\n", zeros[0], zeros[1], zeros[2], zeros[3], zeros[4]);
    printf("Last 3:  %.10f, %.10f, %.10f\n", zeros[count-3], zeros[count-2], zeros[count-1]);

    const char *out_path = "data/zeros_10000.txt";
    FILE *f = fopen(out_path, "w");
    if (f) {
        for (int i = 0; i < count; i++) {
            fprintf(f, "%.12f\n", zeros[i]);
        }
        fclose(f);
        printf("Saved %s (%d zeros).\n", out_path, count);
    } else {
        printf("Failed to open %s\n", out_path);
    }

    free(zeros);
    return 0;
}

