#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>

/*
 * High-performance general-dimension kissing-number optimization kernels.
 * Points are rows of pts[n * D] (normalized internally onto S^{D-1}).
 *
 * Kernels:
 *   1. kiss_energy_grad:    Hinge penalty E = sum_{i<j} max(0, <xi,xj> - c)^2
 *   2. kiss_smoothmax_grad: Numerically stable log-sum-exp smooth minimax
 *                           (1/beta) * log sum_{i<j} exp(beta * (<xi,xj> - mx)) + mx
 *   3. kiss_maxip_ld:       80-bit long double max inner product and penalty
 *   4. kiss_polish_ld:      80-bit long double Barzilai-Borwein / projected gradient
 *                           polishing on (S^{D-1})^n
 */

#define MAXT 8

static void set_threads(void) {
    int np = omp_get_num_procs();
    omp_set_num_threads(MAXT < np ? MAXT : np);
}

double kiss_energy_grad(int n, int D, const double *pts, double c, double *grad) {
    set_threads();
    double *x = (double *)malloc((size_t)n * D * sizeof(double));
    double *inv = (double *)malloc((size_t)n * sizeof(double));
    double *g = grad ? (double *)calloc((size_t)n * D, sizeof(double)) : NULL;
    if (!x || !inv || (grad && !g)) {
        free(x); free(inv); free(g);
        return NAN;
    }

    for (int i = 0; i < n; i++) {
        double r2 = 0.0;
        for (int k = 0; k < D; k++) {
            double v = pts[i * D + k];
            r2 += v * v;
        }
        double ir = (r2 > 0.0) ? (1.0 / sqrt(r2)) : 0.0;
        inv[i] = ir;
        for (int k = 0; k < D; k++) {
            x[i * D + k] = pts[i * D + k] * ir;
        }
    }

    long double E = 0.0L;
    #pragma omp parallel
    {
        double *gp = grad ? (double *)calloc((size_t)n * D, sizeof(double)) : NULL;
        long double e_priv = 0.0L;

        #pragma omp for schedule(dynamic, 8)
        for (int i = 0; i < n; i++) {
            const double *xi = x + (size_t)i * D;
            for (int j = i + 1; j < n; j++) {
                const double *xj = x + (size_t)j * D;
                double s = 0.0;
                for (int k = 0; k < D; k++) {
                    s += xi[k] * xj[k];
                }
                double v = s - c;
                if (v > 0.0) {
                    e_priv += (long double)v * (long double)v;
                    if (gp) {
                        double f = 2.0 * v;
                        double *gi = gp + (size_t)i * D;
                        double *gj = gp + (size_t)j * D;
                        for (int k = 0; k < D; k++) {
                            gi[k] += f * xj[k];
                            gj[k] += f * xi[k];
                        }
                    }
                }
            }
        }

        #pragma omp critical
        {
            E += e_priv;
            if (g && gp) {
                for (size_t t = 0; t < (size_t)n * D; t++) {
                    g[t] += gp[t];
                }
            }
        }
        free(gp);
    }

    if (grad && g) {
        for (int i = 0; i < n; i++) {
            double dot = 0.0;
            for (int k = 0; k < D; k++) {
                dot += g[i * D + k] * x[i * D + k];
            }
            double ir = inv[i];
            for (int k = 0; k < D; k++) {
                grad[i * D + k] = (g[i * D + k] - dot * x[i * D + k]) * ir;
            }
        }
    }

    free(x);
    free(inv);
    free(g);
    return (double)E;
}

double kiss_smoothmax_grad(int n, int D, const double *pts, double beta, double *grad) {
    set_threads();
    double *x = (double *)malloc((size_t)n * D * sizeof(double));
    double *inv = (double *)malloc((size_t)n * sizeof(double));
    double *g = grad ? (double *)calloc((size_t)n * D, sizeof(double)) : NULL;
    if (!x || !inv || (grad && !g)) {
        free(x); free(inv); free(g);
        return NAN;
    }

    for (int i = 0; i < n; i++) {
        double r2 = 0.0;
        for (int k = 0; k < D; k++) {
            double v = pts[i * D + k];
            r2 += v * v;
        }
        double ir = (r2 > 0.0) ? (1.0 / sqrt(r2)) : 0.0;
        inv[i] = ir;
        for (int k = 0; k < D; k++) {
            x[i * D + k] = pts[i * D + k] * ir;
        }
    }

    /* First pass: find max inner product for numerical stability */
    double mx = -2.0;
    #pragma omp parallel
    {
        double mx_priv = -2.0;
        #pragma omp for schedule(dynamic, 8)
        for (int i = 0; i < n; i++) {
            const double *xi = x + (size_t)i * D;
            for (int j = i + 1; j < n; j++) {
                const double *xj = x + (size_t)j * D;
                double s = 0.0;
                for (int k = 0; k < D; k++) s += xi[k] * xj[k];
                if (s > mx_priv) mx_priv = s;
            }
        }
        #pragma omp critical
        {
            if (mx_priv > mx) mx = mx_priv;
        }
    }

    long double Z = 0.0L;
    #pragma omp parallel
    {
        double *gp = grad ? (double *)calloc((size_t)n * D, sizeof(double)) : NULL;
        long double z_priv = 0.0L;

        #pragma omp for schedule(dynamic, 8)
        for (int i = 0; i < n; i++) {
            const double *xi = x + (size_t)i * D;
            for (int j = i + 1; j < n; j++) {
                const double *xj = x + (size_t)j * D;
                double s = 0.0;
                for (int k = 0; k < D; k++) s += xi[k] * xj[k];
                double d = beta * (s - mx);
                double w = (d > -700.0) ? exp(d) : 0.0;
                z_priv += (long double)w;
                if (gp && w > 0.0) {
                    double *gi = gp + (size_t)i * D;
                    double *gj = gp + (size_t)j * D;
                    for (int k = 0; k < D; k++) {
                        gi[k] += w * xj[k];
                        gj[k] += w * xi[k];
                    }
                }
            }
        }

        #pragma omp critical
        {
            Z += z_priv;
            if (g && gp) {
                for (size_t t = 0; t < (size_t)n * D; t++) {
                    g[t] += gp[t];
                }
            }
        }
        free(gp);
    }

    double Z_d = (double)Z;
    if (grad && g && Z_d > 0.0) {
        for (int i = 0; i < n; i++) {
            double dot = 0.0;
            for (int k = 0; k < D; k++) {
                dot += g[i * D + k] * x[i * D + k];
            }
            double scale = inv[i] / Z_d;
            for (int k = 0; k < D; k++) {
                grad[i * D + k] = (g[i * D + k] - dot * x[i * D + k]) * scale;
            }
        }
    }

    free(x);
    free(inv);
    free(g);
    return mx + log((double)Z) / beta;
}

long double kiss_maxip_ld(int n, int D, const double *pts, long double *energy, double c) {
    long double *x = (long double *)malloc((size_t)n * D * sizeof(long double));
    long double mx = -2.0L, E = 0.0L;
    if (!x) return 2.0L;

    for (int i = 0; i < n; i++) {
        long double r2 = 0.0L;
        for (int k = 0; k < D; k++) {
            long double v = (long double)pts[i * D + k];
            r2 += v * v;
        }
        long double ir = 1.0L / sqrtl(r2);
        for (int k = 0; k < D; k++) {
            x[i * D + k] = (long double)pts[i * D + k] * ir;
        }
    }

    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
            long double s = 0.0L;
            for (int k = 0; k < D; k++) {
                s += x[i * D + k] * x[j * D + k];
            }
            if (s > mx) mx = s;
            long double v = s - (long double)c;
            if (v > 0.0L) E += v * v;
        }
    }

    free(x);
    if (energy) *energy = E;
    return mx;
}

/*
 * 80-bit long double projected gradient / momentum polishing on (S^{D-1})^n.
 * Minimizes E = sum_{i<j} max(0, <xi, xj> - c)^2 in long double precision.
 * Returns final max inner product as double.
 */
double kiss_polish_ld(int n, int D, double *pts, double c, int max_iters, double tol) {
    set_threads();
    size_t sz = (size_t)n * D;
    long double *x = (long double *)malloc(sz * sizeof(long double));
    long double *g = (long double *)malloc(sz * sizeof(long double));
    long double *vel = (long double *)calloc(sz, sizeof(long double));
    if (!x || !g || !vel) {
        free(x); free(g); free(vel);
        return 2.0;
    }

    for (int i = 0; i < n; i++) {
        long double r2 = 0.0L;
        for (int k = 0; k < D; k++) {
            long double v = (long double)pts[i * D + k];
            r2 += v * v;
        }
        long double ir = 1.0L / sqrtl(r2);
        for (int k = 0; k < D; k++) {
            x[i * D + k] = (long double)pts[i * D + k] * ir;
        }
    }

    long double c_ld = (long double)c;
    long double lr = 0.05L;
    long double mom = 0.9L;
    long double mx = 2.0L;

    for (int it = 0; it < max_iters; it++) {
        memset(g, 0, sz * sizeof(long double));
        mx = -2.0L;
        long double E = 0.0L;

        #pragma omp parallel
        {
            long double *gp = (long double *)calloc(sz, sizeof(long double));
            long double e_priv = 0.0L;
            long double mx_priv = -2.0L;

            #pragma omp for schedule(dynamic, 8)
            for (int i = 0; i < n; i++) {
                const long double *xi = x + (size_t)i * D;
                for (int j = i + 1; j < n; j++) {
                    const long double *xj = x + (size_t)j * D;
                    long double s = 0.0L;
                    for (int k = 0; k < D; k++) s += xi[k] * xj[k];
                    if (s > mx_priv) mx_priv = s;
                    long double v = s - c_ld;
                    if (v > 0.0L) {
                        e_priv += v * v;
                        long double f = 2.0L * v;
                        long double *gi = gp + (size_t)i * D;
                        long double *gj = gp + (size_t)j * D;
                        for (int k = 0; k < D; k++) {
                            gi[k] += f * xj[k];
                            gj[k] += f * xi[k];
                        }
                    }
                }
            }

            #pragma omp critical
            {
                E += e_priv;
                if (mx_priv > mx) mx = mx_priv;
                for (size_t t = 0; t < sz; t++) g[t] += gp[t];
            }
            free(gp);
        }

        if (mx <= c_ld + (long double)tol || E == 0.0L) {
            break;
        }

        /* Project gradient to tangent space & update with Nesterov/momentum */
        long double gnorm2 = 0.0L;
        for (int i = 0; i < n; i++) {
            long double dot = 0.0L;
            for (int k = 0; k < D; k++) dot += g[i * D + k] * x[i * D + k];
            for (int k = 0; k < D; k++) {
                long double gt = g[i * D + k] - dot * x[i * D + k];
                g[i * D + k] = gt;
                gnorm2 += gt * gt;
            }
        }
        if (gnorm2 < 1e-32L) break;

        for (size_t t = 0; t < sz; t++) {
            vel[t] = mom * vel[t] - lr * g[t];
            x[t] += vel[t];
        }

        /* Re-normalize onto S^{D-1} */
        for (int i = 0; i < n; i++) {
            long double r2 = 0.0L;
            for (int k = 0; k < D; k++) r2 += x[i * D + k] * x[i * D + k];
            long double ir = 1.0L / sqrtl(r2);
            for (int k = 0; k < D; k++) x[i * D + k] *= ir;
        }
    }

    for (size_t t = 0; t < sz; t++) {
        pts[t] = (double)x[t];
    }

    free(x);
    free(g);
    free(vel);
    return (double)mx;
}
