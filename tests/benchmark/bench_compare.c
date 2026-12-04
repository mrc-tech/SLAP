/*

gcc -O3 -march=native -I../../ bench_compare.c -lm -o bench.exe

Per i confronti:
gcc -O3 -march=native -I./v0.3 bench_compare.c -lm -o bench_v1.exe
gcc -O3 -march=native -I./v0.4 bench_compare.c -lm -o bench_v2.exe
bench_v1.exe SLAP_v0.3-beta compare_slap.csv
bench_v2.exe SLAP_v0.4-beta compare_slap.csv --append

 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include "SLAP.h"

/* Timer ad alta risoluzione portabile */
#ifdef _WIN32
#include <windows.h>
static double now_sec(void) {
    static LARGE_INTEGER freq = {0};
    LARGE_INTEGER t;
    if (freq.QuadPart == 0) QueryPerformanceFrequency(&freq);
    QueryPerformanceCounter(&t);
    return (double)t.QuadPart / (double)freq.QuadPart;
}
#else
#include <time.h>
static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}
#endif

/* PRNG deterministico (xorshift64*) per riproducibilita' */
static unsigned long long rng_state = 88172645463325252ULL;
static double rand_uniform(void) {
    rng_state ^= rng_state >> 12;
    rng_state ^= rng_state << 25;
    rng_state ^= rng_state >> 27;
    return ((double)((rng_state * 2685821657736338717ULL) >> 11) / (double)(1ULL << 53)) * 2.0 - 1.0;
}

static int cmp_double(const void *a, const void *b) {
    double da = *(const double *)a, db = *(const double *)b;
    return (da > db) - (da < db);
}

static double median(double *arr, int n) {
    qsort(arr, (size_t)n, sizeof(double), cmp_double);
    if (n % 2 == 1) return arr[n / 2];
    return 0.5 * (arr[n / 2 - 1] + arr[n / 2]);
}

/* Genera matrice n x m casuale in [-1, 1] */
static mat *make_random(unsigned int rows, unsigned int cols) {
    mat *M = mat_new(rows, cols);
    unsigned int i;
    for (i = 0; i < rows * cols; i++) M->data[i] = (TYPE)rand_uniform();
    return M;
}

/* Genera matrice SPD n x n: A = B^T * B + n * I (esattamente simmetrica) */
static mat *make_spd(unsigned int n) {
    mat *B = make_random(n, n);
    mat *A = mat_new(n, n);
    unsigned int i, j, k;
    for (i = 0; i < n; i++) {
        for (j = i; j < n; j++) {
            double s = 0.0;
            for (k = 0; k < n; k++) {
                s += (double)B->data[k * n + i] * (double)B->data[k * n + j];
            }
            if (i == j) s += (double)n;
            A->data[i * n + j] = (TYPE)s;
            A->data[j * n + i] = (TYPE)s;
        }
    }
    mat_free(B);
    return A;
}

/* Residuo relativo ||A*x - b||_2 / ||b||_2 */
static double rel_residual(const mat *A, const mat *x, const mat *b) {
    mat *Ax = mat_mul(A, x);
    double num = 0.0, den = 0.0;
    unsigned int i;
    if (!Ax) return -1.0;
    for (i = 0; i < b->n_rows; i++) {
        double diff = (double)Ax->data[i] - (double)b->data[i];
        num += diff * diff;
        den += (double)b->data[i] * (double)b->data[i];
    }
    mat_free(Ax);
    return (den > 0.0) ? sqrt(num / den) : sqrt(num);
}

int main(int argc, char **argv) {
    const unsigned int sizes[] = {10, 25, 50, 100, 150, 200, 300, 400};
    const int n_sizes = (int)(sizeof(sizes) / sizeof(sizes[0]));
    const char *label    = (argc > 1) ? argv[1] : "SLAP";
    const char *out_path = (argc > 2) ? argv[2] : "compare_slap.csv";
    int append           = (argc > 3 && strcmp(argv[3], "--append") == 0);

    FILE *fp = fopen(out_path, append ? "a" : "w");
    if (!fp) { perror("fopen"); return 1; }
    if (!append) {
        fprintf(fp, "lib,op,n,time_ms,rel_err\n");
    }
    int s_idx, r;


    for (s_idx = 0; s_idx < n_sizes; s_idx++) {
        unsigned int n = sizes[s_idx];
        /* Meno ripetizioni per matrici grandi per non attendere troppo */
        int reps = (n <= 50) ? 31 : (n <= 150) ? 11 : 5;
        double *times = (double *)malloc((size_t)reps * sizeof(double));
        double t0, err;

        mat *A   = make_random(n, n);
        mat *B   = make_random(n, n);
        mat *SPD = make_spd(n);
        mat *b   = make_random(n, 1);

        printf("Benchmarking SLAP N=%u (reps=%d)...\n", n, reps);

        /* 1. MATMUL */
        mat_free(mat_mul(A, B)); /* warm-up */
        for (r = 0; r < reps; r++) {
            t0 = now_sec();
            mat *C = mat_mul(A, B);
            times[r] = (now_sec() - t0) * 1e3;
            mat_free(C);
        }
        fprintf(fp, "%s,matmul,%u,%.6f,0.0\n", label, n, median(times, reps));

        /* 2. LUP + SOLVE */
        err = -1.0;
        {
            mat_lup *lu = mat_decomp_lup(A);
            mat *x = mat_solve_lup(lu, b);
            err = rel_residual(A, x, b);
            mat_free(x); mat_lup_free(lu);
        }
        for (r = 0; r < reps; r++) {
            t0 = now_sec();
            mat_lup *lu = mat_decomp_lup(A);
            mat *x = mat_solve_lup(lu, b);
            times[r] = (now_sec() - t0) * 1e3;
            mat_free(x); mat_lup_free(lu);
        }
        fprintf(fp, "%s,lup_solve,%u,%.6f,%.3e\n", label, n, median(times, reps), err);

        /* 3. CHOLESKY + SOLVE */
        err = -1.0;
        {
            mat *L = mat_decomp_Chol(SPD);
            mat *x = mat_solve_chol(L, b);
            err = rel_residual(SPD, x, b);
            mat_free(x); mat_free(L);
        }
        for (r = 0; r < reps; r++) {
            t0 = now_sec();
            mat *L = mat_decomp_Chol(SPD);
            mat *x = mat_solve_chol(L, b);
            times[r] = (now_sec() - t0) * 1e3;
            mat_free(x); mat_free(L);
        }
        fprintf(fp, "%s,chol_solve,%u,%.6f,%.3e\n", label, n, median(times, reps), err);

        /* 4. CONJUGATE GRADIENT */
        err = -1.0;
        {
            mat *x = mat_conjgrad(SPD, b);
            err = rel_residual(SPD, x, b);
            mat_free(x);
        }
        for (r = 0; r < reps; r++) {
            t0 = now_sec();
            mat *x = mat_conjgrad(SPD, b);
            times[r] = (now_sec() - t0) * 1e3;
            mat_free(x);
        }
        fprintf(fp, "%s,cg_solve,%u,%.6f,%.3e\n", label, n, median(times, reps), err);

        /* 5. QR */
        mat_qr_free(mat_decomp_qr(A));
        for (r = 0; r < reps; r++) {
            t0 = now_sec();
            mat_qr *qr = mat_decomp_qr(A);
            times[r] = (now_sec() - t0) * 1e3;
            mat_qr_free(qr);
        }
        fprintf(fp, "%s,qr,%u,%.6f,0.0\n", label, n, median(times, reps));

        /* 6. SVD (limitata a N <= 150 per evitare tempi lunghi con Jacobi) */
        if (n <= 150) {
            int svd_reps = (n <= 50) ? 9 : 3;
            mat_svd *w = mat_decomp_svd(A);
            mat_svd_free(w);
            for (r = 0; r < svd_reps; r++) {
                t0 = now_sec();
                mat_svd *svd = mat_decomp_svd(A);
                times[r] = (now_sec() - t0) * 1e3;
                mat_svd_free(svd);
            }
            fprintf(fp, "%s,svd,%u,%.6f,0.0\n", label, n, median(times, svd_reps));
        }

        free(times);
        mat_free(A); mat_free(B); mat_free(SPD); mat_free(b);
    }

    fclose(fp);
    printf("Salvato compare_slap.csv\n");
    return 0;
}
