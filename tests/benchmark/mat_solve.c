/*
Matrice Simmetrica Definita Positiva (SPD) densa: 
Cholesky (mat_decomp_Chol) — massimo della velocità e massima precisione.

Matrice quadrata generica (caso standard): 
LUP (mat_decomp_lup) — veloce, stabile grazie al pivoting parziale scalato, 
ottimo compromesso generale.

Matrice rettangolare ($m \neq n$) o quasi singolare / rango incompleto: 
SVD (mat_decomp_svd) — è l'unica che non fallisce mai anche quando la matrice è singolare, 
restituendo la soluzione ai minimi quadrati di norma minima.

Matrice di grandi dimensioni molto sparsa (es. $N > 5000$ con pochi elementi non nulli): 
Gradiente Coniugato sparso (matsp_conjgrad), purché ben condizionata o precondizionata.
*/
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>

#include "../../include/SLAP.h"

#define SVD_MAX_N 400

static const char *BENCH_TAG = "SLAP Linear Solvers Benchmark v1.0";

typedef struct {
	unsigned int n;
	unsigned int repeats;
	double t_lup, t_chol, t_qr, t_cg, t_svd;
	double e_lup, e_chol, e_qr, e_cg, e_svd;
} BenchRow;

/* Costruisce una matrice SPD densa n x n con spettro geometrico [1/cond_num, 1] */
static mat* create_spd_benchmark_matrix(unsigned int n, double cond_num)
{
	mat *A = mat_new(n, n);
	mat *v = mat_new(n, 1);
	mat *w = mat_new(n, 1);
	unsigned int r, c, step, max_steps;
	double log_k, norm_sq, beta, dot, gamma;

	if (!A || !v || !w) {
		mat_free(A);
		mat_free(v);
		mat_free(w);
		return NULL;
	}

	log_k = log(cond_num);
	for (r = 0; r < n; r++) {
		double ratio = (n > 1) ? ((double)r / (double)(n - 1)) : 0.0;
		A->data[r * n + r] = (TYPE)exp(-ratio * log_k);
	}

	max_steps = (n < 32) ? n : 32;
	for (step = 0; step < max_steps; step++) {
		norm_sq = 0.0;
		for (r = 0; r < n; r++) {
			double u = ((double)rand() / (double)RAND_MAX) * 2.0 - 1.0;
			v->data[r] = (TYPE)u;
			norm_sq += u * u;
		}
		if (norm_sq < 1e-12) continue;
		beta = 2.0 / norm_sq;

		for (r = 0; r < n; r++) {
			dot = 0.0;
			for (c = 0; c < n; c++) {
				dot += (double)A->data[r * n + c] * (double)v->data[c];
			}
			w->data[r] = (TYPE)(beta * dot);
		}

		dot = 0.0;
		for (r = 0; r < n; r++) {
			dot += (double)v->data[r] * (double)w->data[r];
		}
		gamma = 0.5 * beta * dot;

		for (r = 0; r < n; r++) {
			w->data[r] = (TYPE)((double)w->data[r] - gamma * (double)v->data[r]);
		}

		for (r = 0; r < n; r++) {
			for (c = 0; c < n; c++) {
				A->data[r * n + c] -= v->data[r] * w->data[c] + w->data[r] * v->data[c];
			}
		}
	}

	mat_free(v);
	mat_free(w);
	return A;
}

static double compute_rel_inf_error(const mat *x, const mat *x_ref)
{
	unsigned int i;
	double diff, val, max_err = 0.0, max_ref = 0.0;

	if (!x || !x_ref) return -1.0;
	for (i = 0; i < x_ref->n_rows; i++) {
		diff = (double)SLAP_FABS(x->data[i] - x_ref->data[i]);
		val  = (double)SLAP_FABS(x_ref->data[i]);
		if (diff > max_err) max_err = diff;
		if (val  > max_ref) max_ref = val;
	}
	return (max_ref > 0.0) ? (max_err / max_ref) : max_err;
}

/* Esegue il solver selezionato da method_id (0=LUP, 1=Chol, 2=QR, 3=CG, 4=SVD) */
static double measure_solver(int method_id, const mat *A, const mat *b,
                             const mat *x_ref, unsigned int repeats, double *err_out)
{
	unsigned int r;
	clock_t start, stop;
	mat *x = NULL;

	start = clock();
	for (r = 0; r < repeats; r++) {
		mat_free(x);
		x = NULL;

		switch (method_id) {
			case 0: {
				mat_lup *lu = mat_decomp_lup(A);
				x = mat_solve_lup(lu, b);
				mat_lup_free(lu);
				break;
			}
			case 1: {
				mat *L = mat_decomp_Chol(A);
				x = mat_solve_chol(L, b);
				mat_free(L);
				break;
			}
			case 2: {
				mat_qr *qr = mat_decomp_qr(A);
				x = mat_solve_qr(qr, b);
				mat_qr_free(qr);
				break;
			}
			case 3: {
				x = mat_conjgrad(A, b);
				break;
			}
			case 4: {
				mat_svd *svd = mat_decomp_svd(A);
				x = mat_solve_svd(svd, b, 0.0);
				mat_svd_free(svd);
				break;
			}
			default:
				break;
		}
		if (!x) break;
	}
	stop = clock();

	*err_out = compute_rel_inf_error(x, x_ref);
	mat_free(x);
	return (double)(stop - start) / ((double)CLOCKS_PER_SEC * (double)repeats);
}

int main(void)
{
	BenchRow rows[] = {
		{   16, 500, 0,0,0,0,0, 0,0,0,0,0 },
		{   64,  30, 0,0,0,0,0, 0,0,0,0,0 },
		{  128,  30, 0,0,0,0,0, 0,0,0,0,0 },
		{  256,   5, 0,0,0,0,0, 0,0,0,0,0 },
		{  512,   1, 0,0,0,0,0, 0,0,0,0,0 },
		{  750,   1, 0,0,0,0,0, 0,0,0,0,0 },
		{ 1000,   1, 0,0,0,0,0, 0,0,0,0,0 }
	};
	unsigned int count = sizeof(rows) / sizeof(rows[0]);
	double cond_num = 1.0e9;
	unsigned int i, j;
	FILE *csv;

	srand(42);
	printf("%s (kappa = %.1e)\n\n", BENCH_TAG, cond_num);

	for (i = 0; i < count; i++) {
		unsigned int n = rows[i].n;
		mat *A = create_spd_benchmark_matrix(n, cond_num);
		mat *x_ref = mat_new(n, 1);
		mat *b;

		if (!A || !x_ref) {
			fprintf(stderr, "Allocazione fallita per N=%u\n", n);
			mat_free(A);
			mat_free(x_ref);
			return 1;
		}

		for (j = 0; j < n; j++) {
			x_ref->data[j] = (TYPE)sin((double)(j + 1) * 0.37);
		}
		b = mat_mul(A, x_ref);

		rows[i].t_lup  = measure_solver(0, A, b, x_ref, rows[i].repeats, &rows[i].e_lup);
		rows[i].t_chol = measure_solver(1, A, b, x_ref, rows[i].repeats, &rows[i].e_chol);
		rows[i].t_qr   = measure_solver(2, A, b, x_ref, rows[i].repeats, &rows[i].e_qr);
		rows[i].t_cg   = measure_solver(3, A, b, x_ref, rows[i].repeats, &rows[i].e_cg);

		if (n <= SVD_MAX_N) {
			rows[i].t_svd = measure_solver(4, A, b, x_ref, 1, &rows[i].e_svd);
		} else {
			rows[i].t_svd = -1.0;
			rows[i].e_svd = -2.0;
		}

		mat_free(A);
		mat_free(b);
		mat_free(x_ref);
	}

	/* TABELLA 1: TEMPI */
	printf("=== TEMPI DI ESECUZIONE (ms) ===\n");
	printf("%-8s | %-12s | %-12s | %-12s | %-12s | %-12s\n",
	       "Dim (N)", "LUP (ms)", "Cholesky (ms)", "QR (ms)", "ConjGrad (ms)", "SVD (ms)");
	printf("---------------------------------------------------------------------------------\n");
	for (i = 0; i < count; i++) {
		printf("%-8u | %12.4f | %12.4f | %12.4f | %12.4f | ",
		       rows[i].n,
		       rows[i].t_lup  * 1e3,
		       rows[i].t_chol * 1e3,
		       rows[i].t_qr   * 1e3,
		       rows[i].t_cg   * 1e3);
		if (rows[i].t_svd >= 0.0) printf("%12.4f\n", rows[i].t_svd * 1e3);
		else                      printf("%12s\n", "skip");
	}

	/* TABELLA 2: ERRORI */
	printf("\n=== ERRORE RELATIVO MASSIMO ===\n");
	printf("%-8s | %-12s | %-12s | %-12s | %-12s | %-12s\n",
	       "Dim (N)", "LUP", "Cholesky", "QR", "ConjGrad", "SVD");
	printf("---------------------------------------------------------------------------------\n");
	for (i = 0; i < count; i++) {
		double e[5] = { rows[i].e_lup, rows[i].e_chol, rows[i].e_qr, rows[i].e_cg, rows[i].e_svd };
		printf("%-8u | ", rows[i].n);
		for (j = 0; j < 5; j++) {
			if      (e[j] >= 0.0) printf("%12.2e", e[j]);
			else if (e[j] == -2.0) printf("%12s", "skip");
			else                   printf("%12s", "FAIL");
			if (j < 4) printf(" | ");
		}
		printf("\n");
	}

	/* Salva anche un report CSV */
	csv = fopen("benchmark_solvers.csv", "w");
	if (csv) {
		fprintf(csv, "N,t_lup_ms,t_chol_ms,t_qr_ms,t_cg_ms,t_svd_ms,e_lup,e_chol,e_qr,e_cg,e_svd\n");
		for (i = 0; i < count; i++) {
			fprintf(csv, "%u,%.4f,%.4f,%.4f,%.4f,%.4f,%.2e,%.2e,%.2e,%.2e,%.2e\n",
			        rows[i].n,
			        rows[i].t_lup * 1e3, rows[i].t_chol * 1e3, rows[i].t_qr * 1e3,
			        rows[i].t_cg * 1e3, rows[i].t_svd * 1e3,
			        rows[i].e_lup, rows[i].e_chol, rows[i].e_qr, rows[i].e_cg, rows[i].e_svd);
		}
		fclose(csv);
	}

	return 0;
}
