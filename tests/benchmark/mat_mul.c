#include <stdio.h>
#include <stdlib.h>
#include <time.h>

/* Adatta questi include al percorso dei tuoi header SLAP */
#include "../../include/SLAP.h"

/* Riempie una matrice con valori pseudocasuali in [-1.0, 1.0] */
static void fill_random(mat *m)
{
	unsigned int i, total;
	total = m->n_rows * m->n_cols;
	for (i = 0; i < total; i++) {
		m->data[i] = (TYPE)(((double)rand() / (double)RAND_MAX) * 2.0 - 1.0);
	}
}

/* Calcola il massimo errore assoluto tra due matrici */
static double max_abs_diff(const mat *a, const mat *b)
{
	unsigned int i, total;
	double diff, max_err = 0.0;

	total = a->n_rows * a->n_cols;
	for (i = 0; i < total; i++) {
		diff = (double)SLAP_FABS(a->data[i] - b->data[i]);
		if (diff > max_err) {
			max_err = diff;
		}
	}
	return max_err;
}

int main(void)
{
	unsigned int sizes[] = { 128, 256, 512, 1024, 2048, 2500, 3000 };
	unsigned int num_sizes = sizeof(sizes) / sizeof(sizes[0]);
	unsigned int i, n;
	clock_t t0, t1;
	double time_mul, time_str, time_wino, speedup, err;
	mat *A, *B, *C_mul, *C_str, *C_wino;

	srand(42);

	printf("%-8s | %-12s | %-12s | %-12s | %-8s | %-12s\n",
	       "Dim (N)", "mat_mul (s)", "Strassen (s)", "Winograd (s)", "Speedup", "Max Err");
	printf("-----------------------------------------------------------------------------\n");

	for(i=0; i<num_sizes; i++){
		n = sizes[i];

		A = mat_new(n, n);
		B = mat_new(n, n);
		if (!A || !B) {
			fprintf(stderr, "Errore allocazione per N=%u\n", n);
			mat_free(A);
			mat_free(B);
			return 1;
		}

		fill_random(A);
		fill_random(B);

		/* Benchmark mat_mul */
		t0 = clock();
		C_mul = mat_mul(A, B);
		t1 = clock();
		time_mul = (double)(t1 - t0) / (double)CLOCKS_PER_SEC;

		/* Benchmark mat_mul_strassen */
		t0 = clock();
		C_str = mat_mul_Strassen(A, B);
		t1 = clock();
		time_str = (double)(t1 - t0) / (double)CLOCKS_PER_SEC;
		
		/* Benchmark mat_mul_Winograd */
		t0 = clock();
		C_wino = mat_mul_Winograd(A, B);
		t1 = clock();
		time_wino = (double)(t1 - t0) / (double)CLOCKS_PER_SEC;

		if (!C_mul || !C_str || !C_wino) {
			fprintf(stderr, "Errore calcolo per N=%u\n", n);
			mat_free(A);
			mat_free(B);
			mat_free(C_mul);
			mat_free(C_str);
			mat_free(C_wino);
			return 1;
		}

//		speedup = (time_str > 0.0) ? (time_mul / time_str) : 0.0;
		speedup = (time_str > 0.0) ? (time_mul / time_wino) : 0.0;
		err = MAX(max_abs_diff(C_mul, C_str), max_abs_diff(C_mul, C_wino));

		printf("%-8u | %-12.3f | %-12.3f | %-12.3f | % 7.2fx | %.2e\n",
		       n, time_mul, time_str, time_wino, speedup, err);

		mat_free(A);
		mat_free(B);
		mat_free(C_mul);
		mat_free(C_str);
	}
	
	printf("Vedere anche quanta memoria usano i vari metodi: mi sa che Strassen ne consuma parecchia??\n");
	system("pause");

	return 0;
}
