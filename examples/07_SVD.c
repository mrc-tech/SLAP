//#define SLAP_DEBUG 1
#include "../include/SLAP.h"


int main()
{
	/* Matrice rettangolare 3x2 (sistema sovradeterminato) */
	static TYPE a_data[] = {
		1.0, 2.0,
		3.0, 4.0,
		5.0, 6.0
	};
	static TYPE b_data[] = { 1.0, 2.0, 3.0 };
	
	mat *A = mat_init(3, 2, a_data);
	mat *b = mat_init(3, 1, b_data);
	mat_svd *svd = mat_decomp_svd(A);
	
	if (svd != NULL) {
		/* Valori singolari in ordine decrescente */
		mat_print(svd->S);
	
		/* Rango numerico (con soglia automatica tol = 0) */
		printf("Rango = %u\n", mat_svd_rank(svd, 0.0));
	
		/* Soluzione ai minimi quadrati A*x ~= b */
		mat *x = mat_solve_svd(svd, b, 0.0);
		mat_print(x);
	
		/* Pseudoinversa di Moore-Penrose A^+ (2x3) */
		mat *A_pinv = mat_pinv(A, 0.0);
		mat_print(A_pinv);
	
		mat_free(x);
		mat_free(A_pinv);
		mat_svd_free(svd);
	}
	
	printf("--------------------------------\n");
	
	static TYPE c_data[] = {
		3.0, 3.0, 2.0,
		2.0, 3.0, -2.0
	};
	
	A = mat_init(2, 3, c_data);
	svd = mat_decomp_svd(A);
	
	mat_print(svd->S); printf("\n");
	mat_print(svd->U); printf("\n");
	mat_print(svd->V); printf("\n");
	
	mat_free(A);
	mat_free(b);
}
