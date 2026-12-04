//#define SLAP_DEBUG 1
#include "../include/SLAP.h"


int main()
{
	static TYPE a_data[] = {
		 4.0,  12.0, -16.0,
		12.0,  37.0, -43.0,
		-16.0, -43.0,  98.0
	};
	static TYPE b_data[] = { 1.0, 2.0, 3.0 };
	
	mat *A = mat_init(3, 3, a_data);
	mat *b = mat_init(3, 1, b_data);
	mat *L = mat_decomp_Chol(A);
	
	if (L != NULL) {
		mat *x = mat_solve_Chol(L, b);
		TYPE detA = mat_det_Chol(L);
	
		mat_print(L);
		mat_print(x);
		printf("det(A) = " SLAP_FORMAT "\n", detA);
	
		mat_free(x);
		mat_free(L);
	} else if (slap_errno == SLAP_ERR_NOT_SPD) {
		fprintf(stderr, "La matrice non e' simmetrica definita positiva.\n");
	}
	
	mat_free(A);
	mat_free(b);
	
	return 0;
}
