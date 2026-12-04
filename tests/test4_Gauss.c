#include "../include/SLAP.h" // Simple Linear Algebra Package

#define OUTPUT_FORMAT "%-30s : "

int main()
{
	// int i, j;
	mat *A, *B/*, *tmp*/;
	// mat *u, *v;
	
//	A = mat_init(3,3, (TYPE[]){1,3,3,4,5,6,7,8,9});
//	mat_print(mat_ref(A)); printf("\n");
//	mat_print(mat_rref(A));  printf("\n");
//	
//	A = mat_init(3,3, (TYPE[]){3,-1,2,-6,2,4,-3,1,2});
//	
//	mat_print(A); printf("\n");
//	mat_print(B); printf("\n");
//	mat_print(mat_ref(A)); printf("\n");
	
	
	printf(OUTPUT_FORMAT, "mat_ref (zero)");
	A = mat_init(2,3, (TYPE[]){0,0,0,0,0,0});
	B = mat_init(2,3, (TYPE[]){0,0,0,0,0,0});
	if(mat_equal(mat_ref(A),B,1e-30)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	printf(OUTPUT_FORMAT, "mat_ref (eye)");
	if(mat_equal(mat_ref(mat_eye(3)),mat_eye(3),1e-30)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	
	
	mat_free(A); mat_free(B);/* mat_free(tmp); mat_free(u); mat_free(v);*/
	
	return 0;
}
