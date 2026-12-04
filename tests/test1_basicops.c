#include "../include/SLAP.h" // Simple Linear Algebra Package

#define OUTPUT_FORMAT "%-30s : "

int main()
{
	/*
	    | 1 2 3 |       |  |
	A = | 4 5 6 |   B = |  |
	    | 7 8 9 |       |  |
	*/
	
	// int i, j;
	mat *A, *tmp;
	mat *B;/*, *C, *D;*/
	mat *u, *v;
	
	printf(OUTPUT_FORMAT, "mat_transpose");
	A = mat_init(3,3, (double[]){1,2,3,4,5,6,7,8,9});
	tmp = mat_init(3,3, (double[]){1,4,7,2,5,8,3,6,9});
	if(mat_equal(mat_transpose(A),tmp,0))				printf("passed\n"); else printf("NOT PASSED!!!\n");
	
	printf(OUTPUT_FORMAT, "mat_scale");
	tmp = mat_init(3,3, (double[]){2,4,6,8,10,12,14,16,18});
	mat_scale_r(tmp,0.5); // divide by two
	if(mat_equal(A,tmp,0))								printf("passed\n"); else printf("NOT PASSED!!!\n");
	
	printf(OUTPUT_FORMAT, "mat_add");
	tmp = mat_init(3,3, (double[]){2,4,6,8,10,12,14,16,18});
	if(mat_equal(mat_add(A,A),tmp,0))					printf("passed\n"); else printf("NOT PASSED!!!\n");
	
	printf(OUTPUT_FORMAT, "mat_sub");
	if(mat_equal(mat_sub(tmp,tmp),mat_new(3,3),0))		printf("passed\n"); else printf("NOT PASSED!!!\n");
	
	printf(OUTPUT_FORMAT, "mat_mul");
	tmp = mat_init(3,3, (double[]){30,36,42,66,81,96,102,126,150});
	if(mat_equal(mat_mul(A,A),tmp,0))					printf("passed\n"); else printf("NOT PASSED!!!\n");
	u = mat_init(1,3, (double[]){1,2,3});
	v = mat_init(1,3, (double[]){2,2,2});
	tmp = mat_init(1,1, (double[]){12}); // scalar product (vectors)
	printf(OUTPUT_FORMAT, " ");
	if(mat_equal(mat_mul(u,mat_transpose(v)),tmp,0)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	printf(OUTPUT_FORMAT, " ");
	tmp = mat_init(3,3, (double[]){2,2,2,4,4,4,6,6,6}); // tensor product (vectors)
	if(mat_equal(mat_mul(mat_transpose(u),v),tmp,0)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	
	
	printf(OUTPUT_FORMAT, "mat_mul_Strassen");
	A = mat_eye(200); // se e' minore di 128 usa mat_mul
	B = mat_mul_Strassen(A, A); // il risultato e' la matrice identita': B=A
	if(mat_equal(A,B, 1e-50)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	printf(OUTPUT_FORMAT, "mat_mul_Winograd");
	B = mat_mul_Winograd(A, A);
	if(mat_equal(A,B, 1e-50)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	
	
	
	mat_free(A); mat_free(tmp);
	// mat_free(C); mat_free(D);
	// mat_free(B);
	// printf("\npress a key to exit...");
	// getch();
	
	return 0;
}
