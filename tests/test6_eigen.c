#include <stdio.h>

#include "../include/SLAP.h" // Simple Linear Algebra Package


int main()
{
	mat *A;
	mat *v;
	TYPE x;
	
	printf("eigen_inverse_method  : ");
//	A = mat_init(3,3, (double[]){1,2,3,4,5,2,7,5,9});
	A = mat_init(3,3, (double[]){2,0,3,1,5,-1,3,0,2}); // autovalori: -1, 5, 5
	v = mat_new(3,1);
	x = eigen_inverse_method(A, 0,v, 1.0e-10, 1000); // il piu' vicino e' -1
	if(fabs(x-(-1.0))) printf("passed\n"); else printf("NOT PASSED!!!\n");
//	printf("%lf\n", x);
	printf("                      : ");
	x = eigen_inverse_method(A, 4,v, 1.0e-10, 1000); // il piu' vicino a 4 e' 5
	if(fabs(x-(5.0))) printf("passed\n"); else printf("NOT PASSED!!!\n");
	
//	mat_print(v);
	/*
	gli autovettori della matrice A sono
	[1,0,1]^T per lambda=5
	[-1,1/3,1]^T per lambda=-1
	*/
	
	mat_free(A);
	
	return 0;
}
