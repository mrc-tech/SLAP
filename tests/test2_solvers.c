#include "../include/SLAP.h"


int main()
{
	mat *A, *x, *b ,*L;
	mat_lup *lu;
	mat *tmp;
	
	printf("TEST 1 :  solve_lu   : ");
	A = mat_init(3,3, (TYPE[]){1,3,3,4,5,6,7,8,9});
	b = mat_init(3,1, (TYPE[]){1,1,1});
	lu = mat_lup_solve(A);
	x = solve_lu(lu, b);
	tmp = mat_init(3,1, (double[]){-0.5,0,0.5}); // solution
	if(mat_equal(x,tmp,1e-15)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	printf("TEST 2 :             : ");
	A = mat_init(3,3, (TYPE[]){1,3,3,4,5,6,7,8,9});
	b = mat_init(3,1, (TYPE[]){1,1,1});
	lu = mat_lup_solve(A);
	x = mat_solve_lup(lu, b);
	tmp = mat_init(3,1, (double[]){-0.5,0,0.5}); // solution
	if(mat_equal(x,tmp,1e-15)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	
	printf("TEST 3 :             : ");
	A = mat_init(3,3, (TYPE[]){1,2,3,4,5,6,7,8,9}); // nearly singular (UNSTABLE MATRIX)
	lu = mat_lup_solve(A);
	x = solve_lu(lu, b);
//	mat_print(x);
	tmp = mat_init(3,1, (double[]){-2,5,1.5}); // solution (MATLAB with RCOND = 1.541976e-18)
	if(mat_equal(x,tmp,1e-15)) printf("passed\n"); else printf("unstable-> NOT PASSED!!!\n"); // PER FARLO PASSARE DOVREI METTERE "SLAP_MIN_COEF = 1.0e-20"
//	mat_print(x);
	
	printf("TEST 4 :  conjgrad   : ");
	A = mat_init(3, 3, (TYPE[]){2,-1,0,-1,2,-1,0,-1,2}); // funziona solo per matrici simmetriche definite positive
    b = mat_init(3, 1, (TYPE[]){1.0, 0.0, 1.0});
	x = mat_conjgrad(A, b);
	tmp = mat_init(3, 1, (TYPE[]){1,1,1}); // Soluzione esatta di questo sistema
	if(mat_equal(x,tmp,1e-15)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	
	printf("TEST 5 :  Cholesky   : ");
	A = mat_init(3, 3, (TYPE[]){4,12,-16,12,37,-43,-16,-43,98});
    L = mat_init(3, 3, (TYPE[]){2,0,0,6,1,0,-8,5,3}); // matrice Lower triangular
	if(mat_equal(mat_chol_solve(A),L,1e-15)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	
	printf("TEST 6 :             : ");
	if(mat_equal(A,mat_mul(L,mat_transpose(L)),1e-15)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	
	printf("TEST 7 :             : ");
	if(fabs(mat_det_Chol(A)-36)<1e-30) printf("passed\n"); else printf("NOT PASSED!!!\n");
	
	printf("TEST 8 :             : ");
	b = mat_init(3, 1, (TYPE[]){-68,-191,364});
	x = mat_init(3, 1, (TYPE[]){1,-2,3});
	if(mat_equal(mat_solve_chol(L,b),x,1e-15)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	
	
	mat_free(A); mat_free(x); mat_free(b); mat_lup_free(lu);
	mat_free(L);
//	printf("\npress a key to exit...");
//	getch();
	
	return 0;
}


/* fortran code for LINPACKD benchmark

	subroutine matgen(n,a,lda)
	real a(lda,*)
	init = 1325
	do 10 j = 1,n
		do 20 i = 1,n
			init = mod(3125*init,65536)
			a(i,j) = (init - 32768.0)/16384.0
20		continue
10	continue
	end

The period of this pseudo–random number generator is: 214 = 16, 384
*/
