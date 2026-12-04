#include "../include/SLAP.h" // Simple Linear Algebra Package

#define OUTPUT_FORMAT "%-30s : "

int main()
{
	// int i, j;
	mat *A, *B/*, *tmp*/;
	// mat *u, *v;
	mat *H, *H_inv, *b, *x, *x_exact, *v;
	mat *M1, *M2, *C_ref, *C_blk, *C_str, *C_win;
	mat_lup *lu;
	mat_qr *qr;
	unsigned int r, c;
	
	
	
	printf(OUTPUT_FORMAT, "mat_det");
	A = mat_init(3,3, (TYPE[]){1,3,3,4,5,6,7,8,9});
	if(fabs(mat_det(A) - 6) < 1e-10) printf("passed\n"); else printf("NOT PASSED!!!\n");
	printf(OUTPUT_FORMAT, " ");
	A = mat_init(3,3, (TYPE[]){1.,1/2.,1/3.,1/2.,1/3.,1/4.,1/3.,1/4.,1/5.}); // matrice di Hilbert, instabile (det = 1/2160)
	if(fabs(mat_det(A) - 1/2160.) < 1e-10) printf("passed\n"); else printf("NOT PASSED!!!\n");
	printf(OUTPUT_FORMAT, " ");
	A = mat_init(3,3, (TYPE[]){1,1,1,1,1.0001,1,1,1,1.0001}); // matrice quasi instabile (det approx. 1e-8)
	if(fabs(mat_det(A) - 1e-8) < 1e-15) printf("passed\n"); else printf("NOT PASSED!!!\n");
	
	printf(OUTPUT_FORMAT, "mat_inv");
	A = mat_init(3,3, (TYPE[]){0,1,0,0,0,1,1,0,0});
	B = mat_init(3,3, (TYPE[]){0,0,1,1,0,0,0,1,0});
	if(mat_equal(mat_inv(A),B,1e-30)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	printf(OUTPUT_FORMAT, " ");
	A = mat_init(3,3, (TYPE[]){1,2,3,2,4.1,6,3,6,9.1}); // matrice quasi singolare
	B = mat_init(3,3, (TYPE[]){131,-20,-30,-20,10,0,-30,0,10}); // valori maggiori denotano una instabilita'
	if(mat_equal(mat_inv(A),B,1e-10)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	printf(OUTPUT_FORMAT, " ");
	A = mat_init(3,3, (TYPE[]){1.,1/2.,1/3.,1/2.,1/3.,1/4.,1/3.,1/4.,1/5.}); // matrice quasi singolare (Hilbert)
	B = mat_init(3,3, (TYPE[]){9,-36,30,-36,192,-180,30,-180,180});
	if(mat_equal(mat_inv(A),B,1e-10)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	printf(OUTPUT_FORMAT, " ");
	A = mat_init(3,3, (TYPE[]){1,1,1,1,1.0001,1,1,1,1.0001}); // altro esempio difficile
	B = mat_init(3,3, (TYPE[]){20001,-10000,-10000,-10000,10000,0,-10000,0,10000});
	if(mat_equal(mat_inv(A),B,1e-8)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	
	
	

	printf(OUTPUT_FORMAT, "Hilbert 5x5 inv");
	H = mat_new(5, 5);
	for(r = 0; r < 5; r++)
		for(c = 0; c < 5; c++)
			mat_set(H, r, c, 1.0 / (TYPE)(r + c + 1));

	H_inv = mat_init(5, 5, (TYPE[]){
		   25,   -300,    1050,   -1400,    630,
		 -300,   4800,  -18900,   26880, -12600,
		 1050, -18900,   79380, -117600,  56700,
		-1400,  26880, -117600,  179200, -88200,
		  630, -12600,   56700,  -88200,  44100
	});
	if(mat_equal(mat_inv(H), H_inv, 1e-5)) printf("passed\n"); else printf("NOT PASSED!!!\n");

	printf(OUTPUT_FORMAT, "Hilbert 5x5 LU");
	x_exact = mat_init(5, 1, (TYPE[]){1, 1, 1, 1, 1});
	b = mat_mul(H, x_exact);
	lu = mat_decomp_lup(H);
	x = mat_solve_lup(lu, b);
	if(mat_equal(x, x_exact, 1e-9)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	mat_lup_free(lu); mat_free(x);

	printf(OUTPUT_FORMAT, "Hilbert 5x5 QR");
	qr = mat_decomp_qr(H); // per Modified Gram-Schmidt su Hilbert 5x5 ($\kappa(H_5) \approx 4.8 \times 10^5$, errore atteso $\approx 10^{-7}$)
	x = mat_solve_qr(qr, b);
	if(mat_equal(x, x_exact, 1e-5)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	mat_qr_free(qr); mat_free(x); mat_free(b); mat_free(x_exact); mat_free(H); mat_free(H_inv);

	printf(OUTPUT_FORMAT, "Zero first pivot");
	A = mat_init(3, 3, (TYPE[]){0, 1, 2, 1, 2, 3, 4, 5, 7}); // det = -1, ma A[0][0] = 0
	b = mat_init(3, 1, (TYPE[]){5, 9, 23});
	x_exact = mat_init(3, 1, (TYPE[]){1, 1, 2});
	lu = mat_decomp_lup(A);
	x = mat_solve_lup(lu, b);
	if(fabs(mat_det(A) - (-1.0)) < 1e-12 && mat_equal(x, x_exact, 1e-12)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	mat_lup_free(lu); mat_free(A); mat_free(b); mat_free(x); mat_free(x_exact);

	printf(OUTPUT_FORMAT, "Not SPD (Cholesky)");
	A = mat_init(2, 2, (TYPE[]){2, 3, 3, 2}); // simmetrica ma indefinita (autovalori 5 e -1)
	if(mat_decomp_Chol(A) == NULL) printf("passed\n"); else printf("NOT PASSED!!!\n");

	printf(OUTPUT_FORMAT, "Not SPD (conjgrad)");
	b = mat_init(2, 1, (TYPE[]){1, 1});
	if(mat_conjgrad(A, b) == NULL) printf("passed\n"); else printf("NOT PASSED!!!\n");
	printf(OUTPUT_FORMAT, "  ");
	b = mat_init(2, 1, (TYPE[]){1,-1});
	if(mat_conjgrad(A, b) == NULL) printf("passed\n"); else printf("NOT PASSED!!!\n");
	mat_free(A); mat_free(b);

	printf(OUTPUT_FORMAT, "Norm overflow");
	v = mat_init(2, 1, (TYPE[]){3e200, 4e200});
	if(fabs(mat_l2norm(v) - 5e200) < 1e186) printf("passed\n"); else printf("NOT PASSED!!!\n");
	mat_free(v);

	printf(OUTPUT_FORMAT, "Norm underflow");
	v = mat_init(2, 1, (TYPE[]){3e-200, 4e-200});
	if(fabs(mat_l2norm(v) - 5e-200) < 1e-214) printf("passed\n"); else printf("NOT PASSED!!!\n");
	mat_free(v);

	printf(OUTPUT_FORMAT, "Mul rect 130x70x95");
	M1 = mat_new(130, 70);
	M2 = mat_new(70, 95);
	for(r = 0; r < 130; r++)
		for(c = 0; c < 70; c++)
			mat_set(M1, r, c, (TYPE)((int)(r * 7 - c * 3) % 19) * 0.1);
	for(r = 0; r < 70; r++)
		for(c = 0; c < 95; c++)
			mat_set(M2, r, c, (TYPE)((int)(r * 5 + c * 11) % 23) * 0.1);

	C_ref = mat_mul(M1, M2);
	C_blk = mat_mul_blocked(M1, M2);
	C_str = mat_mul_Strassen(M1, M2);
	C_win = mat_mul_Winograd(M1, M2);
	if(mat_equal(C_ref, C_blk, 1e-11) && mat_equal(C_ref, C_str, 1e-10) && mat_equal(C_ref, C_win, 1e-10))
		printf("passed\n");
	else
		printf("NOT PASSED!!!\n");

	mat_free(M1); mat_free(M2);
	mat_free(C_ref); mat_free(C_blk); mat_free(C_str); mat_free(C_win);
	
	
	
	mat_free(A); mat_free(B); /*mat_free(tmp); mat_free(u); mat_free(v);*/
	// printf("\npress a key to exit...");
	// getch();
	
	return 0;
}
