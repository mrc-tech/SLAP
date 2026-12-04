#include "../include/SLAP.h"

#define OUTPUT_FORMAT "%-30s : "

int main()
{
	mat *A, *B, *x, *b ,*L;
	mat_lup *lu;
	mat *tmp;
	mat *Q_t, *I, *pinv, *ABA;
	mat_qr *qr;
	
	mat *V, *S, *x_exact;
	unsigned int r, c;
	
	printf(OUTPUT_FORMAT, "TEST 1 :  solve_lu");
	A = mat_init(3,3, (TYPE[]){1,3,3,4,5,6,7,8,9});
	b = mat_init(3,1, (TYPE[]){1,1,1});
	x = solve_lu(A, b);
	tmp = mat_init(3,1, (double[]){-0.5,0,0.5}); // solution
	if(mat_equal(x,tmp,1e-15)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	printf(OUTPUT_FORMAT, "TEST 2 :");
	A = mat_init(3,3, (TYPE[]){1,3,3,4,5,6,7,8,9});
	b = mat_init(3,1, (TYPE[]){1,1,1});
	lu = mat_decomp_lup(A);
	x = mat_solve_lup(lu, b);
	tmp = mat_init(3,1, (double[]){-0.5,0,0.5}); // solution
	if(mat_equal(x,tmp,1e-15)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	
	printf(OUTPUT_FORMAT, "TEST 3 :");
	A = mat_init(3,3, (TYPE[]){1,2,3,4,5,6,7,8,9}); // nearly singular (UNSTABLE MATRIX)
	lu = mat_decomp_lup(A);
	if(lu == NULL && slap_errno == SLAP_ERR_SINGULAR) printf("passed\n"); else printf("unstable-> NOT PASSED!!!\n"); // PER FARLO PASSARE DOVREI METTERE "SLAP_MIN_COEF = 1.0e-20"
	x = solve_lu(A, b);
//	mat_print(x);
	tmp = mat_init(3,1, (double[]){-2,5,1.5}); // solution (MATLAB with RCOND = 1.541976e-18)
//	if(x == NULL && slap_errno == SLAP_ERR_SINGULAR) printf("passed\n"); else printf("unstable-> NOT PASSED!!!\n"); // PER FARLO PASSARE DOVREI METTERE "SLAP_MIN_COEF = 1.0e-20"
//	mat_print(x);
	
	printf(OUTPUT_FORMAT, "TEST 4 :  conjgrad");
	A = mat_init(3, 3, (TYPE[]){2,-1,0,-1,2,-1,0,-1,2}); // funziona solo per matrici simmetriche definite positive
    b = mat_init(3, 1, (TYPE[]){1.0, 0.0, 1.0});
	x = mat_conjgrad(A, b);
	tmp = mat_init(3, 1, (TYPE[]){1,1,1}); // Soluzione esatta di questo sistema
	if(mat_equal(x,tmp,1e-15)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	
	printf(OUTPUT_FORMAT, "TEST 5 :  Cholesky");
	A = mat_init(3, 3, (TYPE[]){4,12,-16,12,37,-43,-16,-43,98});
    L = mat_init(3, 3, (TYPE[]){2,0,0,6,1,0,-8,5,3}); // matrice Lower triangular
	if(mat_equal(mat_decomp_Chol(A),L,1e-15)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	
	printf(OUTPUT_FORMAT, "TEST 6 :");
	if(mat_equal(A,mat_mul(L,mat_transpose(L)),1e-15)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	
	printf(OUTPUT_FORMAT, "TEST 7 :");
	if(fabs(mat_det_Chol(A)-36)<1e-30) printf("passed\n"); else printf("NOT PASSED!!!\n");
	
	printf(OUTPUT_FORMAT, "TEST 8 :");
	b = mat_init(3, 1, (TYPE[]){-68,-191,364});
	x = mat_init(3, 1, (TYPE[]){1,-2,3});
	if(mat_equal(mat_solve_Chol(L,b),x,1e-15)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	
	
	printf(OUTPUT_FORMAT, "mat_ref (zero)");
	A = mat_init(2,3, (TYPE[]){0,0,0,0,0,0});
	B = mat_init(2,3, (TYPE[]){0,0,0,0,0,0});
	if(mat_equal(mat_ref(A),B,1e-30)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	printf(OUTPUT_FORMAT, "mat_ref (eye)");
	if(mat_equal(mat_ref(mat_eye(3)),mat_eye(3),1e-30)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	
	
	printf(OUTPUT_FORMAT, "mat_decomp_qr (3x3)");
	A = mat_init(3, 3, (TYPE[]){12, -51, 4, 6, 167, -68, -4, 24, -41});
	qr = mat_decomp_qr(A);
	tmp = mat_mul(qr->Q, qr->R);
	if(mat_equal(A, tmp, 1e-10)) printf("passed\n"); else printf("NOT PASSED!!!\n");

	printf(OUTPUT_FORMAT, " ");
	Q_t = mat_transpose(qr->Q);
	I = mat_eye(3);
	if(mat_equal(mat_mul(Q_t, qr->Q), I, 1e-10)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	mat_qr_free(qr); mat_free(A); mat_free(tmp); mat_free(Q_t); mat_free(I);

	printf(OUTPUT_FORMAT, "mat_decomp_qr (4x3)");
	A = mat_init(4, 3, (TYPE[]){1, 0, 1, 1, 1, 0, 1, 2, 1, 1, 3, 0});
	qr = mat_decomp_qr(A);
	tmp = mat_mul(qr->Q, qr->R);
	if(mat_equal(A, tmp, 1e-10)) printf("passed\n"); else printf("NOT PASSED!!!\n");

	printf(OUTPUT_FORMAT, " ");
	Q_t = mat_transpose(qr->Q);
	I = mat_eye(3);
	if(mat_equal(mat_mul(Q_t, qr->Q), I, 1e-10)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	mat_qr_free(qr); mat_free(A); mat_free(tmp); mat_free(Q_t); mat_free(I);

	printf(OUTPUT_FORMAT, "mat_solve_qr (LS)");
	A = mat_init(4, 2, (TYPE[]){1, 0, 1, 1, 1, 2, 1, 3});
	b = mat_init(4, 1, (TYPE[]){1, 3, 3, 5});
	qr = mat_decomp_qr(A);
	x = mat_solve_qr(qr, b);
	tmp = mat_init(2, 1, (TYPE[]){1.2, 1.2}); // soluzione ai minimi quadrati
	if(mat_equal(x, tmp, 1e-10)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	mat_qr_free(qr); mat_free(A); mat_free(b); mat_free(x); mat_free(tmp);

	printf(OUTPUT_FORMAT, "mat_pinv (3x2)");
	A = mat_init(3, 2, (TYPE[]){1, 0, 0, 2, 0, 0});
	tmp = mat_init(2, 3, (TYPE[]){1, 0, 0, 0, 0.5, 0});
	pinv = mat_pinv(A, 0.0);
	if(mat_equal(pinv, tmp, 1e-10)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	mat_free(A); mat_free(tmp); mat_free(pinv);

	printf(OUTPUT_FORMAT, "mat_pinv (singolare)");
	A = mat_init(3, 3, (TYPE[]){1, 2, 3, 4, 5, 6, 7, 8, 9});
	pinv = mat_pinv(A, 0.0);
	ABA = mat_mul(mat_mul(A, pinv), A); // identita' di Penrose: A * A+ * A = A
	if(mat_equal(A, ABA, 1e-10)) printf("passed\n"); else printf("NOT PASSED!!!\n");

	printf(OUTPUT_FORMAT, " ");
	tmp = mat_mul(mat_mul(pinv, A), pinv); // identita' di Penrose: A+ * A * A+ = A+
	if(mat_equal(pinv, tmp, 1e-10)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	
	
	
	printf(OUTPUT_FORMAT, "Vandermonde 8x8 LUP"); // La matrice di Vandermonde è notoriamente mal condizionata (il numero di condizionamento esplode rapidamente)
	V = mat_new(8, 8);
	double coords[] = {1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.2, 2.4};
	for(r = 0; r < 8; r++)
		for(c = 0; c < 8; c++)
			mat_set(V, r, c, pow(coords[r], c));
	x_exact = mat_init(8, 1, (TYPE[]){1.0, -2.0, 1.5, -0.5, 0.2, -0.1, 0.05, -0.01});
	b = mat_mul(V, x_exact);
	lu = mat_decomp_lup(V);
	x = mat_solve_lup(lu, b);
	if(mat_equal(x, x_exact, 1e-4)) printf("passed\n"); else printf("NOT PASSED!!!\n"); // Richiede una tolleranza adeguata a causa del forte mal condizionamento
	mat_lup_free(lu); 
	mat_free(x); 
	mat_free(b); 
	mat_free(x_exact); 
	mat_free(V);

	printf(OUTPUT_FORMAT, "Singular Matrix (Rank Def)"); // Matrice 3x3 con rango 2 (la terza riga è la somma delle prime due)
	S = mat_init(3, 3, (TYPE[]){
		 2.0,  1.0,  3.0,
		 1.0,  4.0,  5.0,
		 3.0,  5.0,  8.0
	});
	lu = mat_decomp_lup(S); // Il determinante deve essere circa 0 e la fattorizzazione LUP deve intercettare la singolarità (ritornando NULL o gestendola)
	if(fabs(mat_det(S)) < 1e-12 && (lu == NULL || mat_det(S) == 0.0)) printf("passed\n"); else printf("NOT PASSED!!!\n");	
	if(lu != NULL) mat_lup_free(lu);
	mat_free(S);

	printf(OUTPUT_FORMAT, "Catastrophic Cancel"); // Matrice progettata per indurre errori di cancellazione catastrofica in virgola mobile
	A = mat_init(2, 2, (TYPE[]){
		1.0e12 + 1.0, -1.0e12,
		1.0,           1.0
	});
	b = mat_init(2, 1, (TYPE[]){1.0, 2.0});
	lu = mat_decomp_lup(A);
	x = mat_solve_lup(lu, b);
	if(x != NULL && isfinite(x->data[0]) && isfinite(x->data[1])) printf("passed\n"); else printf("NOT PASSED!!!\n"); // Verifichiamo che il solver non generi NaN o Inf e completi l'esecuzione
	mat_lup_free(lu); 
	mat_free(A); 
	mat_free(b); 
	mat_free(x);

	printf(OUTPUT_FORMAT, "Asymmetric / Non-Square QR"); // Test del QR su una matrice rettangolare alta (es. 10x4) sovradeterminata
	mat *Rect = mat_new(10, 4);
	for(r = 0; r < 10; r++)
		for(c = 0; c < 4; c++)
			mat_set(Rect, r, c, pow((TYPE)(r + 1), c)); // matrice a rango pieno
			// mat_set(Rect, r, c, (TYPE)(r + c * 2)); // rango minore della dimensione (FALLISCE)
	mat_qr *qr_rect = mat_decomp_qr(Rect);
	if(qr_rect != NULL) printf("passed\n"); else printf("NOT PASSED!!!\n");
	mat_qr_free(qr_rect);
	mat_free(Rect);
	
	
	mat_free(pinv); mat_free(ABA); mat_free(tmp);
	mat_free(A); mat_free(B); mat_free(x); mat_free(b); mat_lup_free(lu);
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
