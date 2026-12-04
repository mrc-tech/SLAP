#include "../include/SLAP.h" // Simple Linear Algebra Package

#define OUTPUT_FORMAT "%-30s : "

int main()
{
	matsp *A = matsp_new(4,4, 10); /* Costruisce direttamente la matrice tridiagonale sparsa [-1, 2, -1] */
	mat *b = mat_init(4,1, (TYPE[]){1.0, 0.0, 0.0, 1.0}); /* Soluzione esatta Ax=b: x = [1, 1, 1, 1]^T */
	mat *soluzione = mat_init(4,1, (TYPE[]){1.0, 1.0, 1.0, 1.0});
	unsigned int i;
	mat *x;
	matsp *S;
	mat *y_sp, *y_dense, *B, *C, *tmp;
	
	for(i=0; i<4; i++){
		matsp_set(A, i,i, 2.0); // la diagonale e' 2.0
		if(i>0) matsp_set(A, i, i-1, -1.0);
		if(i<3) matsp_set(A, i, i+1, -1.0);
	}
	
	printf(OUTPUT_FORMAT, "matsp_conjgrad");
	x = matsp_conjgrad(A, b, 0.0, 0); // risolve con il metodo del gradiente coniugato
	if(mat_equal(x,soluzione,1e-30)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	printf(OUTPUT_FORMAT, "matsp_gauss_seidel");
	x = matsp_gauss_seidel(A, b, 0.0, 0); // risolve con il metodo di Gauss-Sidel
	if(mat_equal(x,soluzione,1e-12)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	
	// TESTARE ANCHE IL PRODOTTO TRA MATRICI E ALTRE FUNZIONI IMPORTANTI!
	// come anche i metodi per aggiungere elementi, togliere elementi
	// il metodo che aggiunge gli elementi dovrebbe testare anche se si immettono
	// piu' dati rispetto alla capacita' cap
	
	printf(OUTPUT_FORMAT, "matsp_eigen_lanczos");
	matsp *A_sp = matsp_new(10, 10, 30);
	mat *eigvals = NULL;
	mat *eigvecs = NULL;
	for(i=0; i<10; i++){ /* Esempio: Laplaciano 1D tridiagonale (simmetrico definito positivo) */
	    matsp_set(A_sp, i, i, 2.0);
	    if (i > 0) matsp_set(A_sp, i, i - 1, -1.0); // diagonale inferiore pari a -1
	    if (i < 9) matsp_set(A_sp, i, i + 1, -1.0); // diagonale superiore (i+1<9)
	}
	eigvals = matsp_eigen_lanczos(A_sp, 4, 30, &eigvecs, 1e-10); // calcola 4 autovalori e autovettori
//	printf("%lf\n", mat_get(eigvals,0,0)); // primo autovalore numerico
//	printf("%lf\n", 2 - 2*cos(10*PI/(10+1))); // primo autovalore analitico
	if(fabs(mat_get(eigvals,0,0) - (2-2*cos(10*PI/(10+1))))<1.0e-10) printf("passed\n"); else printf("NOT PASSED!!!\n");
	printf(OUTPUT_FORMAT, " ");
	x = mat_getcol(eigvecs, 0); // ultimo autovettore
	b = mat_new(10, 1); // autovettore analitico
	for(i=0; i<10; i++) mat_set(b, i,0, sin((i+1.0)*10.0*PI/(10.0+1.0))); // ultimo (decimo) autovettore analitico
	mat_scale_r(b, 1.0/mat_l2norm(b)); // normalizza il vettore (perche' Lancsoz predice il VERSORE)
	mat_scale_r(b, -1.0); // ho notato che inverte il segno (tanto e' uguale per gli autovettori)
	if(mat_equal(x,b,1e-10)) printf("passed\n"); else printf("NOT PASSED!!!\n");
//	mat_print(x); printf("\n"); mat_print(b);
//	mat_print(eigvecs);
	
	
	

	printf(OUTPUT_FORMAT, "matsp_grow & order");
	S = matsp_new(4, 4, 2); // capacita' iniziale 2, poi inseriamo 6 elementi in ordine sparso
	matsp_set(S, 3, 2, 7.0);
	matsp_set(S, 0, 1, 2.0);
	matsp_set(S, 2, 0, -3.0);
	matsp_set(S, 1, 3, 5.0);
	matsp_set(S, 0, 0, 1.0);
	matsp_set(S, 3, 3, 4.0);
	matsp_set(S, 2, 0, 0.0); // rimozione di un elemento esistente

	x = mat_init(4, 1, (TYPE[]){1, 2, 3, 4});
	y_sp = matsp_mul_vec(S, x);
	y_dense = mat_mul(matsp_to_mat(S), x);
	if(mat_equal(y_sp, y_dense, 1e-15)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	matsp_free(S); mat_free(x); mat_free(y_sp); mat_free(y_dense);

	printf(OUTPUT_FORMAT, "mat_rref (singular)");
	C = mat_init(3, 3, (TYPE[]){1, 2, 3, 4, 5, 6, 7, 8, 9});
	tmp = mat_init(3, 3, (TYPE[]){1, 0, -1, 0, 1, 2, 0, 0, 0});
	if(mat_equal(mat_rref(C), tmp, 1e-12)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	mat_free(C); mat_free(tmp);

	printf(OUTPUT_FORMAT, "mat_GaussJordan");
	C = mat_init(2, 3, (TYPE[]){2, 1, 5, 1, -1, 1}); // sistema 2x+y=5, x-y=1 -> x=2, y=1
	tmp = mat_init(2, 3, (TYPE[]){1, 0.5, 2.5, 0, 1, 1});
	if(mat_equal(mat_GaussJordan(C), tmp, 1e-12)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	mat_free(C); mat_free(tmp);
	
	printf(OUTPUT_FORMAT, "mat_rref");
	C = mat_init(2, 3, (TYPE[]){2, 1, 5, 1, -1, 1}); // sistema 2x+y=5, x-y=1 -> x=2, y=1
	tmp = mat_init(2, 3, (TYPE[]){1, 0, 2, 0, 1, 1});
	if(mat_equal(mat_rref(C), tmp, 1e-12)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	mat_free(C); mat_free(tmp);

	printf(OUTPUT_FORMAT, "mat_hcat & vcat");
	C = mat_init(2, 2, (TYPE[]){1, 2, 3, 4});
	B = mat_init(2, 1, (TYPE[]){5, 6});
	tmp = mat_init(2, 3, (TYPE[]){1, 2, 5, 3, 4, 6});
	if(mat_equal(mat_hcat(C, B), tmp, 1e-15)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	mat_free(C); mat_free(B); mat_free(tmp);

	printf(OUTPUT_FORMAT, "mat_remrow & remcol");
	C = mat_init(3, 3, (TYPE[]){1, 2, 3, 4, 5, 6, 7, 8, 9});
	tmp = mat_init(2, 2, (TYPE[]){1, 3, 7, 9}); // rimuove riga 1 e colonna 1
	if(mat_equal(mat_remcol(mat_remrow(C, 1), 1), tmp, 1e-15)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	mat_free(C); mat_free(tmp);
	
	
	mat_free(x);
	mat_free(b);
	matsp_free(A);
	mat_free(soluzione);
	
	return 0;
}
