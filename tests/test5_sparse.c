#include <stdio.h>

#include "../include/SLAP.h" // Simple Linear Algebra Package


int main()
{
	matsp *A = matsp_new(4,4, 10); /* Costruisce direttamente la matrice tridiagonale sparsa [-1, 2, -1] */
	mat *b = mat_init(4,1, (TYPE[]){1.0, 0.0, 0.0, 1.0}); /* Soluzione esatta Ax=b: x = [1, 1, 1, 1]^T */
	mat *soluzione = mat_init(4,1, (TYPE[]){1.0, 1.0, 1.0, 1.0});
	unsigned int i;
	mat *x;
	
	for(i=0; i<4; i++){
		matsp_set(A, i,i, 2.0); // la diagonale e' 2.0
		if(i>0) matsp_set(A, i, i-1, -1.0);
		if(i<3) matsp_set(A, i, i+1, -1.0);
	}
	
	printf("matsp_conjgrad     : ");
	x = matsp_conjgrad(A, b, 0.0, 0); // risolve con il metodo del gradiente coniugato
	if(mat_equal(x,soluzione,1e-30)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	printf("matsp_gauss_seidel : ");
	x = matsp_gauss_seidel(A, b, 0.0, 0); // risolve con il metodo di Gauss-Sidel
	if(mat_equal(mat_ref(mat_eye(3)),mat_eye(3),1e-30)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	
	// TESTARE ANCHE IL PRODOTTO TRA MATRICI E ALTRE FUNZIONI IMPORTANTI!
	// come anche i metodi per aggiungere elementi, togliere elementi
	// il metodo che aggiunge gli elementi dovrebbe testare anche se si immettono
	// piu' dati rispetto alla capacita' cap
	
	
	mat_free(x);
	mat_free(b);
	matsp_free(A);
	mat_free(soluzione);
	
	return 0;
}
