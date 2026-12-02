//#define SLAP_DEBUG 1
#include "../include/SLAP.h"


int main()
{
	/* Costruisce direttamente la matrice tridiagonale sparsa [-1, 2, -1] */
	matsp *A = matsp_new(4, 4, 10);
	static TYPE b_data[] = { 1.0, 0.0, 0.0, 1.0 }; /* Soluzione esatta: [1, 1, 1, 1]^T */
	mat *b = mat_init(4, 1, b_data);
	unsigned int i;
	
	for(i=0; i<4; i++){
		matsp_set(A, i, i, 2.0);
		if(i>0) matsp_set(A, i, i-1, -1.0);
		if(i<3) matsp_set(A, i, i+1, -1.0);
	}
	
	mat *x = matsp_conjgrad(A, b, 0.0, 0); // risolve con il metodo del gradiente coniugato
	mat_print(x); printf("\n");
	x = matsp_gauss_seidel(A, b, 0.0, 0); // risolve con il metodo di Gauss-Sidel
	mat_print(x); printf("\n");
	
	// VEDERE LA DIFFERENZA IN TEMPO DI CALCOLO?
	// ma dovrei farlo su una matrice molto piu' grande...
	// o al variare della dimensione per fare un grafico...
	
	mat_free(x);
	mat_free(b);
	matsp_free(A);
}
