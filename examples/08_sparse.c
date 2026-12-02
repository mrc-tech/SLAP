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
	
	/*
	Consigli per tarare max_krylov ($m$)Autovalori ben separati: $m = \max(2k + 12, 32)$ converge 
	solitamente alla precisione di macchina (DBL_EPSILON) in una sola passata.Autovalori ravvicinati 
	(es. matrici alle differenze finite 2D/3D): se slap_errno restituisce SLAP_ERR_CONVERGENCE, 
	aumenta max_krylov (es. $m = 60$ o $m = 100$).Estrazione degli autovalori più piccoli 
	($\lambda_{\min}$): Lanczos converge più rapidamente agli estremi dello spettro con il 
	massimo salto relativo; per estrarre con precisione anche $\lambda_{\min}$ su matrici mal 
	condizionate, basta aumentare max_krylov oppure applicare Lanczos all'operatore inverso 
	$w = A^{-1} v$ risolto tramite matsp_conjgrad (tecnica Shift-and-Invert Lanczos).
	*/
	
	matsp *A_sp = matsp_new(100, 100, 300);
	mat *eigvals = NULL;
	mat *eigvecs = NULL;
	
	/* Esempio: Laplaciano 1D tridiagonale (simmetrico definito positivo) */
	for (i = 0; i < 100; i++) {
	    matsp_set(A_sp, i, i, 2.0);
	    if (i > 0)  matsp_set(A_sp, i, i - 1, -1.0); // diagonale inferiore pari a -1
	    if (i < 99) matsp_set(A_sp, i, i + 1, -1.0); // diagonale superiore
	    // gli if servono per le partin iniziale e finale delle diagonali (evita i<0 e i>99)
	    /* secondo internet il laplaciano 1D e':
	    [ -2  1  0  0 ... ]
	    [  1 -2  1  0 ... ]
	    [  0  1 -2  1 ... ]
	    [  0  0  1 -2 ... ]*/
	}
	/*
	autovalori:
	lambda_k = 2 - 2*cos( k*pi/(N+1) )
	con k = 1,2,3,...,N
	se N = 100 : lambda_N = 2 - 2*cos(N*pi/(N+1)) = 3.999032565
	gli altri sono: 3.999013121, 3.998993085, 3.998972432, 3.998951138, ...
	ovvero variano da 0 a 4
	*/
	/*
	autovettori:
	Le componenti dell'j-esimo elemento del k-esimo autovettore (v^{(k)}) sono date da:
	v_{j}^{(k)}=sin \left(\frac{jk\pi }{N+1}\right),\quad j=1,\dots ,N
	*/
	
	/* Estrae i 4 autovalori piu' grandi in modulo e i relativi autovettori
	 * usando uno spazio di Krylov di dimensione 30 */
	 /* Con m = 90 passi di Krylov su n = 100 raggiunge tolerance = 1e-10 */
	eigvals = matsp_eigen_lanczos(A_sp, 4, 150, &eigvecs, 1e-10);
	
//	matsp_print_COO(A_sp);
	if (!eigvals) {
	    printf("Errore allocazione/input: slap_errno = %d\n", slap_errno);
	} else {
	    if (slap_errno == SLAP_ERR_CONVERGENCE) {
	        printf("Attenzione: tolleranza non raggiunta, aumentare max_krylov.\n");
	    }
	    printf("Primi quattro autovalori:\n");
	    mat_print(eigvals);
	}
//	if (eigvals && slap_errno == SLAP_OK) {
//	    mat_print(eigvals); /* 4 x 1 */
//	    mat_print(eigvecs); /* 100 x 4 */
//	}
	/*
	non va in crash, ma esce con slap_errno = SLAP_ERR_CONVERGENCE, facendo saltare silenziosamente il blocco 
	if (eigvals && slap_errno == SLAP_OK) nell'esempio.Perché succede su quel caso di testIl Laplaciano 1D 
	$100 \times 100$ ha uno spettro molto addensato agli estremi 
	($\lambda_j = 4 \sin^2\!\left(\frac{j\pi}{202}\right)$):$\lambda_{100} \approx 3.99903$$\lambda_{99} 
	\approx 3.99613$$\lambda_{98} \approx 3.99129$$\lambda_{97} \approx 3.98452$Con una separazione relativa 
	così piccola ($\approx 7 \times 10^{-4}$), max_krylov = 30 passi di Lanczos riducono il residuo di Ritz 
	solo intorno a $\sim 10^{-2}$, senza riuscire a raggiungere tolerance = 1e-10. Di conseguenza la funzione 
	restituisce comunque le stime in eigvals, ma imposta slap_errno = SLAP_ERR_CONVERGENCE.
	*/
	
	/*
	(Nota: in matsp_eigen_lanczos, se m = 90 e n = 100, il buffer V occupa 90 * 100 * 8 = 72000 byte: 
	su sistemi moderni a 32/64-bit funziona senza problemi, mentre su MS-DOS a 16-bit supererebbe il limite 
	di 64 KB per singola malloc, nel qual caso conviene tenere n * m <= 8000).
	*/
	
	mat_free(eigvals);
	mat_free(eigvecs);
	matsp_free(A_sp);
	
	mat_free(x);
	mat_free(b);
	matsp_free(A);
}
