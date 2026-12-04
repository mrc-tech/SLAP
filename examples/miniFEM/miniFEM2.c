/*
gcc -ansi mensola.c -o mensola -lm
./mensola 5
*/
#include <stdio.h>
#include <stdlib.h>
#include "../../include/SLAP.h"

int main(int argc, char *argv[]) {
    static const double b[4][4] = {
        { 12,  6, -12,  6}, {  6,  4,  -6,  2},
        {-12, -6,  12, -6}, {  6,  2,  -6,  4}
    };
    int N = (argc > 1 && atoi(argv[1]) > 0) ? atoi(argv[1]) : 5;
    int ndof = 2*(N+1), e, i, j, r, c;
    double L = 2.0, E_ = 210e9, Iz = 5e-6, P = -1000.0;
    double h = L/N, k = E_*Iz/(h*h*h), s[4];
    mat *K = mat_new(ndof, ndof), *F = mat_new(ndof, 1), *Lc, *u;

    s[0] = 1.0; s[1] = h; s[2] = 1.0; s[3] = h;
    for(e=0; e<N; e++)
        for(i=0; i<4; i++)
            for(j=0; j<4; j++){
                r = 2*e+i; c = 2*e+j;
                mat_set(K, r, c, mat_get(K, r, c) + k * b[i][j] * s[i] * s[j]);
            }

    /* Incastro al nodo 0 (w0 = 0, theta0 = 0) e carico P in punta */
    for(i=0; i<2; i++){
        for(j=0; j<ndof; j++){ mat_set(K, i, j, 0.0); mat_set(K, j, i, 0.0); }
        mat_set(K, i, i, 1.0);
    }
    mat_set(F, 2*N, 0, P);

    Lc = mat_decomp_Chol(K); // la matrice K e' simmetrica (conviene Cholesky, piu' veloce)
    if(!Lc){ slap_perror("Errore"); mat_free(K); mat_free(F); return 1; }
    u = mat_solve_Chol(Lc, F);

	if(N < 10){
	    for(i=0; i<=N; i++)
	        printf("Nodo %2d (x=%4.2f m): w = %+.4f mm, theta = %+.6f rad\n",
	               i, i*h, mat_get(u, 2*i, 0)*1e3, mat_get(u, 2*i+1, 0));
	}else{
		printf("Nodo %2d (x=%4.2f m): w = %+.4f mm, theta = %+.6f rad\n",
	               N, N*h, mat_get(u, 2*N, 0)*1e3, mat_get(u, 2*N+1, 0));
	}

    mat_free(K); mat_free(F); mat_free(Lc); mat_free(u);
    return 0;
}
