#include <stdio.h>
#include <math.h>
#include "../../include/SLAP.h"

/*
          Nodo 2 (2.0, 1.5)
             | F_y = -10 kN
            / \
    Asta 1 /   \ Asta 2
          /     \
   (0,0) o-------o (4.0, 0)
  Nodo 0  Asta 0  Nodo 1
 [cerniera]     [carrello]
*/

#define NN   3          /* Numero di nodi */
#define NE   3          /* Numero di aste */
#define NDOF (2 * NN)   /* Gradi di liberta' totali (ux, uy per nodo) */

int main(void) {
    /* 1. Geometria, materiale (acciaio) e vincoli */
    double E_ = 210e9, A = 1e-3;                                  /* E = 210 GPa, A = 10 cm^2 */
    double xy[NN][2]   = { {0.0, 0.0}, {4.0, 0.0}, {2.0, 1.5} }; /* Coordinate [m] */
    int    elem[NE][2] = { {0, 1}, {0, 2}, {1, 2} };             /* Connettivita' aste */
    int    fix[NDOF]   = { 1, 1,   0, 1,   0, 0 };               /* N0: ux=uy=0, N1: uy=0 */
    int i, j, e, d, n;

    mat *K = mat_new(NDOF, NDOF);
    mat *F = mat_new(NDOF, 1);
    mat_set(F, 5, 0, -10000.0); /* Forza verticale Fy = -10 kN sul nodo 2 (GdL 5) */

    /* 2. Assemblaggio della matrice di rigidezza globale K */
    for (e = 0; e < NE; e++) {
        int n1 = elem[e][0], n2 = elem[e][1];
        double dx = xy[n2][0] - xy[n1][0], dy = xy[n2][1] - xy[n1][1];
        double L = sqrt(dx*dx + dy*dy), c = dx / L, s = dy / L, k = E_ * A / L;
        double v[4] = { -c, -s, c, s };
        int dof[4]  = { 2*n1, 2*n1+1, 2*n2, 2*n2+1 };

        for (i = 0; i < 4; i++)
            for (j = 0; j < 4; j++)
                mat_set(K, dof[i], dof[j], mat_get(K, dof[i], dof[j]) + k * v[i] * v[j]);
    }

    /* 3. Applicazione vincoli: azzera riga/colonna e imposta 1 sulla diagonale */
    for (d = 0; d < NDOF; d++) {
        if (!fix[d]) continue;
        for (i = 0; i < NDOF; i++) { mat_set(K, d, i, 0.0); mat_set(K, i, d, 0.0); }
        mat_set(K, d, d, 1.0);
        mat_set(F, d, 0, 0.0); // reazione vincolare nulla nel DoF svincolato
    }

    /* 4. Risoluzione del sistema K * u = F tramite Cholesky */
    mat *L_chol = mat_decomp_Chol(K);
    if (!L_chol) { slap_perror("Errore"); mat_free(K); mat_free(F); return 1; }
    mat *u = mat_solve_Chol(L_chol, F);

    /* 5. Stampa spostamenti nodali e sforzi assiali */
    printf("Spostamenti [mm]:\n");
    for (n = 0; n < NN; n++)
        printf("  Nodo %d: ux = %+.4f, uy = %+.4f\n",
               n, mat_get(u, 2*n, 0) * 1e3, mat_get(u, 2*n+1, 0) * 1e3);

    printf("\nSforzi assiali [N] (+ trazione, - compressione):\n");
    for (e = 0; e < NE; e++) {
        int n1 = elem[e][0], n2 = elem[e][1];
        double dx = xy[n2][0] - xy[n1][0], dy = xy[n2][1] - xy[n1][1];
        double L = sqrt(dx*dx + dy*dy), c = dx / L, s = dy / L;
        double dL = c * (mat_get(u, 2*n2, 0) - mat_get(u, 2*n1, 0))
                  + s * (mat_get(u, 2*n2+1, 0) - mat_get(u, 2*n1+1, 0));
        printf("  Asta %d (%d-%d): N = %+.2f\n", e, n1, n2, (E_ * A / L) * dL);
    }

    mat_free(K); mat_free(F); mat_free(L_chol); mat_free(u);
    return 0;
}
