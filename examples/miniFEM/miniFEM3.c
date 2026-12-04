#include <stdio.h>
#include <stdlib.h>
#include "../../include/SLAP.h"

int main(int argc, char *argv[]) {
    static const TYPE b[4][4] = {
        { 12,  6, -12,  6}, {  6,  4,  -6,  2},
        {-12, -6,  12, -6}, {  6,  2,  -6,  4}
    };
    unsigned int N = (argc > 1 && atoi(argv[1]) > 0) ? (unsigned int)atoi(argv[1]) : 50;
    unsigned int ndof = 2 * (N + 1), e, i, j, r, c;
    TYPE L = 2.0, E_ = 210e9, Iz = 5e-6, P = -1000.0;
    TYPE h = L / (TYPE)N, k = E_ * Iz / (h * h * h), sc[4];
    matsp *K = matsp_new(ndof, ndof, 6 * ndof);
    mat *F = mat_new(ndof, 1), *u;

    sc[0] = 1.0; sc[1] = h; sc[2] = 1.0; sc[3] = h;
    for (e = 0; e < N; e++)
        for (i = 0; i < 4; i++)
            for (j = 0; j < 4; j++) {
                r = 2 * e + i; c = 2 * e + j;
                matsp_set(K, r, c, matsp_get(K, r, c) + k * b[i][j] * sc[i] * sc[j]);
            }

    /* Incastro al nodo 0 (GdL 0, 1) e carico P in punta */
    for (i = 0; i < 2; i++) {
        for (j = 0; j < 4; j++) { matsp_set(K, i, j, 0.0); matsp_set(K, j, i, 0.0); }
        matsp_set(K, i, i, 1.0);
    }
    mat_set(F, 2 * N, 0, P);

    u = matsp_conjgrad(K, F, 1e-12, 20 * N * N);
    if (!u || slap_errno != SLAP_OK) { slap_perror("Errore"); return 1; }

    printf("Punta (x=%.2f m): w = %+.4f mm (esatto %+.4f), theta = %+.6f rad\n",
           (double)L, (double)(mat_get(u, 2 * N, 0) * 1e3),
           (double)(P * L * L * L / (3.0 * E_ * Iz) * 1e3),
           (double)mat_get(u, 2 * N + 1, 0));

    matsp_free(K); mat_free(F); mat_free(u);
    return 0;
}
