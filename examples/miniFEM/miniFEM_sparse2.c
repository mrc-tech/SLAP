#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(int argc, char *argv[]) {
    /* Nodo locale 0 = estremo destro (verso punta), nodo locale 1 = sinistro (verso incastro) */
    static const double b[4][4] = {
        { 12, -6, -12, -6}, { -6,  4,   6,  2},
        {-12,  6,  12,  6}, { -6,  2,   6,  4}
    };
    int N = (argc > 1 && atoi(argv[1]) > 0) ? atoi(argv[1]) : 1000;
    int ndof = 2 * (N + 1), e, i, j, p, step;
    double L = 2.0, E_ = 210e9, Iz = 5e-6, P = -1000.0;
    double h = L / N, k = E_ * Iz / (h * h * h), sc[4], s;
    double (*K)[4] = calloc((size_t)ndof, sizeof(*K));
    double *u      = calloc((size_t)ndof, sizeof(*u));

    if (!K || !u) { fprintf(stderr, "Memoria insufficiente\n"); free(K); free(u); return 1; }
    sc[0] = 1.0; sc[1] = h; sc[2] = 1.0; sc[3] = h;

    /* 1. Assemblaggio del triangolo inferiore a banda (nodo 0 = punta, nodo N = incastro) */
    for (e = 0; e < N; e++)
        for (i = 0; i < 4; i++)
            for (j = 0; j <= i; j++)
                K[2 * e + i][i - j] += k * b[i][j] * sc[i] * sc[j];

    /* 2. Carico P in punta (nodo 0, GdL 0) e incastro al nodo N (GdL 2*N, 2*N+1) */
    u[0] = P;
    K[2 * N][0] = K[2 * N + 1][0] = 1.0;
    K[2 * N][1] = K[2 * N][2] = K[2 * N][3] = 0.0;
    K[2 * N + 1][1] = K[2 * N + 1][2] = K[2 * N + 1][3] = 0.0;

    /* 3. Fattorizzazione di Cholesky a banda in-place (K -> L) */
    for (i = 0; i < ndof; i++)
        for (j = (i > 3 ? i - 3 : 0); j <= i; j++) {
            s = K[i][i - j];
            for (p = (i > 3 ? i - 3 : 0); p < j; p++)
                s -= K[i][i - p] * K[j][j - p];
            if (i == j) {
                if (s <= 0.0) { fprintf(stderr, "Matrice non def. pos.\n"); free(K); free(u); return 1; }
                K[i][0] = sqrt(s);
            } else {
                K[i][i - j] = s / K[j][0];
            }
        }

    /* 4. Sostituzione avanti (L*y = F) e indietro (L^T*u = y) */
    for (i = 0; i < ndof; i++) {
        for (s = u[i], j = (i > 3 ? i - 3 : 0); j < i; j++) s -= K[i][i - j] * u[j];
        u[i] = s / K[i][0];
    }
    for (i = ndof - 1; i >= 0; i--) {
        for (s = u[i], j = i + 1; j < ndof && j <= i + 3; j++) s -= K[j][j - i] * u[j];
        u[i] = s / K[i][0];
    }

    /* 5. Stampa campionata dall'incastro (x=0, nodo N) alla punta (x=L, nodo 0) */
    step = (N > 10) ? N / 10 : 1;
    for (i = N; i >= 0; i -= step)
        printf("x = %4.2f m (nodo %7d): w = %+.6f mm, theta = %+.6f rad\n",
               (N - i) * h, i, u[2 * i] * 1e3, u[2 * i + 1]);
    if (N % step)
        printf("x = %4.2f m (nodo %7d): w = %+.6f mm, theta = %+.6f rad\n",
               L, 0, u[0] * 1e3, u[1]);

    free(K); free(u);
    return 0;
}
/*
Stabilità numerica: eliminando da 0 verso N, i pivot diagonali di Cholesky rimangono 
identici a ogni passo ($L_{2i,2i} = \sqrt{12k}$ e $L_{2i+1,2i+1} = \sqrt{k}\,h$) 
senza mai decadere come $1/N^3$; la memoria richiesta per $N = 1\,000\,000$ è di circa 80 MB 
e l'esecuzione dura poche decine di millisecondi.
*/
