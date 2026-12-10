/*
 * Trova l'autovalore piu' vicino a 'shift' (con shift = 0 trova il minimo in modulo)
 * e il relativo autovettore tramite Inverse Iteration.

Con shift = 0.0, trova l'autovalore piu' piccolo in modulo ($\lambda_{\min}$), 
fondamentale ad esempio per stimare il numero di condizionamento 
$\kappa(A) = \vert{}\lambda_{\max}\vert{} / \vert{}\lambda_{\min}\vert{}$ 
o verificare la singolarita'.

Con shift = sigma, trova l'autovalore piu' vicino a $\sigma$ e il suo autovettore.

Poiche' $(A - \sigma I)$ resta costante durante le iterazioni, 
la fattorizzazione LU viene eseguita una sola volta fuori dal ciclo.   

 */
TYPE eigen_inverse_method(const mat *A, TYPE shift, mat *eigenvec_out,
                          TYPE tolerance, unsigned int max_iter)
{
    unsigned int n, i, iter;
    mat *A_shifted, *v, *w;
    mat_lup *lu;
    TYPE lambda = (TYPE)0.0, lambda_old = (TYPE)0.0, norm, tol, dot;
    short converged = 0;

    if (!A) { SLAP_SET_ERR(SLAP_ERR_NULL); return (TYPE)0.0; }
    if (A->n_rows != A->n_cols) { SLAP_SET_ERR(SLAP_ERR_DIM); return (TYPE)0.0; }

    n = A->n_rows;
    tol = (tolerance > (TYPE)0.0) ? tolerance : SLAP_MIN_COEF;
    if (max_iter == 0) max_iter = 1000;

    /* Costruisce A_shifted = A - shift * I */
    A_shifted = mat_copy(A);
    if (!A_shifted) return (TYPE)0.0;
    for (i = 0; i < n; i++) A_shifted->data[i * n + i] -= shift;

    /* Fattorizzazione LU eseguita una sola volta */
    lu = mat_decomp_lup(A_shifted);
    mat_free(A_shifted);
    if (!lu) return (TYPE)0.0; /* Se singolare, 'shift' e' gia' un autovalore esatto */

    v = mat_new(n, 1);
    if (!v) {
        mat_lup_free(lu);
        return (TYPE)0.0;
    }

    for (i = 0; i < n; i++) v->data[i] = (TYPE)1.0 + (TYPE)0.1 * (TYPE)i;
    norm = mat_l2norm(v);
    for (i = 0; i < n; i++) v->data[i] /= norm;

    for (iter = 0; iter < max_iter; iter++) {
        /* Risolve (A - shift*I) * w = v */
        w = mat_solve_lup(lu, v);
        if (!w) {
            mat_free(v);
            mat_lup_free(lu);
            return (TYPE)0.0;
        }

        /* Autovalore stimato tramite quoziente di Rayleigh inverso:
         * v^T * w = v^T * (A - shift*I)^(-1) * v ~= 1 / (lambda - shift) */
        dot = (TYPE)0.0;
        for (i = 0; i < n; i++) dot += v->data[i] * w->data[i];

        if (SLAP_FABS(dot) < SLAP_ALMOST_ZERO) {
            mat_free(w);
            break;
        }
        lambda = shift + ((TYPE)1.0 / dot);

        norm = mat_l2norm(w);
        if (norm < SLAP_ALMOST_ZERO) {
            mat_free(w);
            break;
        }
        for (i = 0; i < n; i++) v->data[i] = w->data[i] / norm;
        mat_free(w);

        if (iter > 0 && SLAP_FABS(lambda - lambda_old) <= tol * ((TYPE)1.0 + SLAP_FABS(lambda))) {
            converged = 1;
            break;
        }
        lambda_old = lambda;
    }

    if (eigenvec_out && eigenvec_out->n_rows == n && eigenvec_out->n_cols == 1) {
        for (i = 0; i < n; i++) eigenvec_out->data[i] = v->data[i];
    }

    mat_free(v);
    mat_lup_free(lu);

    if (!converged) SLAP_SET_ERR(SLAP_ERR_CONVERGENCE);
    else SLAP_SET_ERR(SLAP_OK);

    return lambda;
}
