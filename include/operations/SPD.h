/*
 * Verifica se la matrice A e' Simmetrica Definita Positiva (SPD).
 * Restituisce 1 se SPD, 0 altrimenti.
 * Imposta slap_errno a SLAP_OK se il test e' stato eseguito correttamente,
 * oppure a SLAP_ERR_NULL / SLAP_ERR_DIM se l'input non e' valido.
 */
short mat_is_spd(const mat *A)
{
	unsigned int n, i, j;
	TYPE aii, ajj, aij, aji, sqrt_aii, tol;
	mat *L;

	if(!A){ SLAP_SET_ERR(SLAP_ERR_NULL); return 0; }
	if(A->n_rows != A->n_cols){ SLAP_SET_ERR(SLAP_ERR_DIM); return 0; }

	n = A->n_rows;

	/* Filtro rapido O(n): tutti gli elementi diagonali devono essere > 0 */
	for(i=0; i<n; i++){ if(A->data[i*n+i] <= SLAP_MIN_COEF){ SLAP_SET_ERR(SLAP_OK); return 0; } }

	/* Filtro rapido O(n^2) senza allocazioni:
	 * verifica simmetria e minori principali 2x2 (|A_ij| < sqrt(A_ii * A_jj)) */
	for(i=0; i<n; i++){
		aii = A->data[i*n+i];
		sqrt_aii = SLAP_SQRT(aii);

		for(j=i+1; j<n; j++){
			aij = A->data[i*n+j];
			aji = A->data[j*n+i];
			tol = SLAP_MIN_COEF * ((TYPE)1.0 + SLAP_FABS(aij) + SLAP_FABS(aji));

			if(SLAP_FABS(aij - aji) > tol){ SLAP_SET_ERR(SLAP_OK); return 0; }

			ajj = A->data[j * n + j];
			if(SLAP_FABS(aij) >= sqrt_aii * SLAP_SQRT(ajj)){ SLAP_SET_ERR(SLAP_OK); return 0; }
		}
	}

	/* Verifica definitiva O(n^3 / 3) tramite Cholesky */
	L = mat_decomp_Chol(A);
	if(!L){ SLAP_SET_ERR(SLAP_OK); return 0; }

	mat_free(L);
	SLAP_SET_ERR(SLAP_OK);
	return 1;
}
