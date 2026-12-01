/*
	Cholesky factorization (decomposition)
	
	A = L * L^T
		A : symmetric positive-definite (SPD) square matrix
		L : lower triangular matrix with strictly positive diagonal entries
*/
#ifndef SLAP_CHOLESKY
#define SLAP_CHOLESKY


/*
 * Calcola la fattorizzazione di Cholesky A = L * L^T
 * utilizzando l'algoritmo di Cholesky-Banachiewicz (per righe).
 * Restituisce NULL e imposta slap_errno se A non e' quadrata,
 * non e' simmetrica oppure non e' definita positiva.
 */
mat* mat_chol_solve(const mat *A)
{
	mat *L; // matrice triangolare inferiore (output)
	unsigned int n, i, j, k;
	TYPE sum, diag_val, aij, aji, tol;

	if(!A){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
	if(A->n_rows != A->n_cols){ SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }

	n = A->n_rows;

	/* 1. Verifica preliminare di simmetria: A_{i,j} == A_{j,i}
	 * Tolleranza scalata sulla grandezza degli elementi per gestire
	 * matrici con ordini di grandezza elevati (es. A = B^T * B). */
	for(i=0; i<n; i++) {
		for(j=i+1; j<n; j++) {
			aij = A->data[i * n + j];
			aji = A->data[j * n + i];
			tol = SLAP_MIN_COEF * ((TYPE)1.0 + SLAP_FABS(aij) + SLAP_FABS(aji));
			if(SLAP_FABS(aij - aji) > tol){ SLAP_SET_ERR(SLAP_ERR_NOT_SPD); return NULL; }
		}
	}
	
	/* mat_new usa calloc: la parte triangolare superiore e' gia' a 0.0 */
	L = mat_new(n, n);
	if(!L){ return NULL; }
	
	/* 2. Ciclo principale per righe (cache-friendly in row-major) */
	for(i=0; i<n; i++){
		/* 2a. Calcolo degli elementi sottodiagonali L_{i,j} con j < i */
		for(j=0; j<i; j++){
			sum = (TYPE)0.0;
			/* Entrambi gli accessi scorrono contiguamente sulle righe i e j */
			for(k=0; k<j; k++) sum += L->data[i * n + k] * L->data[j * n + k];
			L->data[i * n + j] = (A->data[i * n + j] - sum) / L->data[j * n + j];
		}
		/* 2b. Calcolo dell'elemento diagonale L_{i,i} */
		sum = (TYPE)0.0;
		for (k = 0; k < i; k++) {
			TYPE lik = L->data[i * n + k];
			sum += lik * lik;
		}
		diag_val = A->data[i * n + i] - sum;
		/* Se diag_val <= 0, la matrice non e' definita positiva */
		if (diag_val <= SLAP_MIN_COEF) {
			mat_free(L);
			SLAP_SET_ERR(SLAP_ERR_NOT_SPD);
			return NULL;
		}
		L->data[i * n + i] = SLAP_SQRT(diag_val);
	}
	
	SLAP_SET_ERR(SLAP_OK);
	return L;
}


/*
 * Risolve il sistema lineare A * x = b sfruttando A = L * L^T.
 */
mat* mat_solve_chol(const mat *L, const mat *b)
{
	mat *x;
	TYPE *y;
	unsigned int n, i, j;
	TYPE sum;

	if(!L || !b){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }

	n = L->n_rows;
	if (L->n_cols != n || b->n_rows != n || b->n_cols != 1) {
		SLAP_SET_ERR(SLAP_ERR_DIM);
		return NULL;
	}

	x = mat_new(n, 1);
	y = (TYPE *)malloc(n * sizeof(TYPE));
	if (!x || !y) {
		mat_free(x);
		free(y);
		SLAP_SET_ERR(SLAP_ERR_MEM);
		return NULL;
	}

	/* 1. Sostituzione in avanti: L * y = b */
	for (i = 0; i < n; i++) {
		sum = b->data[i];
		for (j=0; j<i; j++) sum -= L->data[i * n + j] * y[j];
		y[i] = sum / L->data[i * n + i];
	}

	/* 2. Sostituzione all'indietro: L^T * x = y
	 * Si accede a (L^T)_{i,j} = L_{j,i} senza allocare la trasposta */
	for (i = n; i-- > 0; ) {
		sum = y[i];
		for (j = i + 1; j < n; j++) sum -= L->data[j * n + i] * x->data[j];
		x->data[i] = sum / L->data[i * n + i];
	}

	free(y);
	SLAP_SET_ERR(SLAP_OK);
	return x;
}





#endif /* SLAP_CHOLESKY */
