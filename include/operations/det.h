
TYPE mat_det(const mat *m)
{
	mat_lup *lu;
	TYPE det;
	unsigned int i;
	
//	if (m->n_rows != m->n_cols) return 0.0; // Solo matrici quadrate LO CONTROLLA LUP_SOLVE
	
	lu = mat_decomp_lup(m);
	if(!lu) return (TYPE)0.0; // Matrice singolare (non invertibile/degenere)
	
	det = (lu->num_permutations % 2 == 0) ? (TYPE)1.0 : (TYPE)-1.0; // Se il numero di permutazioni delle righe e' dispari, il segno si inverte
	for(i=0; i<lu->U->n_rows; i++)det *= lu->U->data[i * lu->U->n_cols + i];
	
	mat_lup_free(lu);
	SLAP_SUCCESS();
	return det;
}



/*
 * Calcola det(A) = (prod_i L_{i,i})^2 in tempo O(n) a partire dalla decomposizione di Cholesky
 */
TYPE mat_det_Chol(const mat *m)
{
	unsigned int n, i;
	TYPE prod = (TYPE)1.0;
	mat *L;

	if(!m){ SLAP_FAIL(SLAP_ERR_NULL, "mat_det_Chol", "input matrix is NULL"); return (TYPE)0.0; }
	L = mat_decomp_Chol(m);
	if(!L) return (TYPE)0.0; /* Se mat_decomp_Chol fallisce, conserva il codice e il messaggio originali */

	n = L->n_rows;
	for(i=0; i<n; i++) prod *= L->data[i * n + i]; // prodotto degli elementi della diagonale
	
	mat_free(L); /* Evita il memory leak */
	SLAP_SUCCESS();
	return prod * prod;
}


