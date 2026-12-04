/*
	QR decomposition via Modified Gram-Schmidt
*/

//#include "Gauss.h" solvebkw??


typedef struct _mat_qr {
	mat *Q;
	mat *R;
} mat_qr;


mat_qr* mat_qr_new(void)
{
	mat_qr *qr = (mat_qr*)malloc(sizeof(*qr));
	if(!qr){ SLAP_FAIL(SLAP_ERR_MEM, "mat_qr_new", "failed to allocate mat_qr"); return NULL; }
	qr->Q = NULL;
	qr->R = NULL;
	SLAP_SUCCESS();
	return qr;
}

void mat_qr_free(mat_qr *qr)
{
	if(qr){
		if(qr->Q) mat_free(qr->Q);
		if(qr->R) mat_free(qr->R);
		free(qr);
	}
}






//mat_qr* mat_qr_solve(mat *m)
//{
//	// find the QR decomposition of the matrix m
//	mat_qr *qr = mat_qr_new();
//	mat *Q = mat_copy(m);
//	mat *R = mat_new(m->n_rows, m->n_cols); // n_cols and n_rows have to be equal
//	
//	int j, k;
//	TYPE l2norm;
//	mat *rkj = mat_new(1,1); // scalar MEMORY ALLOCATED!!!!
//	mat *aj, *qk;
//	for(j=0; j<m->n_cols; j++){
//		aj = mat_getcol(m, j); // j-th column of the matrix m
//		for(k=0; k<j; k++){
//			rkj = mat_mul(mat_transpose(mat_getcol(m,j)), mat_getcol(Q,k)); // scalar product MEMORY LEAKAGE
//			R->data[k*R->n_cols+j] = rkj->data[0];
//			qk = mat_getcol(Q, k);
//			mat_col_smul_r(qk, 0, rkj->data[0]);
//			mat_sub_r(aj, qk);
//			mat_free(rkj); mat_free(qk); // free rjk and qk each iteration
//		}
//		for(k=0; k<Q->n_rows; k++) Q->data[k*Q->n_cols+j] = aj->data[k]; // set the j-th column of Q
//		l2norm = mat_l2norm(mat_getcol(Q, j)); // L2-norm (Euclidean) o the j-th column of Q MEMORY LEAKAGE!!!!!
//		mat_col_smul_r(Q, j, 1/l2norm); // divide by the norm
//		R->data[j*R->n_cols+j] = l2norm;
//		mat_free(aj);
//	}
//	qr->Q = Q;
//	qr->R = R;
//	return qr;
//}


mat_qr* mat_decomp_qr(const mat *m) 
{
	mat_qr *qr;
	unsigned int i, j, k;
	unsigned int rows;
	unsigned int cols;
	TYPE norm_sq, norm, dot_product;
	
	if(!m){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
	if(m->n_cols == 0 || m->n_rows == 0) return NULL; // Controlli di sicurezza di base ????
	if(m->n_rows < m->n_cols){ SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }
	
	rows = m->n_rows;
	cols = m->n_cols;
	
	qr = (mat_qr *)malloc(sizeof(mat_qr));
	if(!qr){ SLAP_SET_ERR(SLAP_ERR_MEM); return NULL; }
	
	qr->Q = mat_copy(m); // Q inizia come una copia speculare di A (m) e verra' modificata "in-place"
	// R e' una matrice triangolare superiore.
	// Nota: idealmente R per una decomposizione "thin" e' di dimensioni (n_cols x n_cols).
	// Mantengo le dimensioni originali per non rompere il resto del tuo codice.
//	qr->R = mat_new(m->n_rows, m->n_cols); // mat_new(cols, cols) ???
	qr->R = mat_new(cols, cols); // NEI CALCOLI SUCCESSIVI ASSUME R QUADRATA, MA SARA' CORRETTO?????
	if(!qr->Q || !qr->R){ mat_qr_free(qr); return NULL; }
	
	// Modified Gram-Schmidt (MGS) Algorithm
	// (in-place on Q, zero inner allocations)
	/* Il passaggio dalla versione Gram-Schmidt Classica (CGS) alla Gram-Schmidt Modificata (MGS)
	consiste in una sottile differenza matematica . Nel metodo Classico, calcoli tutte le proiezioni
	rispetto ai vettori originali. Nel metodo Modificato, aggiorni i vettori in place mano a mano che
	trovi le basi ortogonali, riducendo immensamente l'errore di arrotondamento (cancellazione numerica). */
	for(k=0; k<cols; k++){
		// 1. Calcolo della norma L2 della colonna k-esima di Q
		norm_sq = (TYPE)0.0;
		for(i=0; i<rows; i++) {
			TYPE v = qr->Q->data[i*cols+k];
			norm_sq += v * v;
		}
		norm = sqrt(norm_sq); // ATTENZIONE: sqrt non ritorna TYPE

		// Prevenzione della divisione per zero in caso di matrici singolari/dipendenti
		if(norm < SLAP_MIN_COEF){
			mat_qr_free(qr);
			SLAP_SET_ERR(SLAP_ERR_SINGULAR);
			return NULL;
		}
		
		qr->R->data[k*cols+k] = norm; // R_{k,k} = ||q_k||
		for(i=0; i<rows; i++) qr->Q->data[i*cols+k] /= norm; // Normalizzazione della colonna k-esima di Q: q_k = v_k / ||v_k||
//		if(norm < SLAP_ALMOST_ZERO){
//			// Se la colonna e' un vettore nullo, evitiamo NaN e saltiamo la normalizzazione
//			norm = 1.0; // QUESTO CONTROLLO PENSO SIA SBAGLIATO e comunque anche inutile, perche' gia' lo facciamo prima
//		}else{
//			// 2. Normalizzazione della colonna k-esima di Q: q_k = v_k / ||v_k||
//			for(i=0; i<rows; i++) qr->Q->data[i*cols+k] /= norm;
//		}

		// 3. Ortogonalizzazione di tutte le colonne successive j contro la colonna ortogonale k
		for(j=k+1; j<cols; j++){
			dot_product = (TYPE)0.0;
			
			// Prodotto scalare: R_{k,j} = q_k^T * v_j
			for(i=0; i<rows; i++) dot_product += qr->Q->data[i*cols+k] * qr->Q->data[i*cols+j];
			qr->R->data[k*cols+j] = dot_product;

			// Sottrazione della proiezione: v_j = v_j - R_{k,j} * q_k
			for(i=0; i<rows; i++) qr->Q->data[i*cols+j] -= dot_product * qr->Q->data[i*cols+k];
		}
	}
	
	SLAP_SET_ERR(SLAP_OK);
	return qr;
}
/*
- Zero Allocazioni all'interno del ciclo: La tua versione originale chiamava mat_getcol, mat_transpose, e mat_mul decine o centinaia di volte. Sotto al cofano, il C invocava malloc e free a ripetizione, operazione lentissima e prona alla frammentazione della memoria. Qui allochiamo solo Q e R in partenza: zero malloc nascoste nel core loop.
- Accesso diretto in Memoria (Pointer Math): Accedendo ai valori con Q->data[i * cols + j], facciamo calcoli scalari purissimi. Il compilatore (anche quelli vecchi per MS-DOS) riesce a ottimizzare o vettorizzare questi cicli nativamente (se compili con -O2 o -O3 in GCC).
- Stabilita' (MGS): Noterai che l'indice j parte da k + 1 (guarda avanti) e modifichiamo direttamente Q per sottrarre le componenti. Questo e' l'algoritmo Modified Gram-Schmidt, che preserva l'ortogonalita' della matrice $Q$ molto meglio rispetto alla versione in cui k va da 0 a j.
- Gestione dello zero: Ho aggiunto un controllo if (l2norm < SLAP_MIN_COEF). Senza questo, se calcoli il QR di una matrice non a rango massimo (con vettori linearmente dipendenti), divideresti per zero ottenendo NaN in tutta la matrice.
*/


mat *mat_solve_qr(const mat_qr *qr, const mat *b)
{
	mat *x;
	TYPE *qtb;
	unsigned int rows, cols, i, j;
	TYPE sum;
	
	if(!qr || !b || !qr->Q || !qr->R){ SLAP_FAIL(SLAP_ERR_NULL, "mat_solve_qr", "NULL QR decomposition or vector b"); return NULL; }
	
	rows = qr->Q->n_rows;
	cols = qr->Q->n_cols;
	if(b->n_rows != rows || b->n_cols != 1){ SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }
	
	x = mat_new(cols, 1);
	qtb = (TYPE *)malloc(cols * sizeof(TYPE));
	if(!x || !qtb){
		mat_free(x);
		free(qtb);
		SLAP_SET_ERR(SLAP_ERR_MEM);
		return NULL;
	}
	
	/* Compute Q^T * b directly without transposing Q */
	for(j=0; j<cols; j++){
		sum = (TYPE)0.0;
		for(i=0; i<rows; i++) sum += qr->Q->data[i * cols + j] * b->data[i];
		qtb[j] = sum;
	}
	
	/* Backward substitution: R * x = Q^T * b */ // METTERE LA FUNZIONE SOLVE_BKW???
	// METTERE FUNZIONI solvebkw??? Oppure e' meglio questa implementazione???
	for(i=cols; i-->0; ){
		if(SLAP_FABS(qr->R->data[i * cols + i]) < SLAP_ALMOST_ZERO){
			mat_free(x);
			free(qtb);
			SLAP_FAIL(SLAP_ERR_SINGULAR, "mat_solve_qr", "R is singular");
			return NULL;
		}
		sum = qtb[i];
		for(j=i+1; j<cols; j++) sum -= qr->R->data[i * cols + j] * x->data[j];
		x->data[i] = sum / qr->R->data[i * cols + i];
	}
	
	free(qtb);
	SLAP_SET_ERR(SLAP_OK);
	return x;
}



//mat_qr* mat_qr_solve(const mat *m) // without memory leakage
//{
//	// find the QR decomposition of the matrix m
//	mat_qr *qr = mat_qr_new();
//	mat *Q = mat_copy(m);
//	mat *R = mat_new(m->n_rows, m->n_cols); // n_cols and n_rows have to be equal
//	
//	int j, k;
//	TYPE l2norm;
//	mat *rkj; // scalar
//	mat *aj, *qk; // column vectors of A and Q
//	mat *tmp1, *tmp2; // temporary matrices for correct memory menagement
//	for(j=0; j<m->n_cols; j++){
//		aj = mat_getcol(m, j); // j-th column of the matrix m
//		for(k=0; k<j; k++){
//			tmp1 = mat_getcol(m,j); mat_transpose_r(tmp1); // transpose of the j-th column of matrix m (row-vector)
//			tmp2 = mat_getcol(Q,k); // k-th column of the matrix Q (column-vector)
//			rkj = mat_mul(tmp1, tmp2); // scalar product
//			mat_free(tmp1); mat_free(tmp2); // free temp mem
//			R->data[k*R->n_cols+j] = rkj->data[0];
//			qk = mat_getcol(Q, k);
//			mat_col_smul_r(qk, 0, rkj->data[0]);
//			mat_sub_r(aj, qk);
//			mat_free(rkj); mat_free(qk); // free rjk and qk each iteration
//		}
//		for(k=0; k<Q->n_rows; k++) Q->data[k*Q->n_cols+j] = aj->data[k]; // set the j-th column of Q
//		tmp1 = mat_getcol(Q, j); // j-th column of Q
//		l2norm = mat_l2norm(tmp1); // L2-norm (Euclidean)
//		mat_free(tmp1); // free temp mem
//		mat_col_smul_r(Q, j, 1/l2norm); // divide by the norm
//		R->data[j*R->n_cols+j] = l2norm;
//		mat_free(aj);
//	}
//	qr->Q = Q;
//	qr->R = R;
//	return qr;
//}


