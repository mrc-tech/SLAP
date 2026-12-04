/*
	Eigen-analysis using iterative methods
*/
#ifndef SLAP_EIGEN_ITERATIVE
#define SLAP_EIGEN_ITERATIVE




TYPE eigen_power_method(const mat *A, mat *eigenvec_out, TYPE tolerance, unsigned int max_iter) 
{
	/* * Trova l'autovalore dominante e il suo autovettore.
	 * A: Matrice quadrata
	 * eigenvec_out: (Opzionale) Vettore colonna pre-allocato nx1 dove salvare l'autovettore
	 * tolerance: Tolleranza per la convergenza (es. 1e-6)
	 * max_iter: Limite di sicurezza (es. 1000)
	 */
	unsigned int n, i, r, c, iter;
	mat *v, *w;
	TYPE lambda = (TYPE)0.0, lambda_old = (TYPE)0.0, norm, tol;
	short converged = 0;
	
	if(!A){ SLAP_SET_ERR(SLAP_ERR_NULL); return (TYPE)0.0; }
	if(A->n_rows != A->n_cols){ SLAP_SET_ERR(SLAP_ERR_DIM); return (TYPE)0.0; } // Solo matrici quadrate
	
	n = A->n_rows;
	tol = (tolerance > (TYPE)0.0) ? tolerance : SLAP_MIN_COEF;
	if(max_iter == 0) max_iter = 1000;
	
	v = mat_new(n, 1);
	w = mat_new(n, 1);
	if(!v || !w){ mat_free(v); mat_free(w); SLAP_SET_ERR(SLAP_ERR_MEM); return (TYPE)0.0; } // errore: non riesce ad allocare i vettori

	// Inizializziamo il vettore v con tutti 1.0 e lo normalizziamo
//	for(i=0; i<n; i++) v->data[i] = 1.0;
	/* inizializza v con valori non tutti uguali per evitare che v sia ortogonale 
	all'autovettore dominante su matrici simmetriche. */
	for(i=0; i<n; i++) v->data[i] = (TYPE)(1.0 + 0.1 * (double)i);
	norm = mat_l2norm(v);
	for(i=0; i<n; i++) v->data[i] /= norm; // versore (normalizzato)

	for(iter=0; iter<max_iter; iter++){
		
		// w = A * v (Fatto "inline" per evitare malloc/free lente in DOS)
		for(r=0; r<n; r++){
			w->data[r] = 0.0;
			for(c=0; c<n; c++){
				w->data[r] += A->data[r*n+c] * v->data[c];
			}
		}

		// 3. Calcolo del Quoziente di Rayleigh (lambda = v^T * w)
		lambda = (TYPE)0.0;
		for(i=0; i<n; i++) lambda += v->data[i] * w->data[i];

		// Controllo di convergenza relativo
		if(iter>0 && SLAP_FABS(lambda - lambda_old) <= tol * ((TYPE)1.0 + SLAP_FABS(lambda))){
			converged = 1;
			break;
		}
		lambda_old = lambda;

		// Normalizziamo w per ottenere il nuovo v
		norm = mat_l2norm(w);
		if(norm < SLAP_ALMOST_ZERO){ // Evita divisioni per zero
			lambda = (TYPE)0.0;
			converged = 1;
			break;
		}
		for(i=0; i<n; i++) v->data[i] = w->data[i] / norm;
	}

	// Se l'utente ha passato un vettore output, salviamo l'autovettore
	if(eigenvec_out && eigenvec_out->n_rows == n && eigenvec_out->n_cols == 1) {
		for(i=0; i<n; i++) eigenvec_out->data[i] = v->data[i];
	}

	mat_free(v);
	mat_free(w);
	
	if(!converged) SLAP_SET_ERR(SLAP_ERR_CONVERGENCE);
	else SLAP_SET_ERR(SLAP_OK); // tutto ok.
    
	return lambda;
}


/*
 * Helper interno per eigen_subspace_iter:
 * Dato un autovalore reale 'lambda' di S (k x k) e la sua occorrenza 'occ_idx'
 * (0 per la prima occorrenza, 1 per la seconda se l'autovalore e' doppio, ecc.),
 * trova il corrispondente autovettore linearmente indipendente y di (S - lambda*I)y = 0
 * tramite eliminazione di Gauss con pivoting parziale.
 */
static void slap_small_nullvec_(unsigned int k, const TYPE *S, TYPE lambda,
                                unsigned int occ_idx, TYPE *y, TYPE tol)
{
	unsigned int i, j, r, c, piv_row, row, col, rank, free_count, target_free;
	unsigned int *piv_cols, *free_cols;
	TYPE *M, max_val, val, factor, sum, norm, thresh;

	for (i = 0; i < k; i++) y[i] = (TYPE)0.0;
	if (k == 0) return;
	if (k == 1) { y[0] = (TYPE)1.0; return; }

	M         = (TYPE *)malloc(k * k * sizeof(TYPE));
	piv_cols  = (unsigned int *)malloc(k * sizeof(unsigned int));
	free_cols = (unsigned int *)malloc(k * sizeof(unsigned int));
	if (!M || !piv_cols || !free_cols) {
		free(M); free(piv_cols); free(free_cols);
		y[occ_idx % k] = (TYPE)1.0;
		return;
	}

	/* M = S - lambda * I e stima della norma per la soglia di rango */
	max_val = (TYPE)0.0;
	for (i = 0; i < k * k; i++) {
		M[i] = S[i];
		if (SLAP_FABS(S[i]) > max_val) max_val = SLAP_FABS(S[i]);
	}
	for (i = 0; i < k; i++) {
		M[i * k + i] -= lambda;
		if (SLAP_FABS(M[i * k + i]) > max_val) max_val = SLAP_FABS(M[i * k + i]);
	}
	thresh = (tol > (TYPE)0.0 ? tol : SLAP_MIN_COEF) * ((TYPE)1.0 + max_val) * (TYPE)10.0;

	/* Riduzione a gradini (RREF parziale) con individuazione delle colonne pivot e libere */
	row = 0;
	rank = 0;
	free_count = 0;
	for (col = 0; col < k; col++) {
		if (row >= k) {
			free_cols[free_count++] = col;
			continue;
		}
		piv_row = row;
		max_val = SLAP_FABS(M[row * k + col]);
		for (r = row + 1; r < k; r++) {
			val = SLAP_FABS(M[r * k + col]);
			if (val > max_val) { max_val = val; piv_row = r; }
		}
		if (max_val <= thresh) {
			free_cols[free_count++] = col;
			continue;
		}
		if (piv_row != row) {
			for (j = col; j < k; j++) SLAP_SWAP(M[row * k + j], M[piv_row * k + j]);
		}
		piv_cols[rank] = col;
		for (r = row + 1; r < k; r++) {
			factor = M[r * k + col] / M[row * k + col];
			M[r * k + col] = (TYPE)0.0;
			for (j = col + 1; j < k; j++) M[r * k + j] -= factor * M[row * k + j];
		}
		row++;
		rank++;
	}

	/* Se per arrotondamenti numerici nessuna colonna e' scesa sotto soglia, usa l'ultima */
	if (free_count == 0) {
		free_cols[0] = k - 1;
		free_count = 1;
		if (rank == k) rank = k - 1;
	}

	/* Seleziona la variabile libera corrispondente all'occorrenza 'occ_idx' */
	target_free = free_cols[occ_idx % free_count];
	y[target_free] = (TYPE)1.0;

	/* Sostituzione all'indietro sulle righe pivot */
	for (i = rank; i-- > 0; ) {
		c = piv_cols[i];
		sum = (TYPE)0.0;
		for (j = c + 1; j < k; j++) sum += M[i * k + j] * y[j];
		if (SLAP_FABS(M[i * k + c]) > SLAP_ALMOST_ZERO) {
			y[c] = -sum / M[i * k + c];
		}
	}

	/* Normalizzazione L2 */
	sum = (TYPE)0.0;
	for (i = 0; i < k; i++) sum += y[i] * y[i];
	norm = SLAP_SQRT(sum);
	if (norm > SLAP_ALMOST_ZERO) {
		for (i = 0; i < k; i++) y[i] /= norm;
	}

	free(M);
	free(piv_cols);
	free(free_cols);
}



/*
 * Calcola i 'k' autovalori dominanti (reali) e i relativi autovettori
 * tramite Simultaneous Subspace Iteration (Block Power Method + QR).
 * - eigenvecs_out: se != NULL, riceve una matrice n x k allocata con gli autovettori
 * Ritorna un vettore colonna k x 1 con gli autovalori.

Invece di calcolare gli autovalori uno alla volta con la deflazione (che accumula errori numerici 
su matrici non simmetriche), la Subspace Iteration evolve contemporaneamente un blocco di $k$ vettori 
ortonormali $V \in \mathbb{R}^{n \times k}$ applicando ripetutamente $Z = A V$ e ri-ortogonalizzando 
con la tua mat_qr_solve.

Restituisce i $k$ autovalori dominanti (in modulo) e, opzionalmente, la matrice $n \times k$ dei 
corrispondenti autovettori (esatti per matrici simmetriche; base di Schur per matrici generiche).

 */
mat* eigen_subspace_iter(const mat *A, unsigned int k, mat **eigenvecs_out, TYPE tolerance, unsigned int max_iter)
{
	unsigned int n, i, j, m, p, pass, iter, max_idx, occ_idx;
	mat *V, *Z, *S_mat, *qr_eigs, *eigvals, *eigvecs;
	mat_qr *qr;
	TYPE *S, *y;
	TYPE tol, a_norm_sq, a_norm, sub_err_sq, sub_err, diff, sum, denom, dot, eq_tol;
	short converged = 0;

	if (!A) { SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
	if (A->n_rows != A->n_cols) { SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }

	n = A->n_rows;
	if (k == 0 || k > n) { SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }

	tol = (tolerance > (TYPE)0.0) ? tolerance : SLAP_MIN_COEF;
	if (max_iter == 0) max_iter = 1000;

	/* Norma di Frobenius di A per il test di arresto relativo */
	a_norm_sq = (TYPE)0.0;
	for (i = 0; i < n * n; i++) a_norm_sq += A->data[i] * A->data[i];
	a_norm = SLAP_SQRT(a_norm_sq);
	if (a_norm < SLAP_ALMOST_ZERO) a_norm = (TYPE)1.0;

	V = mat_new(n, k);
	eigvals = mat_new(k, 1);
	S = (TYPE *)malloc(k * k * sizeof(TYPE));
	if (!V || !eigvals || !S) {
		mat_free(V); mat_free(eigvals); free(S);
		SLAP_SET_ERR(SLAP_ERR_MEM);
		return NULL;
	}

	/* Inizializza V con colonne linearmente indipendenti e ortonormalizza */
	for (i = 0; i < n; i++) {
		for (j = 0; j < k; j++) {
			V->data[i * k + j] = (i == j) ? (TYPE)1.0 : (TYPE)0.05 / (TYPE)(i + j + 1);
		}
	}
	qr = mat_qr_solve(V);
	mat_free(V);
	if (!qr) { mat_free(eigvals); free(S); return NULL; }
	V = qr->Q;
	qr->Q = NULL;
	mat_qr_free(qr);

	for (iter = 0; iter < max_iter; iter++) {
		/* Z = A * V (n x k) */
		Z = mat_mul(A, V);
		if (!Z) { mat_free(V); mat_free(eigvals); free(S); return NULL; }

		/* S = V^T * Z (k x k) */
		for (i = 0; i < k; i++) {
			for (j = 0; j < k; j++) {
				sum = (TYPE)0.0;
				for (m = 0; m < n; m++) sum += V->data[m * k + i] * Z->data[m * k + j];
				S[i * k + j] = sum;
			}
		}

		/* Verifica invarianza del sottospazio: ||A*V - V*S||_F / ||A||_F */
		sub_err_sq = (TYPE)0.0;
		for (m = 0; m < n; m++) {
			for (j = 0; j < k; j++) {
				sum = (TYPE)0.0;
				for (i = 0; i < k; i++) sum += V->data[m * k + i] * S[i * k + j];
				diff = Z->data[m * k + j] - sum;
				sub_err_sq += diff * diff;
			}
		}
		sub_err = SLAP_SQRT(sub_err_sq) / a_norm;

		if (iter > 0 && sub_err <= tol) {
			mat_free(Z);
			converged = 1;
			break;
		}

		/* Ortonormalizzazione di Z -> nuovo V */
		qr = mat_qr_solve(Z);
		mat_free(Z);
		if (!qr) { mat_free(V); mat_free(eigvals); free(S); return NULL; }
		mat_free(V);
		V = qr->Q;
		qr->Q = NULL;
		mat_qr_free(qr);
	}

	/* Estrazione degli autovalori della piccola matrice S (k x k) */
	if (k == 1) {
		eigvals->data[0] = S[0];
	} else if (k == 2) {
		TYPE tr     = S[0] + S[3];
		TYPE diff_d = S[0] - S[3];
		TYPE disc   = diff_d * diff_d + (TYPE)4.0 * S[1] * S[2];
		TYPE root   = (disc > (TYPE)0.0) ? SLAP_SQRT(disc) : (TYPE)0.0;
		TYPE l1     = (TYPE)0.5 * (tr + root);
		TYPE l2     = (TYPE)0.5 * (tr - root);

		if (SLAP_FABS(l1) >= SLAP_FABS(l2)) {
			eigvals->data[0] = l1;
			eigvals->data[1] = l2;
		} else {
			eigvals->data[0] = l2;
			eigvals->data[1] = l1;
		}
	} else {
		S_mat = mat_init(k, k, S);
		if (!S_mat) { mat_free(V); mat_free(eigvals); free(S); return NULL; }

		qr_eigs = eigen_qr(S_mat, tol * (TYPE)0.01, 1000);
		mat_free(S_mat);
		if (!qr_eigs) {
			mat_free(V); mat_free(eigvals); free(S);
			return NULL;
		}
		for (i = 0; i < k; i++) eigvals->data[i] = qr_eigs->data[i];
		mat_free(qr_eigs);

		/* Ordina gli autovalori per modulo decrescente */
		for (i = 0; i < k - 1; i++) {
			max_idx = i;
			for (j = i + 1; j < k; j++) {
				if (SLAP_FABS(eigvals->data[j]) > SLAP_FABS(eigvals->data[max_idx])) {
					max_idx = j;
				}
			}
			if (max_idx != i) {
				SLAP_SWAP(eigvals->data[i], eigvals->data[max_idx]);
			}
		}
	}

	/* Ricostruzione degli autovettori con supporto a molteplicita' > 1 */
	if (eigenvecs_out) {
		eigvecs = mat_new(n, k);
		y = (TYPE *)malloc(k * sizeof(TYPE));
		if (!eigvecs || !y) {
			mat_free(eigvecs); free(y);
			mat_free(V); mat_free(eigvals); free(S);
			SLAP_SET_ERR(SLAP_ERR_MEM);
			return NULL;
		}

		eq_tol = SLAP_SQRT(tol) * ((TYPE)1.0 + a_norm);

		for (j = 0; j < k; j++) {
			/* Conta quante volte lo stesso autovalore e' gia' apparso in 0..j-1 */
			occ_idx = 0;
			for (p = 0; p < j; p++) {
				if (SLAP_FABS(eigvals->data[p] - eigvals->data[j]) <= eq_tol) {
					occ_idx++;
				}
			}

			slap_small_nullvec_(k, S, eigvals->data[j], occ_idx, y, tol);

			/* x_j = V * y_j */
			for (m = 0; m < n; m++) {
				sum = (TYPE)0.0;
				for (i = 0; i < k; i++) sum += V->data[m * k + i] * y[i];
				eigvecs->data[m * k + j] = sum;
			}

			/* Se autovalore ripetuto, ortogonalizza x_j contro i precedenti dello stesso autospazio */
			if (occ_idx > 0) {
				for (pass = 0; pass < 2; pass++) {
					for (p = 0; p < j; p++) {
						if (SLAP_FABS(eigvals->data[p] - eigvals->data[j]) <= eq_tol) {
							dot = (TYPE)0.0;
							for (m = 0; m < n; m++) {
								dot += eigvecs->data[m * k + p] * eigvecs->data[m * k + j];
							}
							for (m = 0; m < n; m++) {
								eigvecs->data[m * k + j] -= dot * eigvecs->data[m * k + p];
							}
						}
					}
				}
			}

			/* Normalizzazione L2 della colonna j di eigvecs */
			sum = (TYPE)0.0;
			for (m = 0; m < n; m++) {
				diff = eigvecs->data[m * k + j];
				sum += diff * diff;
			}
			denom = SLAP_SQRT(sum);
			if (denom > SLAP_ALMOST_ZERO) {
				for (m = 0; m < n; m++) eigvecs->data[m * k + j] /= denom;
			}
		}

		free(y);
		mat_free(V);
		*eigenvecs_out = eigvecs;
	} else {
		mat_free(V);
	}

	free(S);

	if (!converged) SLAP_SET_ERR(SLAP_ERR_CONVERGENCE);
	else SLAP_SET_ERR(SLAP_OK);

	return eigvals;
}

//mat* eigen_subspace_iter_old(const mat *A, unsigned int k, mat **eigenvecs_out, TYPE tolerance, unsigned int max_iter)
//{
//	unsigned int n, i, j, m, iter;
//	unsigned int max_idx;
//	mat *V, *Z, *eigvals, *eigvecs;
//	mat *S_mat, *qr_eigs;
//	mat_qr *qr;
//	TYPE *S, *y;
//	TYPE tol, a_norm_sq, a_norm, sub_err_sq, sub_err, lower_err, diff, sum, denom;
//	short converged = 0;
//
//	if(!A){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
//	if(A->n_rows != A->n_cols){ SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }
//
//	n = A->n_rows;
//	if(k==0 || k>n){ SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }
//
//	tol = (tolerance > (TYPE)0.0) ? tolerance : SLAP_MIN_COEF;
//	if(max_iter == 0) max_iter = 1000;
//
//	/* Norma di Frobenius di A per il test di arresto relativo */
//	a_norm_sq = (TYPE)0.0;
//	for(i=0; i<n*n; i++) a_norm_sq += A->data[i] * A->data[i];
//	a_norm = SLAP_SQRT(a_norm_sq);
//	if(a_norm < SLAP_ALMOST_ZERO) a_norm = (TYPE)1.0;
//
//	V = mat_new(n, k);
//	eigvals = mat_new(k, 1);
//	S = (TYPE*)malloc(k*k * sizeof(TYPE));
//	if(!V || !eigvals || !S){ mat_free(V); mat_free(eigvals); free(S); SLAP_SET_ERR(SLAP_ERR_MEM); return NULL; }
//
//	/* Inizializza V con colonne linearmente indipendenti e ortonormalizza */
//	for(i=0; i<n; i++) for(j=0; j<k; j++) V->data[i*k+j] = (i==j) ? (TYPE)1.0 : (TYPE)0.05 / (TYPE)(i+j+1);
//	qr = mat_qr_solve(V);
//	mat_free(V);
//	if(!qr){ mat_free(eigvals); free(S); return NULL; }
//	V = qr->Q;
//	qr->Q = NULL;
//	mat_qr_free(qr);
//
//	for(iter=0; iter<max_iter; iter++){
//		/* Z = A * V (n x k) */
//		Z = mat_mul(A, V);
//		if(!Z){ mat_free(V); mat_free(eigvals); free(S); return NULL; }
//
//		/* S = V^T * Z (k x k) */
//		for(i=0; i<k; i++){
//			for(j=0; j<k; j++){
//				sum = (TYPE)0.0;
//				for(m=0; m<n; m++) sum += V->data[m*k+i] * Z->data[m*k+j];
//				S[i*k+j] = sum;
//			}
//			eigvals->data[i] = S[i*k+i];
//		}
//
//		/* 1. Verifica invarianza del sottospazio: ||A*V - V*S||_F / ||A||_F */
//		sub_err_sq = (TYPE)0.0;
//		for(m=0; m<n; m++){
//			for(j=0; j<k; j++){
//				sum = (TYPE)0.0;
//				for(i=0; i<k; i++) sum += V->data[m*k+i] * S[i*k+j];
//				diff = Z->data[m * k + j] - sum;
//				sub_err_sq += diff * diff;
//			}
//		}
//		sub_err = SLAP_SQRT(sub_err_sq) / a_norm;
//
//		/* 2. Verifica triangolarita' superiore di S (forma reale di Schur) */
//		lower_err = (TYPE)0.0;
//		for(i=1; i<k; i++){
//			for(j=0; j<i; j++){
//				diff = SLAP_FABS(S[i*k+j]) / a_norm;
//				if(diff > lower_err) lower_err = diff;
//			}
//		}
//
////		if(iter>0 && sub_err<=tol && lower_err <= tol){
//		if(iter>0 && sub_err<=tol){
//			mat_free(Z);
//			converged = 1;
//			break;
//		}
//
//		/* Ortonormalizzazione di Z -> nuovo V */
//		qr = mat_qr_solve(Z);
//		mat_free(Z);
//		if(!qr){ mat_free(V); mat_free(eigvals); free(S); return NULL; }
//		mat_free(V);
//		V = qr->Q;
//		qr->Q = NULL;
//		mat_qr_free(qr);
//	}
//	
//	/* Estrazione degli autovalori della piccola matrice S (k x k) */
//	if (k == 1) {
//		eigvals->data[0] = S[0];
//	} else if (k == 2) {
//		/* Formula chiusa esatta per 2x2: risolve istantaneamente anche autovalori opposti (+lam, -lam) */
//		// TUTTAVIA NON CREDO RISOLVA IN GENERALE! per esempio se gli autovalori sono (+lam +lam -lam -lam)...
//		TYPE tr   = S[0] + S[3];
//		TYPE diff_d = S[0] - S[3];
//		TYPE disc = diff_d * diff_d + (TYPE)4.0 * S[1] * S[2];
//		TYPE root = (disc > (TYPE)0.0) ? SLAP_SQRT(disc) : (TYPE)0.0;
//		TYPE l1   = (TYPE)0.5 * (tr + root);
//		TYPE l2   = (TYPE)0.5 * (tr - root);
//
//		if (SLAP_FABS(l1) >= SLAP_FABS(l2)) {
//			eigvals->data[0] = l1;
//			eigvals->data[1] = l2;
//		} else {
//			eigvals->data[0] = l2;
//			eigvals->data[1] = l1;
//		}
//	} else {
//		S_mat = mat_init(k, k, S);
//		if (!S_mat) { mat_free(V); mat_free(eigvals); free(S); return NULL; }
//
//		qr_eigs = eigen_qr(S_mat, tol * (TYPE)0.01, 1000);
//		mat_free(S_mat);
//		if (!qr_eigs) {
//			mat_free(V); mat_free(eigvals); free(S);
//			return NULL;
//		}
//		for (i = 0; i < k; i++) eigvals->data[i] = qr_eigs->data[i];
//		mat_free(qr_eigs);
//
//		/* Ordina gli autovalori per modulo decrescente */
//		for (i = 0; i < k - 1; i++) {
//			max_idx = i;
//			for (j = i + 1; j < k; j++) {
//				if (SLAP_FABS(eigvals->data[j]) > SLAP_FABS(eigvals->data[max_idx])) {
//					max_idx = j;
//				}
//			}
//			if (max_idx != i) {
//				SLAP_SWAP(eigvals->data[i], eigvals->data[max_idx]);
//			}
//		}
//	}
//	/* A questo punto S è già triangolare superiore con gli autovalori ordinati 
//	sulla diagonale (es. [5, -5]) e V è già ruotata nella base di Schur corrispondente, 
//	quindi il blocco if (eigenvecs_out) { ... } successivo funzionerà senza alcuna altra modifica. */
//	
//	/* Ricostruzione degli autovettori: per ogni lambda_j trova y_j di S, poi x_j = V * y_j */
//	if(eigenvecs_out){
//		eigvecs = mat_new(n, k);
//		y = (TYPE*)malloc(k * sizeof(TYPE));
//		if(!eigvecs || !y){ mat_free(eigvecs); free(y); mat_free(V); mat_free(eigvals); free(S); SLAP_SET_ERR(SLAP_ERR_MEM); return NULL; }
//
//		/* Calcola gli autovettori y_j della matrice triangolare superiore S
//		 * e li proietta nello spazio originale: x_j = V * y_j */
//		for(j=0; j<k; j++){
////			for(i=0; i<k; i++) y[i] = (TYPE)0.0;
////			y[j] = (TYPE)1.0;
////
////			for(i=j; i-->0; ){
////				sum = (TYPE)0.0;
////				for(m=i+1; m<=j; m++) sum += S[i*k+m] * y[m];
////				denom = S[i*k+i] - S[j*k+j];
////				if(SLAP_FABS(denom) > tol * a_norm) y[i] = -sum / denom;
////				else y[i] = (TYPE)0.0;
////			}
//			slap_small_nullvec_(k, S, eigvals->data[j], y);
//
//			/* x_j = sum_{i=0..j} y[i] * V[:, i] PER IL VECCHIO CODICE */
//			/* x_j = V * y_j */
//			for(m=0; m<n; m++){
//				sum = (TYPE)0.0;
//				for(i=0; i<k; i++) sum += V->data[m*k+i] * y[i];
//				eigvecs->data[m * k + j] = sum;
//			}
//
//			/* Normalizzazione L2 della colonna j di eigvecs */
//			sum = (TYPE)0.0;
//			for(m=0; m<n; m++){
//				diff = eigvecs->data[m*k+j];
//				sum += diff * diff;
//			}
//			denom = SLAP_SQRT(sum);
//			if(denom > SLAP_ALMOST_ZERO) for(m=0; m<n; m++) eigvecs->data[m*k+j] /= denom;
//		}
//
//		free(y);
//		mat_free(V);
//		*eigenvecs_out = eigvecs;
//	} else {
//		mat_free(V);
//	}
//
//	free(S);
//
//	if(!converged) SLAP_SET_ERR(SLAP_ERR_CONVERGENCE);
//	else SLAP_SET_ERR(SLAP_OK);
//
//	return eigvals;
//}

// vecchia versione che non usa la funzione "slap_small_nullvec_"
//mat* eigen_subspace_iter(const mat *A, unsigned int k, mat **eigenvecs_out, TYPE tolerance, unsigned int max_iter)
//{
//	unsigned int n, i, j, m, iter;
//	mat *V, *Z, *eigvals, *eigvecs;
//	mat_qr *qr;
//	TYPE *S, *y;
//	TYPE tol, a_norm_sq, a_norm, sub_err_sq, sub_err, lower_err, diff, sum, denom;
//	short converged = 0;
//
//	if(!A){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
//	if(A->n_rows != A->n_cols){ SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }
//
//	n = A->n_rows;
//	if(k==0 || k>n){ SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }
//
//	tol = (tolerance > (TYPE)0.0) ? tolerance : SLAP_MIN_COEF;
//	if(max_iter == 0) max_iter = 1000;
//
//	/* Norma di Frobenius di A per il test di arresto relativo */
//	a_norm_sq = (TYPE)0.0;
//	for(i=0; i<n*n; i++) a_norm_sq += A->data[i] * A->data[i];
//	a_norm = SLAP_SQRT(a_norm_sq);
//	if(a_norm < SLAP_ALMOST_ZERO) a_norm = (TYPE)1.0;
//
//	V = mat_new(n, k);
//	eigvals = mat_new(k, 1);
//	S = (TYPE*)malloc(k*k * sizeof(TYPE));
//	if(!V || !eigvals || !S){ mat_free(V); mat_free(eigvals); free(S); SLAP_SET_ERR(SLAP_ERR_MEM); return NULL; }
//
//	/* Inizializza V con colonne linearmente indipendenti e ortonormalizza */
//	for(i=0; i<n; i++) for(j=0; j<k; j++) V->data[i*k+j] = (i==j) ? (TYPE)1.0 : (TYPE)0.05 / (TYPE)(i+j+1);
//	qr = mat_qr_solve(V);
//	mat_free(V);
//	if(!qr){ mat_free(eigvals); free(S); return NULL; }
//	V = qr->Q;
//	qr->Q = NULL;
//	mat_qr_free(qr);
//
//	for(iter=0; iter<max_iter; iter++){
//		/* Z = A * V (n x k) */
//		Z = mat_mul(A, V);
//		if(!Z){ mat_free(V); mat_free(eigvals); free(S); return NULL; }
//
//		/* S = V^T * Z (k x k) */
//		for(i=0; i<k; i++){
//			for(j=0; j<k; j++){
//				sum = (TYPE)0.0;
//				for(m=0; m<n; m++) sum += V->data[m*k+i] * Z->data[m*k+j];
//				S[i*k+j] = sum;
//			}
//			eigvals->data[i] = S[i*k+i];
//		}
//
//		/* 1. Verifica invarianza del sottospazio: ||A*V - V*S||_F / ||A||_F */
//		sub_err_sq = (TYPE)0.0;
//		for(m=0; m<n; m++){
//			for(j=0; j<k; j++){
//				sum = (TYPE)0.0;
//				for(i=0; i<k; i++) sum += V->data[m*k+i] * S[i*k+j];
//				diff = Z->data[m * k + j] - sum;
//				sub_err_sq += diff * diff;
//			}
//		}
//		sub_err = SLAP_SQRT(sub_err_sq) / a_norm;
//
//		/* 2. Verifica triangolarita' superiore di S (forma reale di Schur) */
//		lower_err = (TYPE)0.0;
//		for(i=1; i<k; i++){
//			for(j=0; j<i; j++){
//				diff = SLAP_FABS(S[i*k+j]) / a_norm;
//				if(diff > lower_err) lower_err = diff;
//			}
//		}
//
//		if(iter>0 && sub_err<=tol && lower_err <= tol){
//			mat_free(Z);
//			converged = 1;
//			break;
//		}
//
//		/* Ortonormalizzazione di Z -> nuovo V */
//		qr = mat_qr_solve(Z);
//		mat_free(Z);
//		if(!qr){
//			mat_free(V);
//			mat_free(eigvals);
//			free(S);
//			return NULL;
//		}
//		mat_free(V);
//		V = qr->Q;
//		qr->Q = NULL;
//		mat_qr_free(qr);
//	}
//
//	if(eigenvecs_out){
//		eigvecs = mat_new(n, k);
//		y = (TYPE*)malloc(k * sizeof(TYPE));
//		if(!eigvecs || !y){
//			mat_free(eigvecs);
//			free(y);
//			mat_free(V);
//			mat_free(eigvals);
//			free(S);
//			SLAP_SET_ERR(SLAP_ERR_MEM);
//			return NULL;
//		}
//
//		/* Calcola gli autovettori y_j della matrice triangolare superiore S
//		 * e li proietta nello spazio originale: x_j = V * y_j */
//		for(j=0; j<k; j++){
//			for(i=0; i<k; i++) y[i] = (TYPE)0.0;
//			y[j] = (TYPE)1.0;
//
//			for(i=j; i-->0; ){
//				sum = (TYPE)0.0;
//				for(m=i+1; m<=j; m++) sum += S[i*k+m] * y[m];
//				denom = S[i*k+i] - S[j*k+j];
//				if(SLAP_FABS(denom) > tol * a_norm) y[i] = -sum / denom;
//				else y[i] = (TYPE)0.0;
//			}
//
//			/* x_j = sum_{i=0..j} y[i] * V[:, i] */
//			for(m=0; m<n; m++){
//				sum = (TYPE)0.0;
//				for(i=0; i<=j; i++) sum += V->data[m*k+i] * y[i];
//				eigvecs->data[m * k + j] = sum;
//			}
//
//			/* Normalizzazione L2 della colonna j di eigvecs */
//			sum = (TYPE)0.0;
//			for(m=0; m<n; m++){
//				diff = eigvecs->data[m*k+j];
//				sum += diff * diff;
//			}
//			denom = SLAP_SQRT(sum);
//			if(denom > SLAP_ALMOST_ZERO){
//				for(m=0; m<n; m++) eigvecs->data[m*k+j] /= denom;
//			}
//		}
//
//		free(y);
//		mat_free(V);
//		*eigenvecs_out = eigvecs;
//	} else {
//		mat_free(V);
//	}
//
//	free(S);
//
//	if(!converged) SLAP_SET_ERR(SLAP_ERR_CONVERGENCE);
//	else SLAP_SET_ERR(SLAP_OK);
//
//	return eigvals;
//}



// vecchia versione: piu' semplice, ma ha qualcosa di strano agli autovettori:
//mat* eigen_subspace_iter(const mat *A, unsigned int k, mat **eigenvecs_out, TYPE tolerance, unsigned int max_iter)
//{
//    unsigned int n, i, j, iter;
//    mat *V, *Z, *eigvals;
//    mat_qr *qr;
//    TYPE tol, diff, max_diff, prev_val, cur_val;
//    short converged = 0;
//
//    if(!A) { SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
//    if(A->n_rows != A->n_cols){ SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }
//
//    n = A->n_rows;
//    if(k==0 || k>n){ SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }
//
//    tol = (tolerance > (TYPE)0.0) ? tolerance : SLAP_MIN_COEF;
//    if(max_iter == 0) max_iter = 1000;
//
//    V = mat_new(n, k);
//    eigvals = mat_new(k, 1);
//    if(!V || !eigvals){ mat_free(V); mat_free(eigvals); return NULL; }
//
//    /* Inizializza V con colonne linearmente indipendenti e ortonormalizza */
//    for(i=0; i<n; i++){
//        for(j=0; j<k; j++){
//            V->data[i*k+j] = (i==j) ? (TYPE)1.0 : (TYPE)0.05 / (TYPE)(i+j+1);
//        }
//    }
//    qr = mat_qr_solve(V);
//    mat_free(V);
//    if(!qr){ mat_free(eigvals); return NULL; }
//    V = qr->Q;
//    qr->Q = NULL;
//    mat_qr_free(qr);
//
//    for(iter=0; iter<max_iter; iter++){
//        /* Z = A * V (n x k) */
//        Z = mat_mul(A, V);
//        if(!Z){ mat_free(V); mat_free(eigvals); return NULL; }
//
//        /* R = V^T * Z (diagonale = quozienti di Rayleigh R_{j,j} = v_j^T * A * v_j) */
//        max_diff = (TYPE)0.0;
//        for(j=0; j<k; j++){
//            cur_val = (TYPE)0.0;
//            for(i=0; i<n; i++) cur_val += V->data[i*k+j] * Z->data[i*k+j];
//            prev_val = eigvals->data[j];
//            eigvals->data[j] = cur_val;
//
//            diff = SLAP_FABS(cur_val - prev_val) / ((TYPE)1.0 + SLAP_FABS(cur_val));
//            if(diff > max_diff) max_diff = diff;
//        }
//
//        /* Ortonormalizzazione di Z -> nuovo V */
//        qr = mat_qr_solve(Z);
//        mat_free(Z);
//        if(!qr){ mat_free(V); mat_free(eigvals); return NULL; }
//        mat_free(V);
//        V = qr->Q;
//        qr->Q = NULL;
//        mat_qr_free(qr);
//
//        if(iter>0 && max_diff<=tol){
//            converged = 1;
//            break;
//        }
//    }
//
//    if(eigenvecs_out) *eigenvecs_out = V;
//    else mat_free(V);
//
//    if(!converged) SLAP_SET_ERR(SLAP_ERR_CONVERGENCE);
//    else SLAP_SET_ERR(SLAP_OK);
//
//    return eigvals;
//}






#endif // SLAP_EIGEN_ITERATIVE
