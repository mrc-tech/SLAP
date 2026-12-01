/*
	Thin Singular Value Decomposition (SVD) via One-Sided Jacobi (Hestenes)
	
	A = U * diag(S) * V^T
		A : m x n matrix
		U : m x k matrix with orthonormal columns (k = min(m, n))
		S : k x 1 column vector of non-negative singular values (sorted descending)
		V : n x k matrix with orthonormal columns
*/
#ifndef SLAP_SVD
#define SLAP_SVD

#define SLAP_SVD_MAX_SWEEPS 64


typedef struct _mat_svd {
	mat *U;
	mat *S;
	mat *V;
} mat_svd;


void mat_svd_free(mat_svd *svd)
{
	if(svd){
		if (svd->U) mat_free(svd->U);
		if (svd->S) mat_free(svd->S);
		if (svd->V) mat_free(svd->V);
		free(svd);
	}
}


/*
 * Funzione ausiliaria interna: calcola la norma L2 di un array contiguo.
 * Usa lo scaling per il massimo elemento per evitare overflow/underflow.
   QUESTO DOVREI AVERLO GIA' IMPLEMENTATO IN BASICOPS
 */
static TYPE slap_vec_norm2_(const TYPE *v, unsigned int len)
{
	unsigned int i;
	TYPE scale = (TYPE)0.0;
	TYPE sum = (TYPE)0.0;
	TYPE abs_val, ratio;

	for(i=0; i<len; i++){
		abs_val = SLAP_FABS(v[i]);
		if (abs_val > scale) scale = abs_val;
	}
	if(scale == (TYPE)0.0) return (TYPE)0.0;

	for(i=0; i<len; i++){
		ratio = v[i] / scale;
		sum += ratio * ratio;
	}
	return scale * SLAP_SQRT(sum);
}


/*
 * Funzione ausiliaria interna: completa le righe nulle di Wt (dim: cols x rows,
 * con rows >= cols) costruendo versori ortogonali alle righe 0..start_row-1.
 * Garantisce che U^T * U = I anche per matrici singolari o nulle.
 */
static void slap_svd_complete_basis_(mat *Wt, unsigned int start_row)
{
	unsigned int cols = Wt->n_rows;
	unsigned int rows = Wt->n_cols;
	unsigned int j, c, pass, p, i;
	TYPE *w, *up, dot, norm;

	for(j=start_row; j<cols; j++){
		w = &Wt->data[j * rows];

		for(c=0; c<rows; c++){
			/* Inizializza w con il c-esimo versore canonico e_c */
			for(i=0; i<rows; i++) w[i] = (i == c) ? (TYPE)1.0 : (TYPE)0.0;

			/* Doppia ortogonalizzazione di Gram-Schmidt rispetto alle righe precedenti */
			for(pass=0; pass<2; pass++){
				for(p=0; p<j; p++){
					up = &Wt->data[p * rows];
					dot = (TYPE)0.0;
					for(i=0; i<rows; i++) dot += up[i] * w[i];
					for(i=0; i<rows; i++) w[i] -= dot * up[i];
				}
			}

			norm = slap_vec_norm2_(w, rows);
			if (norm > (TYPE)0.1) {
				for (i = 0; i < rows; i++) w[i] /= norm;
				break;
			}
		}
	}
}


/*
 * Calcola la Thin SVD di A: A = U * diag(S) * V^T.
 */
mat_svd* mat_svd_solve(const mat *A)
{
	mat_svd *svd;
	mat *Wt, *Vt;
	unsigned int m, n, rows, cols, k;
	unsigned int sweep, p, q, r, max_idx, zero_start;
	short transposed, converged;
	TYPE *wp, *wq, *vp, *vq;
	TYPE alpha, beta, gamma, zeta, t, c, s, tmp, norm, tol;

	if(!A){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
	if(A->n_rows == 0 || A->n_cols == 0){ SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }

	m = A->n_rows;
	n = A->n_cols;
	k = MIN(m, n);

	/* Se m < n lavoriamo su A^T in modo da avere sempre rows >= cols */
	if(m >= n) {
		rows = m;
		cols = n;
		transposed = 0;
	}else{
		rows = n;
		cols = m;
		transposed = 1;
	}

	/* Wt (cols x rows): ogni riga contiene una colonna della matrice di lavoro */
	Wt = mat_new(cols, rows);
	Vt = mat_eye(cols);
	if (!Wt || !Vt) {
		mat_free(Wt);
		mat_free(Vt);
		return NULL;
	}

	if (!transposed) {
		for (p = 0; p < cols; p++) {
			for (r = 0; r < rows; r++) {
				Wt->data[p * rows + r] = A->data[r * cols + p];
			}
		}
	} else {
		/* A e' m x n = cols x rows: le righe di A sono gia' le colonne di A^T */
		memcpy(Wt->data, A->data, cols * rows * sizeof(TYPE));
	}

	/* Tolleranza di ortogonalita' coerente con la precisione di TYPE */
	tol = SLAP_MIN_COEF * (TYPE)0.01;

	/* 1. Sweep di Jacobi a un lato (Hestenes) */
	converged = 0;
	for (sweep = 0; sweep < SLAP_SVD_MAX_SWEEPS; sweep++) {
		converged = 1;

		for (p = 0; p < cols - 1; p++) {
			for (q = p + 1; q < cols; q++) {
				wp = &Wt->data[p * rows];
				wq = &Wt->data[q * rows];

				alpha = (TYPE)0.0;
				beta  = (TYPE)0.0;
				gamma = (TYPE)0.0;

				/* Scansioni contigue in memoria (cache-friendly in row-major) */
				for (r = 0; r < rows; r++) {
					alpha += wp[r] * wp[r];
					beta  += wq[r] * wq[r];
					gamma += wp[r] * wq[r];
				}

				if (alpha == (TYPE)0.0 || beta == (TYPE)0.0) continue;

				/* Verifica ortogonalita' tra le colonne p e q */
				if (SLAP_FABS(gamma) <= tol * SLAP_SQRT(alpha) * SLAP_SQRT(beta)) {
					continue;
				}

				converged = 0;

				/* Calcolo stabile dell'angolo di rotazione di Jacobi */
				zeta = (beta - alpha) / ((TYPE)2.0 * gamma);
				if (zeta >= (TYPE)0.0) {
					t = (TYPE)1.0 / (zeta + SLAP_SQRT((TYPE)1.0 + zeta * zeta));
				} else {
					t = (TYPE)-1.0 / (-zeta + SLAP_SQRT((TYPE)1.0 + zeta * zeta));
				}

				c = (TYPE)1.0 / SLAP_SQRT((TYPE)1.0 + t * t);
				s = c * t;

				/* Rotazione su Wt */
				for (r = 0; r < rows; r++) {
					tmp   = wp[r];
					wp[r] = c * tmp - s * wq[r];
					wq[r] = s * tmp + c * wq[r];
				}

				/* Accumulo della rotazione su Vt */
				vp = &Vt->data[p * cols];
				vq = &Vt->data[q * cols];
				for (r = 0; r < cols; r++) {
					tmp   = vp[r];
					vp[r] = c * tmp - s * vq[r];
					vq[r] = s * tmp + c * vq[r];
				}
			}
		}

		if (converged) break;
	}

	if (!converged) {
		mat_free(Wt);
		mat_free(Vt);
		SLAP_SET_ERR(SLAP_ERR_CONVERGENCE);
		return NULL;
	}

	svd = (mat_svd *)malloc(sizeof(mat_svd));
	if (!svd) {
		mat_free(Wt);
		mat_free(Vt);
		SLAP_SET_ERR(SLAP_ERR_MEM);
		return NULL;
	}
	svd->U = NULL;
	svd->V = NULL;
	svd->S = mat_new(k, 1);
	if (!svd->S) {
		mat_free(Wt);
		mat_free(Vt);
		mat_svd_free(svd);
		return NULL;
	}

	/* 2. Estrazione valori singolari e normalizzazione delle righe di Wt */
	for (p = 0; p < cols; p++) {
		wp = &Wt->data[p * rows];
		norm = slap_vec_norm2_(wp, rows);
		svd->S->data[p] = norm;

		if (norm > SLAP_ALMOST_ZERO) {
			for (r = 0; r < rows; r++) wp[r] /= norm;
		} else {
			svd->S->data[p] = (TYPE)0.0;
			for (r = 0; r < rows; r++) wp[r] = (TYPE)0.0;
		}
	}

	/* 3. Ordinamento decrescente dei valori singolari (selection sort) */
	for (p = 0; p < cols - 1; p++) {
		max_idx = p;
		for (q = p + 1; q < cols; q++) {
			if (svd->S->data[q] > svd->S->data[max_idx]) {
				max_idx = q;
			}
		}
		if (max_idx != p) {
			SLAP_SWAP(svd->S->data[p], svd->S->data[max_idx]);
			mat_swaprows(Wt, p, max_idx);
			mat_swaprows(Vt, p, max_idx);
		}
	}

	/* 4. Completamento base ortonormale per eventuali valori singolari nulli */
	zero_start = cols;
	for (p = 0; p < cols; p++) {
		if (svd->S->data[p] == (TYPE)0.0) {
			zero_start = p;
			break;
		}
	}
	if (zero_start < cols) {
		slap_svd_complete_basis_(Wt, zero_start);
	}

	/* 5. Costruzione di U e V con orientamento corretto */
	if (!transposed) {
		svd->U = mat_transpose(Wt); /* m x n */
		svd->V = mat_transpose(Vt); /* n x n */
	} else {
		/* A^T = W * S * V^T  ==>  A = V * S * W^T */
		svd->U = mat_transpose(Vt); /* m x m */
		svd->V = mat_transpose(Wt); /* n x m */
	}

	mat_free(Wt);
	mat_free(Vt);

	if (!svd->U || !svd->V) {
		mat_svd_free(svd);
		return NULL;
	}

	SLAP_SET_ERR(SLAP_OK);
	return svd;
}


/*
 * Calcola la soglia automatica di troncamento per valori singolari trascurabili:
 * tol = max(m, n) * sigma_0 * eps.
 */
static TYPE slap_svd_default_tol_(const mat_svd *svd)
{
	unsigned int max_dim;
	TYPE eps;

	max_dim = MAX(svd->U->n_rows, svd->V->n_rows);
	eps = SLAP_MIN_COEF * (TYPE)0.01;
	return (TYPE)max_dim * svd->S->data[0] * eps;
}


/*
 * Restituisce il rango numerico di A a partire dalla sua SVD.
 * Se tol <= 0, usa la soglia automatica di default.
 */
unsigned int mat_svd_rank(const mat_svd *svd, TYPE tol)
{
	unsigned int i, rank = 0;
	TYPE thresh;

	if (!svd || !svd->S || !svd->U || !svd->V) {
		SLAP_SET_ERR(SLAP_ERR_NULL);
		return 0;
	}

	thresh = (tol > (TYPE)0.0) ? tol : slap_svd_default_tol_(svd);
	for (i = 0; i < svd->S->n_rows; i++) {
		if (svd->S->data[i] > thresh) rank++;
	}

	SLAP_SET_ERR(SLAP_OK);
	return rank;
}


/*
 * Risolve A * x = b nel senso dei minimi quadrati a norma minima
 * usando la SVD troncata: x = V * Sigma^+ * U^T * b.
 * Se tol <= 0, usa la soglia automatica di default.
 */
mat* mat_solve_svd(const mat_svd *svd, const mat *b, TYPE tol)
{
	mat *x;
	TYPE *utb;
	unsigned int m, n, k, i, j;
	TYPE thresh, sum, coeff;

	if (!svd || !svd->U || !svd->S || !svd->V || !b) {
		SLAP_SET_ERR(SLAP_ERR_NULL);
		return NULL;
	}

	m = svd->U->n_rows;
	n = svd->V->n_rows;
	k = svd->S->n_rows;

	if (b->n_rows != m || b->n_cols != 1) {
		SLAP_SET_ERR(SLAP_ERR_DIM);
		return NULL;
	}

	x   = mat_new(n, 1);
	utb = (TYPE *)malloc(k * sizeof(TYPE));
	if (!x || !utb) {
		mat_free(x);
		free(utb);
		SLAP_SET_ERR(SLAP_ERR_MEM);
		return NULL;
	}

	thresh = (tol > (TYPE)0.0) ? tol : slap_svd_default_tol_(svd);

	/* 1. Calcola y = Sigma^+ * (U^T * b) */
	for (j = 0; j < k; j++) {
		if (svd->S->data[j] > thresh) {
			sum = (TYPE)0.0;
			for (i = 0; i < m; i++) {
				sum += svd->U->data[i * k + j] * b->data[i];
			}
			utb[j] = sum / svd->S->data[j];
		} else {
			utb[j] = (TYPE)0.0;
		}
	}

	/* 2. Calcola x = V * y */
	for (i = 0; i < n; i++) {
		sum = (TYPE)0.0;
		for (j = 0; j < k; j++) {
			coeff = utb[j];
			if (coeff != (TYPE)0.0) {
				sum += svd->V->data[i * k + j] * coeff;
			}
		}
		x->data[i] = sum;
	}

	free(utb);
	SLAP_SET_ERR(SLAP_OK);
	return x;
}


/*
 * Calcola la pseudoinversa di Moore-Penrose A^+ = V * Sigma^+ * U^T.
 * Se tol <= 0, usa la soglia automatica di default.
 */
mat* mat_pinv(const mat *A, TYPE tol)
{
	mat_svd *svd;
	mat *pinv;
	unsigned int m, n, k, r, c, j;
	TYPE thresh, inv_s, sum;

	svd = mat_svd_solve(A);
	if (!svd) return NULL;

	m = svd->U->n_rows;
	n = svd->V->n_rows;
	k = svd->S->n_rows;

	pinv = mat_new(n, m);
	if (!pinv) {
		mat_svd_free(svd);
		return NULL;
	}

	thresh = (tol > (TYPE)0.0) ? tol : slap_svd_default_tol_(svd);

	/* (A^+)_{r, c} = sum_{j: sigma_j > tol} V_{r, j} * (1 / sigma_j) * U_{c, j} */
	for (j = 0; j < k; j++) {
		if (svd->S->data[j] <= thresh) continue;
		inv_s = (TYPE)1.0 / svd->S->data[j];

		for (r = 0; r < n; r++) {
			sum = svd->V->data[r * k + j] * inv_s;
			for (c = 0; c < m; c++) {
				pinv->data[r * m + c] += sum * svd->U->data[c * k + j];
			}
		}
	}

	mat_svd_free(svd);
	SLAP_SET_ERR(SLAP_OK);
	return pinv;
}


#endif /* SLAP_SVD */
