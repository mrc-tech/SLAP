#ifndef SLAP_EIGEN_LANCSOZ
#define SLAP_EIGEN_LANCSOZ

/*
 * Funzione ausiliaria interna: verifica se la matrice sparsa CSR 'A' e' simmetrica.
 * Sfrutta matsp_find_ (ricerca binaria per riga) senza allocare memoria.
 */
static int slap_matsp_is_sym_(const matsp *A)
{
	unsigned int r, idx, c;
	long pos;
	TYPE v, v_sym, tol;

	for (r = 0; r < A->n_rows; r++) {
		for (idx = A->row_ptr[r]; idx < A->row_ptr[r + 1]; idx++) {
			c = A->col_ind[idx];
			if (r == c) continue;

			v = A->val[idx];
			pos = matsp_find_(A, c, r);
			if (pos < 0) {
				if (SLAP_FABS(v) > SLAP_MIN_COEF) return 0;
			} else {
				v_sym = A->val[pos];
				tol = SLAP_MIN_COEF * ((TYPE)1.0 + SLAP_FABS(v) + SLAP_FABS(v_sym));
				if (SLAP_FABS(v - v_sym) > tol) return 0;
			}
		}
	}
	return 1;
}


/*
 * Funzione ausiliaria interna: rotazione di Givens (c, s) tale che
 * [ c  s ] [ a ] = [ r ]
 * [-s  c ] [ b ]   [ 0 ]
 */
static void slap_sp_givens_(TYPE a, TYPE b, TYPE *c, TYPE *s)
{
	TYPE abs_a, abs_b, scale, r;

	abs_a = SLAP_FABS(a);
	abs_b = SLAP_FABS(b);

	if (abs_b <= SLAP_ALMOST_ZERO) {
		*c = (TYPE)1.0;
		*s = (TYPE)0.0;
		return;
	}
	if (abs_a <= SLAP_ALMOST_ZERO) {
		*c = (TYPE)0.0;
		*s = (b >= (TYPE)0.0) ? (TYPE)1.0 : (TYPE)-1.0;
		return;
	}

	scale = (abs_a > abs_b) ? abs_a : abs_b;
	r = scale * SLAP_SQRT((a / scale) * (a / scale) + (b / scale) * (b / scale));
	*c = a / r;
	*s = b / r;
}


/*
 * Funzione ausiliaria interna: calcola autovalori e autovettori della matrice
 * tridiagonale simmetrica T (m x m) definita da diagonale 'd' e sottodiagonale 'e'
 * tramite algoritmo QR implicito con shift di Wilkinson (complessita' O(m^2)).
 *
 * Zt (m x m, row-major) contiene per riga i-esima l'i-esimo autovettore di T
 * (ovvero la trasposta della matrice degli autovettori).
 * Al termine ordina gli autovalori per modulo decrescente.
 */
static int slap_tridiag_qr_(unsigned int m, TYPE *d, TYPE *e, TYPE *Zt, TYPE tol)
{
	unsigned int m_end, l, i, r, iter, max_iter, max_idx;
	TYPE delta, disc, sgn, mu, x, z, c, s, t1, t2, thresh;
	TYPE *zi, *zi1;

	/* Inizializza Zt = I_m */
	for (i = 0; i < m * m; i++) Zt[i] = (TYPE)0.0;
	for (i = 0; i < m; i++) Zt[i * m + i] = (TYPE)1.0;

	if (m <= 1) return 1;

	max_iter = 60 * m;
	m_end = m - 1;

	for (iter = 0; iter < max_iter && m_end > 0; iter++) {
		/* Cerca l'indice 'l' piu' grande con elemento sottodiagonale trascurabile */
		l = m_end;
		while (l > 0) {
			thresh = tol * (SLAP_FABS(d[l - 1]) + SLAP_FABS(d[l])) + SLAP_ALMOST_ZERO;
			if (SLAP_FABS(e[l - 1]) <= thresh) {
				e[l - 1] = (TYPE)0.0;
				break;
			}
			l--;
		}

		/* Se l == m_end, l'autovalore d[m_end] e' isolato e convergente */
		if (l == m_end) {
			m_end--;
			continue;
		}

		/* Shift di Wilkinson dal blocco 2x2 inferiore [d[m_end-1], e[m_end-1]; e[m_end-1], d[m_end]] */
		delta = (TYPE)0.5 * (d[m_end - 1] - d[m_end]);
		disc  = SLAP_SQRT(delta * delta + e[m_end - 1] * e[m_end - 1]);
		sgn   = (delta >= (TYPE)0.0) ? (TYPE)1.0 : (TYPE)-1.0;
		mu    = d[m_end] - (e[m_end - 1] * e[m_end - 1]) / (delta + sgn * disc);

		/* Inseguimento del bulge (bulge chasing) da l a m_end - 1 */
		x = d[l] - mu;
		z = e[l];

		for (i = l; i < m_end; i++) {
			slap_sp_givens_(x, z, &c, &s);

			if (i > l) {
				e[i - 1] = c * x + s * z;
			}

			/* Aggiornamento del blocco 2x2 centrale (i, i+1) */
			t1 = d[i];
			t2 = d[i + 1];
			mu = e[i]; /* riusa mu come temporaneo per e[i] */

			d[i]     = c * c * t1 + (TYPE)2.0 * c * s * mu + s * s * t2;
			d[i + 1] = s * s * t1 - (TYPE)2.0 * c * s * mu + c * c * t2;
			e[i]     = c * s * (t2 - t1) + (c * c - s * s) * mu;

			/* Propagazione del bulge alla riga/colonna i + 2 */
			if (i + 1 < m_end) {
				x        = e[i];
				z        = s * e[i + 1];
				e[i + 1] = c * e[i + 1];
			}

			/* Accumulo della rotazione sulle righe i e i+1 di Zt (contigue in memoria) */
			zi  = &Zt[i * m];
			zi1 = &Zt[(i + 1) * m];
			for (r = 0; r < m; r++) {
				t1     = zi[r];
				t2     = zi1[r];
				zi[r]  =  c * t1 + s * t2;
				zi1[r] = -s * t1 + c * t2;
			}
		}
	}

	if (m_end > 0) {
		SLAP_SET_ERR(SLAP_ERR_CONVERGENCE);
		return 0;
	}

	/* Ordinamento degli autovalori per modulo decrescente (selection sort) */
	for (i = 0; i < m - 1; i++) {
		max_idx = i;
		for (r = i + 1; r < m; r++) {
			if (SLAP_FABS(d[r]) > SLAP_FABS(d[max_idx])) {
				max_idx = r;
			}
		}
		if (max_idx != i) {
			SLAP_SWAP(d[i], d[max_idx]);
			zi  = &Zt[i * m];
			zi1 = &Zt[max_idx * m];
			for (r = 0; r < m; r++) {
				SLAP_SWAP(zi[r], zi1[r]);
			}
		}
	}

	return 1;
}


/*
 * RISOLUTORE SPETTRALE SPARSO: Algoritmo di Lanczos con ri-ortogonalizzazione completa.
 *
 * Calcola i 'k' autovalori reali estremi (ordinati per modulo decrescente) e,
 * opzionalmente, i corrispondenti autovettori ortonormali di una matrice sparsa
 * simmetrica A (n x n).
 *
 * Parametri:
 *   A             : matrice sparsa simmetrica in formato CSR (n x n)
 *   k             : numero di autovalori/autovettori richiesti (1 <= k <= n)
 *   max_krylov    : dimensione m del sottospazio di Krylov (k <= m <= n).
 *                   Se 0, sceglie automaticamente min(n, max(2*k + 12, 32)).
 *   eigenvecs_out : se != NULL, riceve una matrice densa n x k con gli autovettori
 *                   ortonormali (uno per colonna).
 *   tolerance     : tolleranza sul residuo di Ritz (se <= 0 usa SLAP_MIN_COEF).
 *
 * Restituisce:
 *   Vettore colonna denso (k x 1) con gli autovalori stimati, oppure NULL in caso
 *   di errore di allocazione/input (controllare slap_errno).
 *   Nota: se il numero di passi di Krylov non basta a raggiungere 'tolerance' su
 *   tutti i k autovalori, restituisce comunque le migliori stime di Ritz impostando
 *   slap_errno = SLAP_ERR_CONVERGENCE.
 */
mat* matsp_eigen_lanczos(const matsp *A, unsigned int k, unsigned int max_krylov,
                         mat **eigenvecs_out, TYPE tolerance)
{
	unsigned int n, m, actual_m, j, i, p, idx, c, pass;
	TYPE *V, *w, *alpha, *beta, *Zt, *vj, *vp;
	TYPE tol, norm, scale, abs_val, ratio, dot, sum, beta_prev, beta_last;
	TYPE t_frob_sq, res_bound;
	mat *eigvals, *X;
	short converged;

	if (!A) { SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
	if (A->n_rows != A->n_cols) { SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }

	n = A->n_rows;
	if (k == 0 || k > n) { SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }

	/* Verifica di simmetria della matrice sparsa */
	if (!slap_matsp_is_sym_(A)) {
		SLAP_SET_ERR(SLAP_ERR_NOT_SPD);
		return NULL;
	}

	tol = (tolerance > (TYPE)0.0) ? tolerance : SLAP_MIN_COEF;

	/* Dimensione dello spazio di Krylov m (con m >= k e m <= n) */
	if (max_krylov == 0) {
		m = 2 * k + 12;
		if (m < 32) m = 32;
	} else {
		m = max_krylov;
		if (m < k) m = k;
	}
	if (m > n) m = n;

	/* Controllo overflow prima di allocare V (m x n) */
	if (m > ((unsigned int)-1) / n || (m * n) > ((unsigned int)-1) / sizeof(TYPE)) {
		SLAP_SET_ERR(SLAP_ERR_OVERFLOW);
		return NULL;
	}

	/* V e' memorizzata (m x n): ogni riga V[j*n .. (j+1)*n - 1] e' un vettore di Lanczos */
	V     = (TYPE *)malloc(m * n * sizeof(TYPE));
	w     = (TYPE *)malloc(n * sizeof(TYPE));
	alpha = (TYPE *)calloc(m, sizeof(TYPE));
	beta  = (TYPE *)calloc(m, sizeof(TYPE));
	Zt    = (TYPE *)malloc(m * m * sizeof(TYPE));

	if (!V || !w || !alpha || !beta || !Zt) {
		free(V); free(w); free(alpha); free(beta); free(Zt);
		SLAP_SET_ERR(SLAP_ERR_MEM);
		return NULL;
	}

	/* 1. Inizializzazione del primo vettore v_0 con componenti non uniformi */
	vj = &V[0];
	scale = (TYPE)0.0;
	for (i = 0; i < n; i++) {
		vj[i] = (TYPE)1.0 + (TYPE)0.13 * (TYPE)(i % 17);
		abs_val = SLAP_FABS(vj[i]);
		if (abs_val > scale) scale = abs_val;
	}
	sum = (TYPE)0.0;
	for (i = 0; i < n; i++) {
		ratio = vj[i] / scale;
		sum += ratio * ratio;
	}
	norm = scale * SLAP_SQRT(sum);
	for (i = 0; i < n; i++) vj[i] /= norm;

	/* 2. Ciclo principale di Lanczos con ri-ortogonalizzazione completa */
	actual_m  = m;
	beta_prev = (TYPE)0.0;

	for (j = 0; j < m; j++) {
		vj = &V[j * n];

		/* w = A * v_j in complessita' O(nnz) sfruttando il formato CSR */
		for (i = 0; i < n; i++) {
			sum = (TYPE)0.0;
			for (idx = A->row_ptr[i]; idx < A->row_ptr[i + 1]; idx++) {
				sum += A->val[idx] * vj[A->col_ind[idx]];
			}
			w[i] = sum;
		}

		/* alpha_j = v_j^T * w */
		dot = (TYPE)0.0;
		for (i = 0; i < n; i++) dot += vj[i] * w[i];
		alpha[j] = dot;

		/* Ricorrenza a tre termini: w = w - alpha_j * v_j - beta_{j-1} * v_{j-1} */
		for (i = 0; i < n; i++) w[i] -= alpha[j] * vj[i];
		if (j > 0 && beta_prev != (TYPE)0.0) {
			vp = &V[(j - 1) * n];
			for (i = 0; i < n; i++) w[i] -= beta_prev * vp[i];
		}

		/* Ri-ortogonalizzazione completa (doppio passaggio Gram-Schmidt su v_0..v_j)
		 * Previene la perdita di ortogonalita' e gli autovalori fantasma (Teorema di Paige) */
		for (pass = 0; pass < 2; pass++) {
			for (p = 0; p <= j; p++) {
				vp = &V[p * n];
				dot = (TYPE)0.0;
				for (i = 0; i < n; i++) dot += vp[i] * w[i];
				for (i = 0; i < n; i++) w[i] -= dot * vp[i];
			}
		}

		/* Calcolo norma L2 scalata: beta_j = ||w||_2 */
		scale = (TYPE)0.0;
		for (i = 0; i < n; i++) {
			abs_val = SLAP_FABS(w[i]);
			if (abs_val > scale) scale = abs_val;
		}
		if (scale == (TYPE)0.0) {
			norm = (TYPE)0.0;
		} else {
			sum = (TYPE)0.0;
			for (i = 0; i < n; i++) {
				ratio = w[i] / scale;
				sum += ratio * ratio;
			}
			norm = scale * SLAP_SQRT(sum);
		}
		beta[j] = norm;

		if (j + 1 < m) {
			if (norm <= SLAP_MIN_COEF) {
				/* Breakdown invariante: span(v_0..v_j) e' un sottospazio A-invariante esatto.
				 * Se abbiamo gia' almeno k dimensioni e siamo vicini a convergenza o a n,
				 * possiamo fermarci; altrimenti ripartiamo con un vettore ortogonale. */
				beta[j]   = (TYPE)0.0;
				beta_prev = (TYPE)0.0;

				if (j + 1 == n) {
					actual_m = j + 1;
					break;
				}

				/* Costruisce un nuovo versore v_{j+1} ortogonale a v_0..v_j */
				vp = &V[(j + 1) * n];
				for (c = 0; c < n; c++) {
					for (i = 0; i < n; i++) vp[i] = (i == c) ? (TYPE)1.0 : (TYPE)0.0;
					for (pass = 0; pass < 2; pass++) {
						for (p = 0; p <= j; p++) {
							vj = &V[p * n];
							dot = (TYPE)0.0;
							for (i = 0; i < n; i++) dot += vj[i] * vp[i];
							for (i = 0; i < n; i++) vp[i] -= dot * vj[i];
						}
					}
					scale = (TYPE)0.0;
					for (i = 0; i < n; i++) {
						abs_val = SLAP_FABS(vp[i]);
						if (abs_val > scale) scale = abs_val;
					}
					if (scale > (TYPE)0.0) {
						sum = (TYPE)0.0;
						for (i = 0; i < n; i++) {
							ratio = vp[i] / scale;
							sum += ratio * ratio;
						}
						norm = scale * SLAP_SQRT(sum);
						if (norm > (TYPE)0.1) {
							for (i = 0; i < n; i++) vp[i] /= norm;
							break;
						}
					}
				}
			} else {
				vp = &V[(j + 1) * n];
				for (i = 0; i < n; i++) vp[i] = w[i] / norm;
				beta_prev = norm;
			}
		}
	}

	beta_last = (actual_m == m) ? beta[actual_m - 1] : (TYPE)0.0;

	/* Norma di Frobenius di T_m per la soglia relativa di arresto */
	t_frob_sq = (TYPE)0.0;
	for (j = 0; j < actual_m; j++) {
		t_frob_sq += alpha[j] * alpha[j];
		if (j + 1 < actual_m) t_frob_sq += (TYPE)2.0 * beta[j] * beta[j];
	}
	norm = SLAP_SQRT(t_frob_sq);

	/* 3. Risoluzione dello spettro della matrice tridiagonale T_m (actual_m x actual_m) */
	if (!slap_tridiag_qr_(actual_m, alpha, beta, Zt, tol * (TYPE)0.01)) {
		free(V); free(w); free(alpha); free(beta); free(Zt);
		return NULL;
	}

	/* 4. Verifica del residuo esatto di Ritz: ||A*x_j - theta_j*x_j||_2 = |beta_last * Zt[j, actual_m-1]| */
	converged = 1;
	if (actual_m < n && beta_last > (TYPE)0.0) {
		for (j = 0; j < k; j++) {
			res_bound = SLAP_FABS(beta_last * Zt[j * actual_m + (actual_m - 1)]);
			if (res_bound > tol * (norm + SLAP_FABS(alpha[j]) + (TYPE)1.0)) {
				converged = 0;
				break;
			}
		}
	}

	/* 5. Estrazione dei primi 'k' autovalori (valori di Ritz) */
	eigvals = mat_new(k, 1);
	if (!eigvals) {
		free(V); free(w); free(alpha); free(beta); free(Zt);
		return NULL;
	}
	for (j = 0; j < k; j++) eigvals->data[j] = alpha[j];

	/* 6. Ricostruzione degli autovettori (vettori di Ritz): X = V_m^T * S_k (n x k) */
	if (eigenvecs_out) {
		X = mat_new(n, k);
		if (!X) {
			mat_free(eigvals);
			free(V); free(w); free(alpha); free(beta); free(Zt);
			return NULL;
		}

		/* Ciclo cache-friendly: accumula per ciascun vettore di base p = 0..actual_m-1 */
		for (p = 0; p < actual_m; p++) {
			vp = &V[p * n];
			for (j = 0; j < k; j++) {
				dot = Zt[j * actual_m + p];
				if (SLAP_FABS(dot) < SLAP_ALMOST_ZERO) continue;
				for (i = 0; i < n; i++) {
					X->data[i * k + j] += dot * vp[i];
				}
			}
		}

		/* Normalizzazione finale delle colonne di X */
		for (j = 0; j < k; j++) {
			scale = (TYPE)0.0;
			for (i = 0; i < n; i++) {
				abs_val = SLAP_FABS(X->data[i * k + j]);
				if (abs_val > scale) scale = abs_val;
			}
			if (scale > (TYPE)0.0) {
				sum = (TYPE)0.0;
				for (i = 0; i < n; i++) {
					ratio = X->data[i * k + j] / scale;
					sum += ratio * ratio;
				}
				norm = scale * SLAP_SQRT(sum);
				for (i = 0; i < n; i++) X->data[i * k + j] /= norm;
			}
		}

		*eigenvecs_out = X;
	}

	free(V);
	free(w);
	free(alpha);
	free(beta);
	free(Zt);

	if (!converged) SLAP_SET_ERR(SLAP_ERR_CONVERGENCE);
	else SLAP_SET_ERR(SLAP_OK);

	return eigvals;
}

#endif /* SLAP_EIGEN_LANCSOZ */
