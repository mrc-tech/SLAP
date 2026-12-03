/*
	Strassen Matrix Multiplication (ANSI C89)
	Dipende da: defs.h, datatype.h, basicops.h
*/
#ifndef SLAP_STRASSEN
#define SLAP_STRASSEN

/* Soglia sotto la quale si usa il prodotto classico cache-friendly.
 * Personalizzabile prima dell'inclusione dell'header. */
#ifndef SLAP_STRASSEN_THRESHOLD
	#define SLAP_STRASSEN_THRESHOLD 64
#endif


/* Caso base n x n con cicli row-major R -> I -> C (come mat_mul) */
static void slap_strassen_base_(const TYPE *A, unsigned int lda,
                                const TYPE *B, unsigned int ldb,
                                TYPE *C, unsigned int ldc,
                                unsigned int n)
{
	unsigned int r, i, c;
	TYPE a_val;

	for (r = 0; r < n; r++) {
		for (c = 0; c < n; c++) {
			C[r * ldc + c] = (TYPE)0.0;
		}
	}

	for (r = 0; r < n; r++) {
		for (i = 0; i < n; i++) {
			a_val = A[r * lda + i];
			if (SLAP_FABS(a_val) < SLAP_ALMOST_ZERO) continue;
			for (c = 0; c < n; c++) {
				C[r * ldc + c] += a_val * B[i * ldb + c];
			}
		}
	}
}


/* Operazioni elementari su blocchi n x n con stride arbitrario */
static void slap_blk_add_(const TYPE *A, unsigned int lda,
                          const TYPE *B, unsigned int ldb,
                          TYPE *D, unsigned int ldd,
                          unsigned int n)
{
	unsigned int r, c;
	for (r = 0; r < n; r++) {
		for (c = 0; c < n; c++) {
			D[r * ldd + c] = A[r * lda + c] + B[r * ldb + c];
		}
	}
}

static void slap_blk_sub_(const TYPE *A, unsigned int lda,
                          const TYPE *B, unsigned int ldb,
                          TYPE *D, unsigned int ldd,
                          unsigned int n)
{
	unsigned int r, c;
	for (r = 0; r < n; r++) {
		for (c = 0; c < n; c++) {
			D[r * ldd + c] = A[r * lda + c] - B[r * ldb + c];
		}
	}
}

static void slap_blk_copy_(const TYPE *S, unsigned int lds,
                           TYPE *D, unsigned int ldd,
                           unsigned int n)
{
	unsigned int r;
	for (r = 0; r < n; r++) {
		memcpy(&D[r * ldd], &S[r * lds], n * sizeof(TYPE));
	}
}

static void slap_blk_acc_add_(TYPE *D, unsigned int ldd,
                              const TYPE *S, unsigned int lds,
                              unsigned int n)
{
	unsigned int r, c;
	for (r = 0; r < n; r++) {
		for (c = 0; c < n; c++) {
			D[r * ldd + c] += S[r * lds + c];
		}
	}
}

static void slap_blk_acc_sub_(TYPE *D, unsigned int ldd,
                              const TYPE *S, unsigned int lds,
                              unsigned int n)
{
	unsigned int r, c;
	for (r = 0; r < n; r++) {
		for (c = 0; c < n; c++) {
			D[r * ldd + c] -= S[r * lds + c];
		}
	}
}


/*
 * Nucleo ricorsivo di Strassen su matrici quadrate n x n.
 * Richiede che n sia divisibile per 2 ad ogni livello fino a <= SLAP_STRASSEN_THRESHOLD.
 * work deve puntare a un buffer di almeno n * n elementi TYPE.
 */
static void slap_strassen_rec_(const TYPE *A, unsigned int lda,
                               const TYPE *B, unsigned int ldb,
                               TYPE *C, unsigned int ldc,
                               unsigned int n, TYPE *work)
{
	unsigned int h, h2;
	const TYPE *A11, *A12, *A21, *A22;
	const TYPE *B11, *B12, *B21, *B22;
	TYPE *C11, *C12, *C21, *C22;
	TYPE *T1, *T2, *M, *next_work;

	if (n <= SLAP_STRASSEN_THRESHOLD) {
		slap_strassen_base_(A, lda, B, ldb, C, ldc, n);
		return;
	}

	h  = n >> 1;
	h2 = h * h;

	/* Puntatori ai 4 quadranti (nessuna copia) */
	A11 = A;
	A12 = A + h;
	A21 = A + h * lda;
	A22 = A + h * lda + h;

	B11 = B;
	B12 = B + h;
	B21 = B + h * ldb;
	B22 = B + h * ldb + h;

	C11 = C;
	C12 = C + h;
	C21 = C + h * ldc;
	C22 = C + h * ldc + h;

	/* Suddivisione del workspace per il livello corrente */
	T1        = work;
	T2        = work + h2;
	M         = work + 2 * h2;
	next_work = work + 3 * h2;

	/* M1 = (A11 + A22) * (B11 + B22)  -->  C11 = M1, C22 = M1 */
	slap_blk_add_(A11, lda, A22, lda, T1, h, h);
	slap_blk_add_(B11, ldb, B22, ldb, T2, h, h);
	slap_strassen_rec_(T1, h, T2, h, M, h, h, next_work);
	slap_blk_copy_(M, h, C11, ldc, h);
	slap_blk_copy_(M, h, C22, ldc, h);

	/* M2 = (A21 + A22) * B11          -->  C21 = M2, C22 -= M2 */
	slap_blk_add_(A21, lda, A22, lda, T1, h, h);
	slap_strassen_rec_(T1, h, B11, ldb, M, h, h, next_work);
	slap_blk_copy_(M, h, C21, ldc, h);
	slap_blk_acc_sub_(C22, ldc, M, h, h);

	/* M3 = A11 * (B12 - B22)          -->  C12 = M3, C22 += M3 */
	slap_blk_sub_(B12, ldb, B22, ldb, T2, h, h);
	slap_strassen_rec_(A11, lda, T2, h, M, h, h, next_work);
	slap_blk_copy_(M, h, C12, ldc, h);
	slap_blk_acc_add_(C22, ldc, M, h, h);

	/* M4 = A22 * (B21 - B11)          -->  C11 += M4, C21 += M4 */
	slap_blk_sub_(B21, ldb, B11, ldb, T2, h, h);
	slap_strassen_rec_(A22, lda, T2, h, M, h, h, next_work);
	slap_blk_acc_add_(C11, ldc, M, h, h);
	slap_blk_acc_add_(C21, ldc, M, h, h);

	/* M5 = (A11 + A12) * B22          -->  C11 -= M5, C12 += M5 */
	slap_blk_add_(A11, lda, A12, lda, T1, h, h);
	slap_strassen_rec_(T1, h, B22, ldb, M, h, h, next_work);
	slap_blk_acc_sub_(C11, ldc, M, h, h);
	slap_blk_acc_add_(C12, ldc, M, h, h);

	/* M6 = (A21 - A11) * (B11 + B12)  -->  C22 += M6 */
	slap_blk_sub_(A21, lda, A11, lda, T1, h, h);
	slap_blk_add_(B11, ldb, B12, ldb, T2, h, h);
	slap_strassen_rec_(T1, h, T2, h, M, h, h, next_work);
	slap_blk_acc_add_(C22, ldc, M, h, h);

	/* M7 = (A12 - A22) * (B21 + B22)  -->  C11 += M7 */
	slap_blk_sub_(A12, lda, A22, lda, T1, h, h);
	slap_blk_add_(B21, ldb, B22, ldb, T2, h, h);
	slap_strassen_rec_(T1, h, T2, h, M, h, h, next_work);
	slap_blk_acc_add_(C11, ldc, M, h, h);
}


/*
 * Calcola la dimensione minima >= max_dim divisibile per 2^d
 * tale che (padded / 2^d) <= SLAP_STRASSEN_THRESHOLD.
 * Ritorna 0 in caso di overflow su unsigned int.
 */
static unsigned int slap_strassen_padded_size_(unsigned int max_dim)
{
	unsigned int shift = 1;
	unsigned int rem;

	while (((max_dim - 1) / shift + 1) > SLAP_STRASSEN_THRESHOLD) {
		if (shift > ((unsigned int)-1) / 2) return 0;
		shift <<= 1;
	}

	rem = max_dim % shift;
	if (rem == 0) return max_dim;
	if (max_dim > ((unsigned int)-1) - (shift - rem)) return 0;
	return max_dim + (shift - rem);
}


/*
 * Moltiplicazione matriciale con algoritmo di Strassen: C = m1 * m2.
 * Supporta matrici di dimensioni arbitrarie (anche rettangolari e dispari).
 */
mat* mat_mul_Strassen(const mat *m1, const mat *m2)
{
	unsigned int m, k, p, max_dim, padded, padded_sq, r;
	TYPE *work, *Ap, *Bp, *Cp;
	mat *C;

	if (!m1 || !m2) { SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
	if (m1->n_cols != m2->n_rows) { SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }

	m = m1->n_rows;
	k = m1->n_cols;
	p = m2->n_cols;

	/* Se almeno una dimensione e' sotto soglia, conviene il prodotto classico */
	if (m <= SLAP_STRASSEN_THRESHOLD ||
	    k <= SLAP_STRASSEN_THRESHOLD ||
	    p <= SLAP_STRASSEN_THRESHOLD) {
		return mat_mul(m1, m2);
	}

	max_dim = MAX(m, MAX(k, p));
	padded  = slap_strassen_padded_size_(max_dim);
	if (padded == 0 || padded > ((unsigned int)-1) / padded) {
		SLAP_SET_ERR(SLAP_ERR_OVERFLOW);
		return NULL;
	}
	padded_sq = padded * padded;
	if (padded_sq > ((unsigned int)-1) / sizeof(TYPE)) {
		SLAP_SET_ERR(SLAP_ERR_OVERFLOW);
		return NULL;
	}

	work = (TYPE *)malloc(padded_sq * sizeof(TYPE));
	if (!work) {
		SLAP_SET_ERR(SLAP_ERR_MEM);
		return NULL;
	}

	/* Percorso veloce: matrici gia' quadrate della dimensione richiesta (zero padding) */
	if (m == padded && k == padded && p == padded) {
		C = mat_new(m, p);
		if (!C) {
			free(work);
			return NULL;
		}
		slap_strassen_rec_(m1->data, padded, m2->data, padded,
		                   C->data, padded, padded, work);
		free(work);
		SLAP_SET_ERR(SLAP_OK);
		return C;
	}

	/* Allocazione buffer con zero-padding */
	Ap = (TYPE *)calloc(padded_sq, sizeof(TYPE));
	Bp = (TYPE *)calloc(padded_sq, sizeof(TYPE));
	Cp = (TYPE *)calloc(padded_sq, sizeof(TYPE));
	if (!Ap || !Bp || !Cp) {
		free(Ap);
		free(Bp);
		free(Cp);
		free(work);
		SLAP_SET_ERR(SLAP_ERR_MEM);
		return NULL;
	}

	for (r = 0; r < m; r++) {
		memcpy(&Ap[r * padded], &m1->data[r * k], k * sizeof(TYPE));
	}
	for (r = 0; r < k; r++) {
		memcpy(&Bp[r * padded], &m2->data[r * p], p * sizeof(TYPE));
	}

	slap_strassen_rec_(Ap, padded, Bp, padded, Cp, padded, padded, work);

	free(Ap);
	free(Bp);
	free(work);

	C = mat_new(m, p);
	if (!C) {
		free(Cp);
		return NULL;
	}

	for (r = 0; r < m; r++) {
		memcpy(&C->data[r * p], &Cp[r * padded], p * sizeof(TYPE));
	}

	free(Cp);
	SLAP_SET_ERR(SLAP_OK);
	return C;
}

// --------------------------------------------------------------------------------

/*
	Strassen-Winograd Matrix Multiplication (ANSI C89)
	Schedule a 15 somme e 2 buffer temporanei per livello (< 2/3 N^2 workspace).
	Dipende da: defs.h, datatype.h, basicops.h
*/
#ifndef SLAP_WINOGRAD_THRESHOLD
	#define SLAP_WINOGRAD_THRESHOLD 64
#endif


/* Caso base n x n cache-friendly (R -> I -> C) */
static void slap_wino_base_(const TYPE *A, unsigned int lda,
                            const TYPE *B, unsigned int ldb,
                            TYPE *C, unsigned int ldc,
                            unsigned int n)
{
	unsigned int r, i, c;
	TYPE a_val;

	for (r = 0; r < n; r++) {
		for (c = 0; c < n; c++) {
			C[r * ldc + c] = (TYPE)0.0;
		}
	}

	for (r = 0; r < n; r++) {
		for (i = 0; i < n; i++) {
			a_val = A[r * lda + i];
			if (SLAP_FABS(a_val) < SLAP_ALMOST_ZERO) continue;
			for (c = 0; c < n; c++) {
				C[r * ldc + c] += a_val * B[i * ldb + c];
			}
		}
	}
}


/* Primitive su blocchi n x n con stride arbitrario */
static void slap_wblk_add_(const TYPE *A, unsigned int lda,
                           const TYPE *B, unsigned int ldb,
                           TYPE *D, unsigned int ldd,
                           unsigned int n)
{
	unsigned int r, c;
	for (r = 0; r < n; r++) {
		for (c = 0; c < n; c++) {
			D[r * ldd + c] = A[r * lda + c] + B[r * ldb + c];
		}
	}
}

static void slap_wblk_sub_(const TYPE *A, unsigned int lda,
                           const TYPE *B, unsigned int ldb,
                           TYPE *D, unsigned int ldd,
                           unsigned int n)
{
	unsigned int r, c;
	for (r = 0; r < n; r++) {
		for (c = 0; c < n; c++) {
			D[r * ldd + c] = A[r * lda + c] - B[r * ldb + c];
		}
	}
}

/* D += S */
static void slap_wblk_acc_add_(TYPE *D, unsigned int ldd,
                               const TYPE *S, unsigned int lds,
                               unsigned int n)
{
	unsigned int r, c;
	for (r = 0; r < n; r++) {
		for (c = 0; c < n; c++) {
			D[r * ldd + c] += S[r * lds + c];
		}
	}
}

/* D -= S */
static void slap_wblk_acc_sub_(TYPE *D, unsigned int ldd,
                               const TYPE *S, unsigned int lds,
                               unsigned int n)
{
	unsigned int r, c;
	for (r = 0; r < n; r++) {
		for (c = 0; c < n; c++) {
			D[r * ldd + c] -= S[r * lds + c];
		}
	}
}

/* D = S - D (sottrazione inversa in-place) */
static void slap_wblk_rsub_(TYPE *D, unsigned int ldd,
                            const TYPE *S, unsigned int lds,
                            unsigned int n)
{
	unsigned int r, c;
	for (r = 0; r < n; r++) {
		for (c = 0; c < n; c++) {
			D[r * ldd + c] = S[r * lds + c] - D[r * ldd + c];
		}
	}
}


/*
 * Nucleo ricorsivo di Strassen-Winograd (15 somme, 0 copie, 2 buffer/livello).
 * work deve puntare a un buffer di almeno (2/3) * n^2 elementi TYPE.
 */
static void slap_winograd_rec_(const TYPE *A, unsigned int lda,
                               const TYPE *B, unsigned int ldb,
                               TYPE *C, unsigned int ldc,
                               unsigned int n, TYPE *work)
{
	unsigned int h, h2;
	const TYPE *A11, *A12, *A21, *A22;
	const TYPE *B11, *B12, *B21, *B22;
	TYPE *C11, *C12, *C21, *C22;
	TYPE *W1, *W2, *next_work;

	if (n <= SLAP_WINOGRAD_THRESHOLD) {
		slap_wino_base_(A, lda, B, ldb, C, ldc, n);
		return;
	}

	h  = n >> 1;
	h2 = h * h;

	A11 = A;
	A12 = A + h;
	A21 = A + h * lda;
	A22 = A + h * lda + h;

	B11 = B;
	B12 = B + h;
	B21 = B + h * ldb;
	B22 = B + h * ldb + h;

	C11 = C;
	C12 = C + h;
	C21 = C + h * ldc;
	C22 = C + h * ldc + h;

	W1        = work;
	W2        = work + h2;
	next_work = work + 2 * h2;

	/* 1) S3 = A11 - A21, S7 = B22 - B12, C21 = P4 = S3 * S7 */
	slap_wblk_sub_(A11, lda, A21, lda, W1, h, h);
	slap_wblk_sub_(B22, ldb, B12, ldb, W2, h, h);
	slap_winograd_rec_(W1, h, W2, h, C21, ldc, h, next_work);

	/* 2) S1 = A21 + A22, S5 = B12 - B11, C22 = P5 = S1 * S5 */
	slap_wblk_add_(A21, lda, A22, lda, W1, h, h);
	slap_wblk_sub_(B12, ldb, B11, ldb, W2, h, h);
	slap_winograd_rec_(W1, h, W2, h, C22, ldc, h, next_work);

	/* 3) S2 = S1 - A11, S6 = B22 - S5, C12 = P1 = S2 * S6 */
	slap_wblk_acc_sub_(W1, h, A11, lda, h);
	slap_wblk_rsub_(W2, h, B22, ldb, h);
	slap_winograd_rec_(W1, h, W2, h, C12, ldc, h, next_work);

	/* 4) S4 = A12 - S2, C11 = P6 = S4 * B22 */
	slap_wblk_rsub_(W1, h, A12, lda, h);
	slap_winograd_rec_(W1, h, B22, ldb, C11, ldc, h, next_work);

	/* 5) S8 = S6 - B21, W1 = P7 = A22 * S8 */
	slap_wblk_acc_sub_(W2, h, B21, ldb, h);
	slap_winograd_rec_(A22, lda, W2, h, W1, h, h, next_work);

	/* 6) W2 = P2 = A11 * B11 */
	slap_winograd_rec_(A11, lda, B11, ldb, W2, h, h, next_work);

	/* 7) Ricombinazione in-place */
	slap_wblk_acc_add_(C12, ldc, W2,  h,   h); /* C12 = T1 = P1 + P2 */
	slap_wblk_acc_add_(C21, ldc, C12, ldc, h); /* C21 = T2 = T1 + P4 */
	slap_wblk_acc_add_(C12, ldc, C22, ldc, h); /* C12 = T1 + P5 */
	slap_wblk_acc_add_(C12, ldc, C11, ldc, h); /* C12 = T1 + P5 + P6 (finale) */
	slap_wblk_acc_add_(C22, ldc, C21, ldc, h); /* C22 = T2 + P5      (finale) */
	slap_wblk_acc_sub_(C21, ldc, W1,  h,   h); /* C21 = T2 - P7      (finale) */

	/* 8) C11 = P3 = A12 * B21, poi C11 += P2 (finale) */
	slap_winograd_rec_(A12, lda, B21, ldb, C11, ldc, h, next_work);
	slap_wblk_acc_add_(C11, ldc, W2, h, h);
}


/* Padding minimo divisibile per 2^d tale che padded / 2^d <= soglia */
static unsigned int slap_wino_padded_size_(unsigned int max_dim)
{
	unsigned int shift = 1;
	unsigned int rem;

	while (((max_dim - 1) / shift + 1) > SLAP_WINOGRAD_THRESHOLD) {
		if (shift > ((unsigned int)-1) / 2) return 0;
		shift <<= 1;
	}

	rem = max_dim % shift;
	if (rem == 0) return max_dim;
	if (max_dim > ((unsigned int)-1) - (shift - rem)) return 0;
	return max_dim + (shift - rem);
}


/*
 * Moltiplicazione matriciale con variante Strassen-Winograd: C = m1 * m2.
 * Supporta matrici di dimensioni arbitrarie (quadrate, rettangolari, dispari).
 */
mat* mat_mul_Winograd(const mat *m1, const mat *m2)
{
	unsigned int m, k, p, max_dim, padded, padded_sq, work_elems, r;
	TYPE *work, *Ap, *Bp, *Cp;
	mat *C;

	if (!m1 || !m2) { SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
	if (m1->n_cols != m2->n_rows) { SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }

	m = m1->n_rows;
	k = m1->n_cols;
	p = m2->n_cols;

	if (m <= SLAP_WINOGRAD_THRESHOLD ||
	    k <= SLAP_WINOGRAD_THRESHOLD ||
	    p <= SLAP_WINOGRAD_THRESHOLD) {
		return mat_mul(m1, m2);
	}

	max_dim = MAX(m, MAX(k, p));
	padded  = slap_wino_padded_size_(max_dim);
	if (padded == 0 || padded > ((unsigned int)-1) / padded) {
		SLAP_SET_ERR(SLAP_ERR_OVERFLOW);
		return NULL;
	}
	padded_sq = padded * padded;
	if (padded_sq > ((unsigned int)-1) / sizeof(TYPE)) {
		SLAP_SET_ERR(SLAP_ERR_OVERFLOW);
		return NULL;
	}

	/* (2/3) * padded_sq calcolato senza rischio di overflow intermedio */
	work_elems = (padded_sq / 3) * 2 + 2;

	work = (TYPE *)malloc(work_elems * sizeof(TYPE));
	if (!work) {
		SLAP_SET_ERR(SLAP_ERR_MEM);
		return NULL;
	}

	/* Percorso veloce senza padding */
	if (m == padded && k == padded && p == padded) {
		C = mat_new(m, p);
		if (!C) {
			free(work);
			return NULL;
		}
		slap_winograd_rec_(m1->data, padded, m2->data, padded,
		                   C->data, padded, padded, work);
		free(work);
		SLAP_SET_ERR(SLAP_OK);
		return C;
	}

	/* Percorso generale con zero-padding */
	Ap = (TYPE *)calloc(padded_sq, sizeof(TYPE));
	Bp = (TYPE *)calloc(padded_sq, sizeof(TYPE));
	Cp = (TYPE *)calloc(padded_sq, sizeof(TYPE));
	if (!Ap || !Bp || !Cp) {
		free(Ap);
		free(Bp);
		free(Cp);
		free(work);
		SLAP_SET_ERR(SLAP_ERR_MEM);
		return NULL;
	}

	for (r = 0; r < m; r++) {
		memcpy(&Ap[r * padded], &m1->data[r * k], k * sizeof(TYPE));
	}
	for (r = 0; r < k; r++) {
		memcpy(&Bp[r * padded], &m2->data[r * p], p * sizeof(TYPE));
	}

	slap_winograd_rec_(Ap, padded, Bp, padded, Cp, padded, padded, work);

	free(Ap);
	free(Bp);
	free(work);

	C = mat_new(m, p);
	if (!C) {
		free(Cp);
		return NULL;
	}

	for (r = 0; r < m; r++) {
		memcpy(&C->data[r * p], &Cp[r * padded], p * sizeof(TYPE));
	}

	free(Cp);
	SLAP_SET_ERR(SLAP_OK);
	return C;
}




#endif /* SLAP_STRASSEN */
