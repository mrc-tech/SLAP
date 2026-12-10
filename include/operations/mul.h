// --- efficient matrix multiplication ---

/* mat_mul_cache1 (mul.h): Era il primo prototipo di ottimizzazione cache, 
ormai completamente superato da mat_mul (che ha in piu' lo skip sugli zeri) 
e da mat_mul_blocked / mat_mul_Winograd. */
//mat* mat_mul_cache1(const mat* m1, const mat* m2)
//{
//	// multiply two matrices
//	// cache optimization with loop interchanging
//	mat *m;
//	unsigned int r, c, i;
//	if(!m1 || !m2){ SLAP_FAIL(SLAP_ERR_NULL, "mat_mul_cache1", "m1 or m2 is NULL"); return NULL; }
//	if(m1->n_cols != m2->n_rows){ SLAP_FAIL(SLAP_ERR_DIM, "mat_mul_cache1", "incompatible dimensions"); return NULL; }
//	m = mat_new(m1->n_rows, m2->n_cols); // also set all values to zero
//	if(!m) return NULL;
//	for(r=0; r<m->n_rows; r++){
//		for(i=0; i<m1->n_cols; i++){ // swapped with the for below
//			for(c=0; c<m->n_cols; c++){
//				m->data[r*m->n_cols+c] += m1->data[r*m1->n_cols+i] * m2->data[i*m2->n_cols+c];
//			}
//		}
//	}
//	SLAP_SUCCESS();
//	return m;
//}


int mat_mul_Hadamard_r(mat* A, mat* B)
{
	// tensor inner product (element-wise)
	// put the result into A (reference)
	unsigned int i;
	if(!A || !B){ SLAP_FAIL(SLAP_ERR_NULL, "mat_mul_Hadamard_r", "A or B is NULL"); return 0; }
	if((A->n_rows != B->n_rows) || (A->n_cols != B->n_cols)){ SLAP_FAIL(SLAP_ERR_DIM, "mat_mul_Hadamard_r", "dimension mismatch"); return 0; } // dimension of A and B must be the same
	for(i=0; i<A->n_rows*A->n_cols; i++) A->data[i] *= B->data[i];
	SLAP_SUCCESS();
	return 1;
}


