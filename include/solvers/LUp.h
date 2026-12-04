/*
	LU factorialization (or decomposition) with partial pivoting
	
	P * A = L * U
		A : square matrix to be decomposed
		P : represents any valid (row) permutation of the Identity I matrix, and it’s computed during the process
		L : is a lower diagonal matrix, with all the elements of the first diagonal = 1
		U : is an upper diagonal matrix
*/
#ifndef SLAP_LUP
#define SLAP_LUP

#include "Gauss.h" // for the Gaussian elimination routines


typedef struct _mat_lup {
	mat *L;
	mat *U;
	mat *P;
	unsigned int num_permutations; // useful when computing the determinant
} mat_lup;


mat_lup* mat_lup_new(mat *L, mat *U, mat *P, unsigned int num_permutations)
{
	if(!L || !U || !P){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
	mat_lup *m = malloc(sizeof(*m));
//	MEM_CHECK(m);
	if(!m){ SLAP_SET_ERR(SLAP_ERR_MEM); return NULL; }
	m->L = L;
	m->U = U;
	m->P = P;
	m->num_permutations = num_permutations;
	SLAP_SUCCESS();
	return m;
}

void mat_lup_free(mat_lup* lu)
{
	if(lu){
		mat_free(lu->L);
		mat_free(lu->U);
		mat_free(lu->P);
		free(lu);
	}
}


int mat_setdiag(mat *m, TYPE value)
{
	// Sets all elements of the matrix to given value
	unsigned int i;
	if(m->n_rows != m->n_cols){ /* SLAP_ERROR(CANNOT_SET_DIAG, value); */ return 0; }
	for(i=0; i<m->n_rows; i++) m->data[i*m->n_cols+i] = value;
	return 1;
}


int mat_absmaxr(const mat *m, unsigned int k)
{
	// Finds the id of the max on the column (starting from k -> num_rows)
	unsigned int i;
	TYPE max = fabs(m->data[k*m->n_cols+k]);
	int maxIdx = k;
	for(i=k+1; i<m->n_rows; i++){
		if(fabs(m->data[i*m->n_cols+k]) > max){
			max = fabs(m->data[i*m->n_cols+k]);
			maxIdx = i;
		}
	}
	return maxIdx;
}


mat_lup* mat_lup_solve(const mat *m)
{
	// perform the LU(P) factorization
	mat_lup *lu;
	unsigned int n, i, j, k, pivot_row;
	TYPE max_scaled, scaled_val, val, factor;
	TYPE *row_scale; // scala per ogni riga
	TYPE norm_A, sing_tol; // per la tolleranza
	
	if(!m){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
	if(m->n_rows != m->n_cols){ SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }
	
	n = m->n_rows;
	lu = (mat_lup*)malloc(sizeof(mat_lup));
	row_scale = (TYPE *)malloc(n * sizeof(TYPE));
	if(!lu || !row_scale){ free(lu); free(row_scale); SLAP_SET_ERR(SLAP_ERR_MEM); return NULL; }
	
	lu->L = mat_eye(n); // mat_new(m->n_rows, m->n_rows); ?? tanto e' sempre quadrata...
	lu->U = mat_copy(m);
	lu->P = mat_eye(n);
	lu->num_permutations = 0;
	if(!lu->L || !lu->U || !lu->P){ free(row_scale); mat_lup_free(lu); return NULL; }
	
	/* Calcola il fattore di scala (massimo valore assoluto) di ogni riga */
	for(i=0; i<n; i++){
		row_scale[i] = (TYPE)0.0;
		for(j=0; j<n; j++){
			val = SLAP_FABS(m->data[i*n + j]);
			if(val > row_scale[i]) row_scale[i] = val;
		}
		/* Se una riga e' interamente nulla, la matrice e' singolare */
		if(row_scale[i] <= SLAP_ALMOST_ZERO){
			free(row_scale); mat_lup_free(lu);
			SLAP_SET_ERR(SLAP_ERR_SINGULAR);
			return NULL;
		}
	}
	
	/* Prima del ciclo for(k=0; ...), calcola il massimo elemento assoluto di m (norma infinito/max) */
	norm_A = (TYPE)0.0;
	for(i=0; i<n; i++) for(j=0; j<n; j++){ val = SLAP_FABS(m->data[j*n+i]) / row_scale[i]; if(val>norm_A) norm_A = val; }
	sing_tol = SLAP_MIN_COEF * ((TYPE)1.0 + norm_A);
	
	// eliminazione di Gauss con pivoting parziale scalato
	for(k=0; k<m->n_cols; k++){
		/* Partial pivoting */
		// Retrieves the row with the biggest element for column (k)
		pivot_row = k;
		max_scaled = SLAP_FABS(lu->U->data[k*n + k]) / row_scale[k]; // massimo valore scalato
		for(i=k+1; i<n; i++){
			scaled_val = SLAP_FABS(lu->U->data[i*n + k]) / row_scale[i];
			if(scaled_val > max_scaled){ max_scaled = scaled_val; pivot_row = i; }
		}
		/* Verifica singolarita' relativa alla scala della riga */
//		if(max_scaled < SLAP_ALMOST_ZERO){ // evita la divisione per zero --- CON QUESTO NON PASSA IL TEST!!!
//		if(max_scaled < (TYPE)n*SLAP_MIN_COEF){ // non so come mai, ma questo fa passare il test MI SA CHE ERA MEGLIO PRIMA
		if(max_scaled < sing_tol){ // questo controllo mi sembra il migliore.
			free(row_scale);
			mat_lup_free(lu); // Evita il memory leak liberando la memoria prima di uscire
			SLAP_SET_ERR(SLAP_ERR_SINGULAR); // errore: divisione per zero
//			SLAP_ERROR(CANNOT_LU_MATRIX_DEGENERATE); // MOSTRARE ANCHE LA RIGA E COLONNA CHE HA FALLITO??
			return NULL;
		}
		if(pivot_row != k){
			// Pivots LU and P accordingly to the rule
			mat_swaprows(lu->U, k, pivot_row);
			mat_swaprows(lu->P, k, pivot_row);
			SLAP_SWAP(row_scale[k], row_scale[pivot_row]); /* Scambia anche i fattori di scala */
			for(j=0; j<k; j++) SLAP_SWAP(lu->L->data[k*m->n_rows+j], lu->L->data[pivot_row*m->n_rows+j]); /* Swap already computed columns of L */
			lu->num_permutations++; // Keep the number of permutations to easily calculate the determinant sign afterwards
		}
		for(i=k+1; i<m->n_rows; i++){
			factor = lu->U->data[i*m->n_rows+k] / lu->U->data[k*m->n_rows+k];
			lu->L->data[i*m->n_rows+k] = factor;
			lu->U->data[i*m->n_rows+k] = (TYPE)0.0;
			for(j=k+1; j<m->n_rows; j++) lu->U->data[i*m->n_rows+j] -= factor * lu->U->data[k*m->n_rows+j];
		}
	}
	free(row_scale);
	SLAP_SET_ERR(SLAP_OK);
	return lu;
}

mat *mat_solve_lup(const mat_lup *lu, const mat *b)
{
	// dovrebbe sostituire la funzione solve_lu e funzioni ausiliarie
	mat *pb, *y, *x;
	unsigned int n, i, j;
	TYPE sum;
	TYPE norm_A, sing_tol, val;
	
	if(!lu || !b){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
	n = lu->U->n_rows;
	if(b->n_rows != n || b->n_cols != 1){ SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }
	
	pb = mat_mul(lu->P, b);
	y = mat_new(n, 1);
	x = mat_new(n, 1);
	if(!pb || !y || !x){ mat_free(pb); mat_free(y); mat_free(x); return NULL; }
	
	/* Forward substitution: L * y = P * b (L has unit diagonal) */
	for(i=0; i<n; i++){
		sum = pb->data[i];
		for(j=0; j<i; j++) sum -= lu->L->data[i*n+j] * y->data[j];
		y->data[i] = sum;
	}
	
	/* calcola il massimo elemento assoluto di m (norma infinito/max) */
	norm_A = (TYPE)0.0;
	for(i=0; i<n*n; i++){ val = SLAP_FABS(lu->U->data[i]); if(val>norm_A) norm_A = val; }
	sing_tol = SLAP_MIN_COEF * ((TYPE)1.0 + norm_A);
	
	/* Backward substitution: U * x = y */
	for(i=n; i-->0; ) {
//		if(SLAP_FABS(lu->U->data[i*n+i]) < SLAP_ALMOST_ZERO){
		if(SLAP_FABS(lu->U->data[i*n+i]) < sing_tol){
			mat_free(pb); mat_free(y); mat_free(x);
			SLAP_FAIL(SLAP_ERR_SINGULAR, "mat_solve_lup", "zero diagonal entry in U");
			return NULL;
		}
		sum = y->data[i];
		for(j=i+1; j<n; j++) sum -= lu->U->data[i*n+j] * x->data[j];
		x->data[i] = sum / lu->U->data[i*n+i];
    }
    
	mat_free(pb);
	mat_free(y);
	SLAP_SET_ERR(SLAP_OK);
	return x;
}



// Forward substitution algorithm
// Solves the linear system L * x = b
//
// L is lower triangular matrix of size NxN
// B is column matrix of size Nx1
// x is the solution column matrix of size Nx1
//
// Note: In case L is not a lower triangular matrix, the algorithm will try to
// select only the lower triangular part of the matrix L and solve the system
// with it.
//
// Note: In case any of the diagonal elements (L[i][i]) are 0 the system cannot
// be solved
//
// Note: This function is usually used with an L matrix from a LU decomposition
mat *solvefwd_lu(const mat *L, const mat *b)
{
	mat *x = mat_new(L->n_cols, 1);
	unsigned int i, j;
	TYPE tmp;
	for(i=0; i<L->n_cols; i++){
		tmp = b->data[i*b->n_cols];
		for(j=0; j<i; j++){
			tmp -= L->data[i*L->n_cols+j] * x->data[j*x->n_cols];
		}
		x->data[i*x->n_cols] = tmp / L->data[i*L->n_cols+i];
	}
	return x;
}

// Back substition algorithm
// Solves the linear system U *x = b
//
// U is an upper triangular matrix of size NxN
// B is a column matrix of size Nx1
// x is the solution column matrix of size Nx1
//
// Note in case U is not an upper triangular matrix, the algorithm will try to
// select only the upper triangular part of the matrix U and solve the system
// with it
//
// Note: In case any of the diagonal elements (U[i][i]) are 0 the system cannot
// be solved
mat *solvebck_lu(const mat *U, const mat *b)
{
	mat *x = mat_new(U->n_cols, 1);
	unsigned int i = U->n_cols, j;
	TYPE tmp;
	while(i-- > 0){
		tmp = b->data[i*b->n_cols];
		for(j=i; j<U->n_cols; j++) tmp -= U->data[i*U->n_cols+j] * x->data[j*x->n_cols];
		x->data[i*x->n_cols] = tmp / U->data[i*U->n_cols+i];
	}
	return x;
}



mat *solve_lu(const mat_lup *lu, const mat *b)
{
	// A CHE SERVE QUESTA FUNZIONE? E' UN REFUSO?
	// sarebbe meglio "mat_solve_lup" come nome
	return mat_solve_lup(lu, b);
}
/* VECCHIA VERSIONE:
mat *solve_lu(const mat_lup *lu, const mat* b)
{
	mat *Pb, *x, *y;
	if(lu == NULL){
//		SLAP_ERROR(CANNOT_SOLVE_LIN_SYS_INVALID_LU);
		return NULL;
	}
	if(lu->U->n_rows != b->n_rows || b->n_cols != 1){
//		SLAP_ERROR(CANNOT_SOLVE_LIN_SYS_INVALID_B,b->n_rows,b->n_cols,lu->U->n_rows,1);
		return NULL;
	}
	Pb = mat_mul(lu->P, b);
	
	y = solvefwd_lu(lu->L, Pb); // We solve L*y = P*b using forward substition
	x = solvebck_lu(lu->U, y); // We solve U*x=y
	
	mat_free(y);
	mat_free(Pb);
	return x;
}*/





#endif // SLAP_LUP

