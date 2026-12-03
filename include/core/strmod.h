/*
	matrix structure modification
*/
#ifndef SLAP_STRMOD
#define SLAP_STRMOD


mat* mat_remcol(const mat *m, unsigned int col)
{
	// remove the i-th column (start counting from zero)
	mat *res;
	unsigned int r, c, dst_c;
	if(!m){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
	if(m->n_cols <= 1){ SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }
	if(col >= m->n_cols){
//    	SLAP_FERROR(CANNOT_REMOVE_COLUMN, column, m->num_cols);
		SLAP_SET_ERR(SLAP_ERR_INDEX);
		return NULL;
	}
	res = mat_new(m->n_rows, m->n_cols-1);
	if(!res) return NULL;
	for(r=0; r<m->n_rows; r++){
		for(c=0,dst_c=0; c<m->n_cols; c++){
//			if(column != j) ret->data[i*ret->n_cols + k++] = m->data[i*m->n_cols + j]; VECCHIO CODICE
			if(c == col) continue;
			res->data[r * res->n_cols + dst_c] = m->data[r * m->n_cols + c];
			dst_c++;
		}
	}
	return res;
}

mat* mat_remrow(const mat *m, unsigned int row)
{
	// remove the i-th row (start counting from zero)
	mat *res;
	unsigned int r, dst_r;
	if(!m){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
	if(m->n_rows <= 1){ SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }
	if(row >= m->n_rows){
//    	SLAP_FERROR(CANNOT_REMOVE_ROW, row, m->num_rows);
		SLAP_SET_ERR(SLAP_ERR_INDEX);
		return NULL;
	}
	res = mat_new(m->n_rows-1, m->n_cols);
	if(!res) return NULL;
//	for(i=0,k=0; i<m->n_rows; i++){
//		if(row != i){
//			for(j=0; j<m->n_cols; j++){
//				res->data[k*ret->n_cols + j] = m->data[i*ret->n_cols + j];
//			}
//			k++;
//		}
//	} VECCHIO CODICE
	dst_r = 0;
	for(r=0; r<m->n_rows; r++){
        if(r == row) continue;
		memcpy(&res->data[dst_r * res->n_cols], &m->data[r * m->n_cols], m->n_cols * sizeof(TYPE));
		dst_r++;
	}
	return res;
}



mat *mat_getcol(const mat *m, unsigned int col)
{
	// return matrix column
	mat *res;
	unsigned int j; // indice per la riga
	if(!m){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; } // errore: matrice input non inizializzata
	if(col >= m->n_cols){
//		SLAP_FERROR(CANNOT_GET_COLUMN, col, m->num_cols);
		SLAP_SET_ERR(SLAP_ERR_INDEX);
		return NULL;
	}
	res = mat_new(m->n_rows, 1); // vettore
	if(!res) return NULL;
//	for(j=0; j<res->n_rows; j++) res->data[j*res->n_cols] = m->data[j*m->n_cols+col];
	for(j=0; j<res->n_rows; j++) res->data[j] = m->data[j*m->n_cols+col]; // i dati sono contigui per i vettori, sia per vettori colonna che riga
	SLAP_SET_ERR(SLAP_OK);
	return res;
}

TYPE *mat_getcol_array(const mat *m, unsigned int col)
{
	// return column via array
	TYPE *res;
	unsigned int i;
	if(!m){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
	if(col >= m->n_cols){ SLAP_SET_ERR(SLAP_ERR_INDEX); return NULL; }
	res = (TYPE*)malloc(m->n_rows * sizeof(TYPE));
	if(!res){ SLAP_SET_ERR(SLAP_ERR_MEM); return NULL; } // errore: non riesce ad allocare la memoria
	for(i=0; i<m->n_rows; i++) res[i] = m->data[i*m->n_cols+col];
	SLAP_SET_ERR(SLAP_OK);
	return res;
}

mat *mat_getrow(const mat *m, unsigned int row)
{
	// return matrix row
	mat *res;
	if(!m){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
	if(row >= m->n_rows){
//		SLAP_FERROR(CANNOT_GET_ROW, row, m->num_rows);
		SLAP_SET_ERR(SLAP_ERR_INDEX);
		return NULL;
	}
	res = mat_new(1, m->n_cols);
	if(!res) return NULL;
	memcpy(res->data, &m->data[row*m->n_cols], m->n_cols * sizeof(TYPE)); // memcopy perche' le matrici sono row-major (non vale per get_col)
	SLAP_SET_ERR(SLAP_OK);
	return res;
}

TYPE *mat_getrow_array(const mat *m, unsigned int row)
{
	// return a row via array
	TYPE *res;
	if(!m){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
	if(row >= m->n_rows){ SLAP_SET_ERR(SLAP_ERR_INDEX); return NULL; }
	res = (TYPE*)malloc(m->n_cols * sizeof(TYPE));
	if(!res){ SLAP_SET_ERR(SLAP_ERR_MEM); return NULL; } // errore: non riesce ad allocare la memoria
	memcpy(res, &m->data[row*m->n_cols], m->n_cols * sizeof(TYPE));
	SLAP_SET_ERR(SLAP_OK);
	return res;
}


mat* mat_get_diag(const mat *m)
{
	// returns the diagonal of the matrix m as a column vector
	unsigned int N, i;
	mat *d;
	if(!m){ SLAP_FAIL(SLAP_ERR_NULL, "mat_get_diag", "input matrix is NULL"); return NULL; }
	N = MIN(m->n_rows,m->n_cols); // for non-square matrices
	d = mat_new(N, 1); // column vector
	if(!d) return NULL;
	for(i=0; i<N; i++) d->data[i] = m->data[i*m->n_cols+i];
	SLAP_SUCCESS();
	return d;
}

mat* mat_new_diag(unsigned int n, TYPE data[])
{
	// create a square diagonal matrix
	unsigned int i;
	mat *m;
	if(!data){ SLAP_FAIL(SLAP_ERR_NULL, "mat_new_diag", "input array is NULL"); return NULL; }
	m = mat_new(n,n); // square matrix
	if(!m) return NULL;
	for(i=0; i<n; i++) m->data[i * m->n_cols + i] = data[i];
	SLAP_SUCCESS();
	return m;
}



int mat_setcol(mat *m, unsigned int col, const mat *v)
{
	// set the 'col' column of matrix m with vector v
	unsigned int r;
	
    if(!m || !v){ SLAP_SET_ERR(SLAP_ERR_NULL); return 0; } // errore: null input
	if(col >= m->n_cols){ SLAP_SET_ERR(SLAP_ERR_INDEX); return 0; } // errore: indice errato
	if((v->n_rows * v->n_cols) != m->n_rows){ SLAP_SET_ERR(SLAP_ERR_DIM); return 0; } // errore: dimensioni errate
	for(r=0; r<m->n_rows; r++) m->data[r * m->n_cols + col] = v->data[r]; // for perche' le matrici sono row-major
	SLAP_SET_ERR(SLAP_OK);
	return 1;
}

int mat_setrow(mat *m, unsigned int row, const mat *v)
{
	// set the 'row' row of matrix m with vector v
	if(!m || !v){ SLAP_SET_ERR(SLAP_ERR_NULL); return 0; }
	if(row >= m->n_rows){ SLAP_SET_ERR(SLAP_ERR_INDEX); return 0; }
	if((v->n_rows * v->n_cols) != m->n_cols){ SLAP_SET_ERR(SLAP_ERR_DIM); return 0; }
	
	memcpy(&m->data[row * m->n_cols], v->data, m->n_cols * sizeof(TYPE));
	SLAP_SET_ERR(SLAP_OK);
	return 1;
}

int mat_swaprows(mat *m, unsigned int r1, unsigned int r2)
{
	// scambia la riga r1 con la riga r2 nella matrice m
	unsigned int c;
	TYPE *row1;
	TYPE *row2;
	
	if(!m){ SLAP_SET_ERR(SLAP_ERR_NULL); return 0; }
	if(r1 >= m->n_rows || r2 >= m->n_rows){ SLAP_SET_ERR(SLAP_ERR_INDEX); return 0; }
	if(r1 == r2){ SLAP_SET_ERR(SLAP_OK); return 1; } // non scambia, risparmiando calcoli
	
	row1 = &m->data[r1 * m->n_cols];
	row2 = &m->data[r2 * m->n_cols];
	for(c=0; c<m->n_cols; c++) SLAP_SWAP(row1[c], row2[c]);
	SLAP_SET_ERR(SLAP_OK);
	return 1;
}

int mat_swapcols(mat *m, unsigned int c1, unsigned int c2)
{
	// scambia la colonna c1 con la colonna c2 della matrice m
	unsigned int r;
	
	if(!m){ SLAP_SET_ERR(SLAP_ERR_NULL); return 0; }
	if(c1 >= m->n_cols || c2 >= m->n_cols){ SLAP_SET_ERR(SLAP_ERR_INDEX); return 0; }
	if(c1 == c2){ SLAP_SET_ERR(SLAP_OK); return 1; }
	
	for(r=0; r<m->n_rows; r++) SLAP_SWAP(m->data[r * m->n_cols + c1], m->data[r * m->n_cols + c2]);
	SLAP_SET_ERR(SLAP_OK);
	return 1;
}




mat* mat_cathor(unsigned int N, mat **marr) // NON VERIFICATO!!!!!!
{
	// concatenate matrices horizontally (same number of rows, aumented number of columns)
	mat *m;
	unsigned int i, j, k, offset;
	unsigned int lrow, ncols;
	
	if (!marr) { SLAP_FAIL(SLAP_ERR_NULL, "mat_cathor", "matrix array is NULL"); return NULL; }
	if (N == 0) { SLAP_FAIL(SLAP_ERR_DIM, "mat_cathor", "N must be > 0"); return NULL; } // No matrices, nothing to return
	if (!marr[0]) { SLAP_FAIL(SLAP_ERR_NULL, "mat_cathor", "element 0 is NULL"); return NULL; }
	if (N == 1) return mat_copy(marr[0]); // no need for additional computations
    
	// We calculate the total number of columns to know how to allocate memory for the resulting matrix:
	lrow  = marr[0]->n_rows;
	ncols = marr[0]->n_cols;
	for(k=1; k<N; k++){
		if(NULL == marr[k]){ SLAP_FAIL(SLAP_ERR_NULL, "mat_cathor", "null matrix in array"); return NULL; }
		if(lrow != marr[k]->n_rows){ SLAP_FAIL(SLAP_ERR_DIM, "mat_cathor", "row count mismatch"); return NULL; }
		ncols += marr[k]->n_cols;
	}
	// allocate memory for the resulting matrix
	m = mat_new(lrow, ncols);
	if(!m) return NULL;
	for(i=0; i<m->n_rows; i++){
		k = 0;
		offset = 0;
		for(j=0; j<m->n_cols; j++){
			// If the column index of marr[k] overflows
			if(j-offset == marr[k]->n_cols){
				offset += marr[k]->n_cols;
				k++; // jump to the next matrix in the array
			}
		m->data[i*m->n_cols+j] = marr[k]->data[i*marr[k]->n_cols + j - offset];
		}
	}
	SLAP_SUCCESS();
	return m;
}


mat* mat_catver(unsigned int N, mat **marr)
{
	// concatenate vertically N matrices
	mat *res;
	unsigned int numrows = 0;
	unsigned int lcol, i, j, k, offset;
	
	if (!marr) { SLAP_FAIL(SLAP_ERR_NULL, "mat_catver", "matrix array is NULL"); return NULL; }
	if (N == 0) { SLAP_FAIL(SLAP_ERR_DIM, "mat_catver", "N must be > 0"); return NULL; }
	if (!marr[0]) { SLAP_FAIL(SLAP_ERR_NULL, "mat_catver", "element 0 is NULL"); return NULL; }
	if (N == 1) return mat_copy(marr[0]);
	
	lcol = marr[0]->n_cols;
	for(i=0; i<N; i++){
		if(marr[i] == 0){ SLAP_FAIL(SLAP_ERR_NULL, "mat_catver", "null matrix in array"); return NULL; }
		if(lcol != marr[i]->n_cols){ SLAP_FAIL(SLAP_ERR_DIM, "mat_catver", "column count mismatch"); return NULL; }
		numrows += marr[i]->n_rows;
	}
	res = mat_new(numrows, lcol);
	if (!res) return NULL;
	for(j=0; j<res->n_cols; j++){
		offset = 0;
		k = 0;
		for(i=0; i<res->n_rows; i++){
			if(i-offset == marr[k]->n_rows){
				offset += marr[k]->n_rows;
				k++;
			}
			res->data[i * res->n_cols + j] = marr[k]->data[(i-offset) * res->n_cols + j];
		}
	}
	SLAP_SUCCESS();
	return res;
}


mat *mat_hcat(const mat *m1, const mat *m2)
{
	// concatena le due matrici orizzontalmente
	/* mat_hcat(m1,m2) = [m1 m2] */
	mat *res;
	unsigned int r;
	if(!m1 || !m2){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
	if(m1->n_rows != m2->n_rows){ SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }
	res = mat_new(m1->n_rows, m1->n_cols + m2->n_cols); // rialloca la memoria per la nuova matrice
	if(!res) return NULL;
	for(r=0; r<res->n_rows; r++){
		memcpy(&res->data[r * res->n_cols], &m1->data[r * m1->n_cols], m1->n_cols * sizeof(TYPE));
		memcpy(&res->data[r * res->n_cols + m1->n_cols], &m2->data[r * m2->n_cols], m2->n_cols * sizeof(TYPE));
	}
	return res;
}

mat *mat_vcat(const mat *m1, const mat *m2)
{
	// concatena le due matrici verticalmente
	/* mat_vcat(m1,m2) = [m1]
	                     [m2] */
	mat *res;
	if(!m1 || !m2){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
	if(m1->n_cols != m2->n_cols){ SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }
    res = mat_new(m1->n_rows + m2->n_rows, m1->n_cols); // rialloca la memoria per la nuova matrice
	if(!res) return NULL;
	memcpy(res->data, m1->data, m1->n_rows*m1->n_cols * sizeof(TYPE));
	memcpy(&res->data[m1->n_rows*m1->n_cols], m2->data, m2->n_rows*m2->n_cols * sizeof(TYPE));
	return res;
}



#endif // SLAP_STRMOD
