/*
	matrix structure modification
*/
#ifndef SLAP_STRMOD
#define SLAP_STRMOD


mat* mat_remcol(const mat *m, unsigned int column)
{
	// remove the i-th column (start counting from zero)
	mat *ret;
	unsigned int i, j, k;
	if(column >= m->n_cols){
//    	SLAP_FERROR(CANNOT_REMOVE_COLUMN, column, m->num_cols);
		return NULL;
	}
	ret = mat_new(m->n_rows, m->n_cols-1);
	for(i=0; i<m->n_rows; i++){
		for(j=0,k=0; j<m->n_cols; j++){
			if(column != j) ret->data[i*ret->n_cols + k++] = m->data[i*m->n_cols + j];
		}
	}
	return ret;
	/*
	mat_remcol e mat_remrow su matrici con 1 sola colonna/riga chiamano 
	mat_new con dimensione 0, ricevono NULL e lo dereferenziano.
	*/
}

mat* mat_remrow(const mat *m, unsigned int row)
{
	// remove the i-th row (start counting from zero)
	mat *ret;
	unsigned int i, j, k;
	if(row >= m->n_rows){
//    	SLAP_FERROR(CANNOT_REMOVE_ROW, row, m->num_rows);
		return NULL;
	}
	ret = mat_new(m->n_rows-1, m->n_cols);
	for(i=0,k=0; i<m->n_rows; i++){
		if(row != i){
			for(j=0; j<m->n_cols; j++){
				ret->data[k*ret->n_cols + j] = m->data[i*ret->n_cols + j];
			}
			k++;
		}
	}
	return ret;
}



mat *mat_getcol(const mat *m, unsigned int col)
{
	// return matrix column
	unsigned int j;
	mat *res;
	if(col >= m->n_cols){
//		SLAP_FERROR(CANNOT_GET_COLUMN, col, m->num_cols);
		return NULL;
	}
	res = mat_new(m->n_rows, 1);
	for(j=0; j<res->n_rows; j++) res->data[j*res->n_cols] = m->data[j*m->n_cols+col];
	return res;
}

TYPE *mat_getcol_array(const mat *m, unsigned int col)
{
	// return column via array
	unsigned int i;
	TYPE *res;
	if(col >= m->n_cols) return NULL;
	res = (TYPE*)malloc(m->n_rows * sizeof(TYPE));
	for(i=0; i<m->n_rows; i++) res[i] = m->data[i*m->n_cols+col];
	return res;
}

mat *mat_getrow(const mat *m, unsigned int row)
{
	// return matrix row
	mat *res;
	if(row >= m->n_rows){
//		SLAP_FERROR(CANNOT_GET_ROW, row, m->num_rows);
		return NULL;
	}
	res = mat_new(1, m->n_cols);
	memcpy(&res->data[0], &m->data[row*m->n_cols], m->n_cols * sizeof(res->data[0]));
	return res;
}

TYPE *mat_getrow_array(const mat *m, unsigned int row)
{
	// return a row via array
	TYPE *res;
	if(row >= m->n_rows) return NULL;
	res = (TYPE*)malloc(m->n_cols * sizeof(TYPE));
	memcpy(res, &m->data[row*m->n_cols], m->n_cols * sizeof(TYPE));
	return res;
}


mat* mat_get_diag(const mat *m)
{
	// returns the diagonal of the matrix m as a column vector
	unsigned int N = MIN(m->n_rows,m->n_cols); // for non-square matrices
	mat *d = mat_new(N,1); // column vector
	unsigned int i;
	for(i=0; i<N; i++) d->data[i] = m->data[i*m->n_cols+i];
	return d;
}

mat* mat_new_diag(unsigned int n, TYPE data[])
{
	// create a square diagonal matrix
	unsigned int i;
	mat *m = mat_new(n,n); // square matrix
	for (i=0; i<n; i++) m->data[i * m->n_cols + i] = data[i];
	return m;
}





mat* mat_cathor(unsigned int N, mat **marr) // NON VERIFICATO!!!!!!
{
	// concatenate matrices horizontally (same number of rows, aumented number of columns)
	mat *m;
	unsigned int i, j, k, offset;
	unsigned int lrow, ncols;
	if (N == 0) return NULL; // No matrices, nothing to return
	if (N == 1) return mat_copy(marr[0]); // no need for additional computations
    
	// We calculate the total number of columns to know how to allocate memory for the resulting matrix:
	lrow  = marr[0]->n_rows;
	ncols = marr[0]->n_cols;
	for(k=1; k<N; k++){
		if (NULL == marr[k]){
//			SLAP_ERROR(INCONSITENT_ARRAY, k, mnum);
			return 0;
		}
		if (lrow != marr[k]->n_rows){
//			SLAP_ERROR(CANNOT_CONCATENATE_H, lrow, marr[k]->num_rows);
			return 0;
		}
		ncols += marr[k]->n_cols;
	}
	// allocate memory for the resulting matrix
	m = mat_new(lrow, ncols);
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
	return m;
}


mat* mat_catver(unsigned int N, mat **marr)
{
	// concatenate vertically N matrices
	mat *res;
	unsigned int numrows = 0;
	unsigned int lcol, i, j, k, offset;
	if(N == 0) return NULL;
	if(N == 1) return mat_copy(marr[0]);
	
	lcol = marr[0]->n_cols;
	for(i=0; i<N; i++){
		if(marr[i] == 0){
//			SLAP_FERROR(INCONSITENT_ARRAY, i, mnum);
			return NULL;
		}
		if(lcol != marr[i]->n_cols){
//			SLAP_FERROR(CANNOT_CONCATENATE_V,lcol,marr[i]->num_cols);
			return NULL;
		}
		numrows += marr[i]->n_rows;
	}
	res = mat_new(numrows, lcol);
	for(j=0; j<res->n_cols; j++){
		offset = 0;
		k = 0;
		for(i=0; i<res->n_rows; i++){
			if(i - offset == marr[k]->n_rows){
				offset += marr[k]->n_rows;
				k++;
			}
			res->data[i * res->n_cols + j] = marr[k]->data[(i-offset) * res->n_cols + j];
		}
	}
	return res;
}



#endif // SLAP_STRMOD
