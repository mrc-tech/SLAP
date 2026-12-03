/*
	Gauss Elimination
	Gaussian and Gauss-Jordan elimination (ANSI C89)
*/
#ifndef SLAP_GAUSS
#define SLAP_GAUSS



int mat_row_smul_r(mat *m, unsigned int row, TYPE num)
{
	unsigned int i;
	if(row >= m->n_rows){
//		SLAP_FERROR(CANNOT_ROW_MULTIPLY, row, m->num_rows);
		return 0;
	}
	for(i=0; i<m->n_cols; i++) m->data[row*m->n_cols+i] *= num;
	return 1;
}

int mat_col_smul_r(mat *m, unsigned int col, TYPE num)
{
	unsigned int i;
	if(col >= m->n_cols){
//		SLAP_FERROR(CANNOT_COL_MULTIPLY, row, m->num_rows);
		return 0;
	}
	for(i=0; i<m->n_rows; i++) m->data[i*m->n_cols+col] *= num;
	return 1;
}


int mat_row_addrow_r(mat *m, unsigned int where, unsigned int row, TYPE multiplier)
{
	unsigned int i = 0;
	if(where >= m->n_rows || row >= m->n_rows){
//		SLAP_ERROR(CANNOT_ADD_TO_ROW, multiplier, row, where, m->num_rows);
		return 0;
	}
	for(i=0; i<m->n_cols; i++) m->data[where*m->n_cols+i] += multiplier * m->data[row*m->n_cols+i];
	return 1;
}


int mat_row_swap_r(mat *m, unsigned int row1, unsigned int row2)
{
	// swap two rows of matrix m
	unsigned int i;
	TYPE tmp;
	if(row1 >= m->n_rows || row2 >= m->n_rows){
//		SLAP_ERROR(CANNOT_SWAP_ROWS, row1, row2, m->num_rows);
		return 0;
	}
	for(i=0; i<m->n_cols; i++){
		tmp = m->data[row2*m->n_cols+i];
		m->data[row2*m->n_cols+i] = m->data[row1*m->n_cols+i];
		m->data[row1*m->n_cols+i] = tmp;
	}
	return 1;
}


// Finds the first non-zero element on the col column, under the row row.
// Used to determine the pivot
// If not pivot is found, returns -1
SLAP_INLINE int mat_pivot_id(const mat *m, unsigned int col, unsigned int row)
{
	unsigned int i;
	for(i=row; i<m->n_rows; i++) if(fabs(m->data[i*m->n_cols+col]) > SLAP_ALMOST_ZERO) return i;
	return -1;
}

// Find the max element from the column "col" under the row "row"
// This is needed to pivot in Gauss-Jordan elimination
// Return the maximum pivot for numerical stability. If pivot is not found, return -1
int mat_pivot_maxid(const mat *m, unsigned int col, unsigned int row)
{
	unsigned int i;
	int maxi;
	TYPE micol;
	TYPE max = fabs(m->data[row*m->n_cols+col]);
	maxi = row;
	for(i=row; i<m->n_rows; i++){
		micol = fabs(m->data[i*m->n_cols+col]);
		if(micol > max){
			max = micol;
			maxi = i;
		}
	}
	return(max < SLAP_ALMOST_ZERO) ? -1 : maxi;
}


// Retrieves the matrix in Row Echelon form using Gauss Elimination (Row Echelon Form (REF))
mat *mat_GaussJordan(const mat *m)
{
	mat *r;
	unsigned int i=0, j=0, k;
	int pivot;
	
	r = mat_copy(m);
	if(!r) return NULL;
	
	while(j < r->n_cols && i < r->n_rows){
		// Find the pivot - the first non-zero entry in the first column of the matrix
		pivot = mat_pivot_maxid(r, j, i);
		if(pivot<0){ // All elements on the column are zeros
			j++; // Move to the next column without doing anything
			continue;
		}
		/* ATTENZIONE!!! si fa un cast da int a unsigned int (possibile overflow?) */
		if(pivot != (int)i) mat_row_swap_r(r, i, pivot); // We interchange rows moving the pivot to the first row that doesn't have already a pivot in place
		mat_row_smul_r(r, i, 1.0/r->data[i*r->n_cols+j]); // Multiply each element in the pivot row by the inverse of the pivot
		for(k=i+1; k<r->n_rows; k++){
			if(SLAP_FABS(r->data[k*r->n_cols+j]) > SLAP_ALMOST_ZERO){
				mat_row_addrow_r(r, k, i, -(r->data[k*r->n_cols+j])); // We add multiplies of the pivot so every element on the column equals 0
			}
		}
		i++; j++;
	}
	return r;
}



// ----------------------------------------------------------------------------------------

mat *mat_ref(const mat *m)
{
	// eliminazione di Gauss -> Row Echelon Form
	mat *res;
	unsigned int lead_row, col, r, c, pivot_row;
	TYPE max_val, val, factor;
	
	res = mat_copy(m);
	if(!res) return NULL;
	
	lead_row = 0;
	for(col=0; col<res->n_cols && lead_row<res->n_rows; col++){
		/* Partial pivoting */
		pivot_row = lead_row;
		max_val = fabs(res->data[lead_row * res->n_cols + col]); // ATTENZIONE A FABS
		for(r=lead_row+1; r<res->n_rows; r++){
			val = fabs(res->data[r * res->n_cols + col]); // ATTENZIONE A FABS (non ritorna TYPE?)
			if(val > max_val){ max_val = val; pivot_row = r; } // prende il pivot nella riga in cui c'e' il valore massimo
		}
        if(max_val < SLAP_MIN_COEF) continue; // praticamente una riga nulla
		if(pivot_row != lead_row) mat_swaprows(res, lead_row, pivot_row);
        /* Eliminate entries below pivot */
		for(r=lead_row+1; r<res->n_rows; r++){
			factor = res->data[r * res->n_cols + col] / res->data[lead_row * res->n_cols + col];
			res->data[r * res->n_cols + col] = (TYPE)0.0;
			for(c=col+1; c<res->n_cols; c++){
				res->data[r * res->n_cols + c] -= factor * res->data[lead_row * res->n_cols + c];
			}
		}
		lead_row++;
	}
	
	SLAP_SET_ERR(SLAP_OK);
	return res;
}

mat *mat_rref(const mat *m)
{
	// vero Gauss-Jordan -> Reduced Row Echelon Form, 
	// con pivot normalizzati a 1 e zeri sia sopra che sotto
	// A CHE SERVE? dovrebbe tornare sempre una matrice identita'...
	mat *res;
	unsigned int lead_row, col, r, c, pivot_row;
	TYPE max_val, val, pivot_val, factor;
	
	res = mat_copy(m);
	if(!res) return NULL;
	
	lead_row = 0;
	for(col=0; col<res->n_cols && lead_row<res->n_rows; col++){
		pivot_row = lead_row;
		max_val = fabs(res->data[lead_row * res->n_cols + col]); // ATTENZIONE A FABS
		for(r=lead_row+1; r<res->n_rows; r++){
			val = fabs(res->data[r * res->n_cols + col]); // ATTENZIONE A FABS
			if(val > max_val){ max_val = val; pivot_row = r; }
		}
		if(max_val < SLAP_MIN_COEF) continue;
		if(pivot_row != lead_row) mat_swaprows(res, lead_row, pivot_row);
        /* Normalize pivot row */
		pivot_val = res->data[lead_row * res->n_cols + col];
		res->data[lead_row * res->n_cols + col] = (TYPE)1.0;
		for(c=col+1; c<res->n_cols; c++) res->data[lead_row * res->n_cols + c] /= pivot_val;
        /* Eliminate entries both above and below pivot */
		for(r=0; r<res->n_rows; r++){
			if(r == lead_row) continue;
			factor = res->data[r * res->n_cols + col];
			if(fabs(factor) < SLAP_ALMOST_ZERO) continue; // ATTENZIONE A FABS
			res->data[r * res->n_cols + col] = (TYPE)0.0;
			for(c=col+1; c<res->n_cols; c++){
				res->data[r * res->n_cols + c] -= factor * res->data[lead_row * res->n_cols + c];
			}
		}
		lead_row++;
	}
	
	SLAP_SET_ERR(SLAP_OK);
	return res;
}





#endif // SLAP_GAUSS
