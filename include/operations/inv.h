

mat *mat_inv(const mat *m)
{
	// inverse of matrix m
	// evaluated with LUp decomposition
	mat_lup *lu;
	mat *inv; // inverse (result)
	TYPE *y, *x;
	unsigned int n, col, i, j;
	TYPE sum;
	
	lu = mat_decomp_lup(m);
	if (!lu) return NULL;
	
	n = m->n_rows;
	inv = mat_new(n, n);
	y = (TYPE *)malloc(n * sizeof(TYPE));
	x = (TYPE *)malloc(n * sizeof(TYPE));
	if(!inv || !y || !x){
		mat_free(inv);
		free(y); free(x);
		mat_lup_free(lu);
		SLAP_SET_ERR(SLAP_ERR_MEM);
		return NULL;
	}
	
	/* Solve A * x_col = e_col reusing y and x buffers (no inner mallocs) */
	for(col=0; col<n; col++){
		/* Forward substitution: L * y = P * e_col (which is column 'col' of P) */
		for(i=0; i<n; i++){
			sum = lu->P->data[i * n + col];
			for (j = 0; j < i; j++) sum -= lu->L->data[i * n + j] * y[j];
			y[i] = sum;
		}
		/* Backward substitution: U * x = y */
		for(i=n; i-->0; ){
			sum = y[i];
			for(j=i+1; j<n; j++) sum -= lu->U->data[i*n+j] * x[j];
			x[i] = sum / lu->U->data[i * n + i];
		}
		/* Store column 'col' into inv */
		for(i=0; i<n; i++) inv->data[i * n + col] = x[i];
	}
	
	free(y);
	free(x);
	mat_lup_free(lu);
	SLAP_SET_ERR(SLAP_OK);
	return inv;
}


/*
mat* mat_inv(const mat *m)
{
	// inverse of matrix m
	// evaluated with LUp decomposition
	mat_lup *lu;
	mat *inv, *e, *col_inv;
	unsigned int i, j;
	TYPE sum;
	
	lu = mat_decomp_lup(m);
//	if(m->n_rows != m->n_cols) return NULL; GIA' CONTROLLATO DA LUP_SOLVE
	if(!lu) return NULL; // Matrice singolare
	
	inv = mat_new(m->n_rows, m->n_cols);
	e = mat_new(m->n_rows, 1);
	
	for(i=0; i<m->n_cols; i++){
		// Genera il vettore colonna base e_i
		for(j=0; j<m->n_rows; j++){
			e->data[j] = (i == j) ? 1.0 : 0.0;
		}
		
		// Risolve il sistema per trovare la colonna i-esima dell'inversa
		col_inv = solve_lu(lu, e);
		
		if(col_inv){
			// Copia la soluzione nel posto giusto all'interno di inv
			for(j=0; j<m->n_rows; j++){
				inv->data[j * inv->n_cols + i] = col_inv->data[j];
			}
			mat_free(col_inv);
		}
	}
	
	mat_free(e);
	mat_lup_free(lu);
	return inv;
}
*/
