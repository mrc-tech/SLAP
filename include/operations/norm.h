// matrix norm

TYPE mat_norm_col(const mat *m)
{
	// matrix norm: max column sum
	TYPE sum;
	TYPE max = (TYPE)0.0; // max sum
	unsigned int r, c;
	
	if(!m){ SLAP_FAIL(SLAP_ERR_NULL, "mat_norm_col", "input matrix is NULL"); return (TYPE)-1.0; }
	for(c=0; c<m->n_cols; c++){
		sum = (TYPE)0.0;
		for(r=0; r<m->n_rows; r++) sum += SLAP_FABS(m->data[r*m->n_cols+c]);
		if(sum > max) max = sum; // update max
	}
	SLAP_SUCCESS();
	return max;
}


TYPE mat_norm_row(const mat *m)
{
	// matrix norm: max row sum
	TYPE sum;
	TYPE max = (TYPE)0.0; // max sum
	unsigned int r, c;
	
	if(!m){ SLAP_FAIL(SLAP_ERR_NULL, "mat_norm_row", "input matrix is NULL"); return (TYPE)-1.0; }
	for(r=0; r<m->n_rows; r++){
		sum = (TYPE)0.0;
		for(c=0; c<m->n_cols; c++) sum += SLAP_FABS(m->data[r*m->n_cols+c]);
		if(sum > max) max = sum; // update max
	}
	SLAP_SUCCESS();
	return max;
}


TYPE mat_norm_Frobenius(const mat *m)
{
	// matrix norm: Frobenius
	/*
	Memory leak e formula incompleta in mat_norm_Frobenius: 
	tmp = mat_transpose(m); tmp = mat_mul(m, tmp); sovrascrive il primo puntatore senza liberarlo, 
	e manca la radice quadrata ($\Vert{}A\Vert{}_F = \sqrt{\sum A_{ij}^2}$). 
	Inoltre trasporre e moltiplicare costa $O(n^3)$ e due allocazioni, quando basta un ciclo 
	lineare $O(n^2)$ su m->data senza allocare nulla.
	*/
	unsigned int i, total;
	TYPE scale = (TYPE)0.0, sum = (TYPE)0.0, abs_val, ratio;
	if(!m){ SLAP_FAIL(SLAP_ERR_NULL, "mat_norm_Frobenius", "input matrix is NULL"); return (TYPE)-1.0; }
	total = m->n_rows * m->n_cols;
	for(i=0; i<total; i++){
		abs_val = SLAP_FABS(m->data[i]);
		if(abs_val > scale) scale = abs_val;
	}
	if(scale == (TYPE)0.0){ SLAP_SUCCESS(); return (TYPE)0.0; } // matrice nulla
	for(i=0; i<total; i++){
		ratio = m->data[i] / scale;
		sum += ratio * ratio;
	}
	SLAP_SUCCESS();
	return scale * SLAP_SQRT(sum);
}

