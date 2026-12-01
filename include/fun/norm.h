// matrix norm

TYPE mat_norm_col(const mat *m)
{
	// matrix norm: max column sum
	TYPE sum;
	TYPE max = 0; // max sum
	unsigned int r, c;
	
	for(c=0; c<m->n_cols; c++){
		sum = 0;
		for(r=0; r<m->n_rows; r++){
			sum += fabs(m->data[r*m->n_cols+c]);
		}
		if(sum > max) max = sum; // update max
	}
	
	return max;
}


TYPE mat_norm_row(const mat *m)
{
	// matrix norm: max row sum
	TYPE sum;
	TYPE max = 0; // max sum
	unsigned int r, c;
	
	for(r=0; r<m->n_rows; r++){
		sum = 0;
		for(c=0; c<m->n_cols; c++){
			sum += fabs(m->data[r*m->n_cols+c]);
		}
		if(sum > max) max = sum; // update max
	}
	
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
	TYPE res;
	mat *tmp = mat_transpose(m);
	tmp = mat_mul(m,tmp);
	res = mat_trace(tmp);
	mat_free(tmp);
	return res;
}

