/*
	vector product
	multiply two vector (row or column vector) with dimension 3 (1x3 or 3x1)
*/
mat* vec_prod(const mat *u, const mat *v) // CHIAMARE LA FUNZIONE "cross" ?????????????!!!!!!!!!!!!!
{
	mat* w;
//	if((u->n_rows != v->n_rows) || (u->n_cols != v->n_cols)) return NULL; // ERROR!! must be same size
//	if((u->n_rows != 1) && (u->n_cols != 1)) return NULL; // u must be a vector (at least one dimension have to be 1)
//	if((v->n_rows != 1) && (v->n_cols != 1)) return NULL; // v must be a vector (at least one dimension have to be 1)
//	if((mat_size(u) != 3) || (mat_size(v) != 3)) return NULL; // not big enough
//	if(u->n_rows > u->n_cols) w = mat_new(3,1); // row vector
//	else w = mat_new(1,3); // column vector
	
	if(!u || !v) { SLAP_FAIL(SLAP_ERR_NULL, "vec_prod", "u or v is NULL"); return NULL; }
	if((u->n_rows != 1 && u->n_cols != 1) || (v->n_rows != 1 && v->n_cols != 1)){ SLAP_FAIL(SLAP_ERR_NOT_VECTOR, "vec_prod", "inputs must be vectors"); return NULL; }
	if(u->n_rows != v->n_rows || u->n_cols != v->n_cols || (u->n_rows * u->n_cols) != 3){ SLAP_FAIL(SLAP_ERR_DIM, "vec_prod", "vectors must have identical shape (3x1 or 1x3)"); return NULL; }

	w = (u->n_rows > u->n_cols) ? mat_new(3, 1) : mat_new(1, 3); // row vector : column vector
	if(!w) return NULL;
	
	w->data[0] = u->data[1]*v->data[2] - u->data[2]*v->data[1];
	w->data[1] = u->data[2]*v->data[0] - u->data[0]*v->data[2];
	w->data[2] = u->data[0]*v->data[1] - u->data[1]*v->data[0];
	
	SLAP_SUCCESS();
	return w;
}
