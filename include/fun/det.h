
TYPE mat_det(const mat *m)
{
	mat_lup *lu;
	TYPE det;
	unsigned int i;
	
//	if (m->n_rows != m->n_cols) return 0.0; // Solo matrici quadrate LO CONTROLLA LUP_SOLVE
	
	lu = mat_lup_solve(m);
	if(!lu) return (TYPE)0.0; // Matrice singolare (non invertibile/degenere)
	
	det = (lu->num_permutations % 2 == 0) ? (TYPE)1.0 : (TYPE)-1.0; // Se il numero di permutazioni delle righe e' dispari, il segno si inverte
	for(i=0; i<lu->U->n_rows; i++)det *= lu->U->data[i * lu->U->n_cols + i];
	
	mat_lup_free(lu);
	SLAP_SET_ERR(SLAP_OK);
	return det;
}


