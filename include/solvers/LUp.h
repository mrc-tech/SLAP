

mat *solve_lu(const mat *m, const mat *b)
{
	// sarebbe meglio "mat_solve_lup" come nome
	mat_lup *lu = mat_decomp_lup(m);
	if(!lu) return NULL; // GESTIRE MEGLIO L'ERRORE?
	mat *x = mat_solve_lup(lu, b);
	mat_lup_free(lu); // libera memoria per non avere memory-leak
	return x;
}



