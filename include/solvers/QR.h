
mat *solve_qr(const mat *m, const mat *b)
{
	// sarebbe meglio "mat_solve_lup" come nome
	mat_qr *qr = mat_qr_solve(m);
	if(!qr) return NULL; // GESTIRE MEGLIO L'ERRORE?
	mat *x = mat_solve_qr(qr, b);
	mat_qr_free(qr); // libera memoria per non avere memory-leak
	return x;
}

