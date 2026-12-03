/*
	Compressed Sparse Row (CSR) matrix format and basic sparse solvers
*/
#ifndef SLAP_SPARSE
#define SLAP_SPARSE


typedef struct _matsp {
	unsigned int n_rows;
	unsigned int n_cols;
	unsigned int n_nz;      /* Numero di elementi non nulli memorizzati */
	unsigned int cap;       /* Capacita' allocata per val e col_ind */
	unsigned int *row_ptr;  /* Lunghezza: n_rows + 1 */
	unsigned int *col_ind;  /* Lunghezza: cap */
	TYPE *val;              /* Lunghezza: cap */
} matsp; // SParse MATrix


/*
 * Alloca una matrice sparsa vuota di dimensioni num_rows x num_cols
 * con capacita' iniziale 'initial_cap' elementi non nulli.
 */
matsp* matsp_new(unsigned int num_rows, unsigned int num_cols, unsigned int initial_cap)
{
	matsp *m;

	if(num_rows==0 || num_cols==0){ SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }
	if(initial_cap==0) initial_cap = 1;

	m = (matsp*)malloc(sizeof(matsp));
	if(!m){ SLAP_SET_ERR(SLAP_ERR_MEM); return NULL; }

	m->row_ptr = (unsigned int *)calloc(num_rows + 1, sizeof(unsigned int));
	m->col_ind = (unsigned int *)malloc(initial_cap * sizeof(unsigned int));
	m->val     = (TYPE *)malloc(initial_cap * sizeof(TYPE));

	if(!m->row_ptr || !m->col_ind || !m->val){
		free(m->row_ptr);
		free(m->col_ind);
		free(m->val);
		free(m);
		SLAP_SET_ERR(SLAP_ERR_MEM);
		return NULL;
	}

	m->n_rows = num_rows;
	m->n_cols = num_cols;
	m->n_nz   = 0;
	m->cap    = initial_cap;

	SLAP_SET_ERR(SLAP_OK);
	return m;
}


void matsp_free(matsp *m)
{
	if(m){
		free(m->row_ptr);
		free(m->col_ind);
		free(m->val);
		free(m);
	}
}


/*
 * Funzione ausiliaria: espande la capacita' degli array col_ind e val.
 */
static int matsp_grow_(matsp *m)
{
	unsigned int new_cap;
	unsigned int *new_col;
	TYPE *new_val;

	new_cap = m->cap * 2; // raddoppia la calacita'
	if(new_cap <= m->cap){ SLAP_SET_ERR(SLAP_ERR_OVERFLOW); return 0; } // errore: overflow di unsigned int

	new_col = (unsigned int *)realloc(m->col_ind, new_cap * sizeof(unsigned int));
	if(!new_col){ SLAP_SET_ERR(SLAP_ERR_MEM); return 0; } // errore: non riesce ad allocare in memoria
	m->col_ind = new_col;

	new_val = (TYPE *)realloc(m->val, new_cap * sizeof(TYPE));
	if(!new_val){ SLAP_SET_ERR(SLAP_ERR_MEM); return 0; } // errore: non riesce ad allocare la memoria
	m->val = new_val;
	m->cap = new_cap;
	return 1;
}


/*
 * Funzione ausiliaria: ricerca binaria di 'col' nella riga 'row'.
 * Se trovata, restituisce l'indice in val/col_ind; altrimenti restituisce
 * il punto di inserimento codificato come -(pos + 1).
 */
static long matsp_find_(const matsp *m, unsigned int row, unsigned int col)
{
	unsigned int left  = m->row_ptr[row];
	unsigned int right = m->row_ptr[row + 1];
	unsigned int mid;

	while(left < right){
		mid = left + (right - left) / 2;
		if (m->col_ind[mid] == col) {
			return (long)mid;
		} else if (m->col_ind[mid] < col) {
			left = mid + 1;
		} else {
			right = mid;
		}
	}
	return -((long)left + 1);
}


/*
 * GETTER: restituisce A(row, col) (0.0 se non memorizzato).
 */
TYPE matsp_get(const matsp *m, unsigned int row, unsigned int col)
{
	long pos;

	if(!m){ SLAP_SET_ERR(SLAP_ERR_NULL); return (TYPE)0.0; } // errore: vettore NULL in input
	if(row>=m->n_rows || col>=m->n_cols){ SLAP_SET_ERR(SLAP_ERR_INDEX); return (TYPE)0.0; } // errore: indici di input errati

	pos = matsp_find_(m, row, col);
	SLAP_SET_ERR(SLAP_OK); // nessun errore
	return (pos >= 0) ? m->val[pos] : (TYPE)0.0; // se non trova, torna 0.0
}


/*
 * SETTER: imposta A(row, col) = val.
 * Se |val| <= SLAP_ALMOST_ZERO e l'elemento esisteva, lo rimuove mantenendo
 * la matrice compatta. Mantiene col_ind ordinato per riga.
 */
int matsp_set(matsp *m, unsigned int row, unsigned int col, TYPE val)
{
	long pos;
	unsigned int idx, r, is_zero;

	if(!m){ SLAP_SET_ERR(SLAP_ERR_NULL); return 0; } // errore: NULL input
	if(row>=m->n_rows || col>=m->n_cols){ SLAP_SET_ERR(SLAP_ERR_INDEX); return 0; } // errore: invalid index

	is_zero = (SLAP_FABS(val) <= SLAP_ALMOST_ZERO);
	pos = matsp_find_(m, row, col);

	if(pos >= 0){
		/* Elemento gia' presente */
		idx = (unsigned int)pos;
		if(is_zero){
			/* Rimozione dell'elemento e compattamento */
			if(idx + 1 < m->n_nz){
				memmove(&m->col_ind[idx], &m->col_ind[idx + 1], (m->n_nz - idx - 1) * sizeof(unsigned int));
				memmove(&m->val[idx],     &m->val[idx + 1],     (m->n_nz - idx - 1) * sizeof(TYPE));
			}
			m->n_nz--; // decrementa il numero di elementi non-nulli
			for(r=row+1; r<=m->n_rows; r++) m->row_ptr[r]--;
		} else {
			m->val[idx] = val;
		}
		SLAP_SET_ERR(SLAP_OK); // tutto ok
		return 1;
	}

	/* Elemento non presente e valore nullo: nessuna operazione necessaria */
	if (is_zero) {
		SLAP_SET_ERR(SLAP_OK);
		return 1;
	}

	/* Inserimento di un nuovo elemento non nullo */
	if(m->n_nz == m->cap){
		if(!matsp_grow_(m)) return 0; // ingrandisce la capacita' (alloca piu' memoria per i dati aggiuntivi)
	}

	idx = (unsigned int)(-pos - 1);
	if(idx < m->n_nz){
		memmove(&m->col_ind[idx + 1], &m->col_ind[idx], (m->n_nz - idx) * sizeof(unsigned int));
		memmove(&m->val[idx + 1],     &m->val[idx],     (m->n_nz - idx) * sizeof(TYPE));
	}
	m->col_ind[idx] = col;
	m->val[idx]     = val;
	m->n_nz++;

	for(r=row+1; r<=m->n_rows; r++) m->row_ptr[r]++;

	SLAP_SET_ERR(SLAP_OK); // tutto ok
	return 1;
}


/*
 * Converte una matrice densa 'mat' in formato sparso CSR.
 */
matsp* matsp_from_mat(const mat *dense)
{
	matsp *s;
	unsigned int r, c, count = 0, idx = 0;
	TYPE v;

	if(!dense){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; } // errore: NULL input

	/* Primo passaggio: conta gli elementi non nulli per allocare esatto */
	for(r=0; r<dense->n_rows*dense->n_cols; r++){
		if (SLAP_FABS(dense->data[r]) > SLAP_ALMOST_ZERO) count++;
	}

	s = matsp_new(dense->n_rows, dense->n_cols, count);
	if(!s) return NULL;

	for(r=0; r<dense->n_rows; r++){
		s->row_ptr[r] = idx;
		for(c=0; c<dense->n_cols; c++){
			v = dense->data[r * dense->n_cols + c];
			if (SLAP_FABS(v) > SLAP_ALMOST_ZERO) {
				s->col_ind[idx] = c;
				s->val[idx]     = v;
				idx++;
			}
		}
	}
	s->row_ptr[dense->n_rows] = idx;
	s->n_nz = idx;

	SLAP_SET_ERR(SLAP_OK);
	return s;
}


/*
 * Converte una matrice sparsa CSR nella corrispondente matrice densa 'mat'.
 */
mat* matsp_to_mat(const matsp *s)
{
	mat *dense;
	unsigned int r, k;

	if(!s){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; } // errore: NULL input

	dense = mat_new(s->n_rows, s->n_cols);
	if(!dense) return NULL;

	for(r=0; r<s->n_rows; r++){
		for(k=s->row_ptr[r]; k<s->row_ptr[r+1]; k++){
			dense->data[r * s->n_cols + s->col_ind[k]] = s->val[k];
		}
	}

	SLAP_SET_ERR(SLAP_OK);
	return dense;
}


/*
 * Stampa solo le triplette (riga, colonna, valore) non nulle.
 * (formato COO)
 */
void matsp_print_COO(const matsp *s)
{
	// CHIAMARE QUESTA FUNZIONE matsp_print?????????? (ovviamente COO, che e; piu' leggibile)
	unsigned int r, k;

	if(!s){ printf("NULL\n"); return; }
	printf("Sparse %u x %u (nnz = %u):\n", s->n_rows, s->n_cols, s->n_nz);
	for(r=0; r<s->n_rows; r++){
		for(k=s->row_ptr[r]; k<s->row_ptr[r+1]; k++){
			printf("  (%u, %u) = " SLAP_FORMAT "\n", r, s->col_ind[k], s->val[k]);
		}
	}
}


/*
 * Prodotto matrice sparsa per vettore colonna: y = A * x (complessita' O(nnz)).
 */
mat* matsp_mul_vec(const matsp *A, const mat *x)
{
	mat *y;
	unsigned int r, k;
	TYPE sum;

	if(!A || !x){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; } // errore : NULL input
	if(x->n_rows!=A->n_cols || x->n_cols!=1){ SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; } // errore: dimensioni errate

	y = mat_new(A->n_rows, 1);
	if(!y) return NULL;

	for(r=0; r<A->n_rows; r++){
		sum = (TYPE)0.0;
		for(k=A->row_ptr[r]; k<A->row_ptr[r+1]; k++) sum += A->val[k] * x->data[A->col_ind[k]];
		y->data[r] = sum;
	}

	SLAP_SET_ERR(SLAP_OK);
	return y;
}


/*
 * RISOLUTORE 1: Gradiente Coniugato Sparso (per matrici SPD).
 * Analogo a mat_conjgrad, ma con costo O(nnz) per iterazione anziche' O(n^2).
 */
mat* matsp_conjgrad(const matsp *A, const mat *b, TYPE tol, unsigned int max_iter)
{
	unsigned int n, i, k, r, idx;
	TYPE alpha, beta, r_dot_r, r_dot_r_new, p_Ap_dot, sum, norm_b;
	TYPE *rv, *p, *Ap;
	mat *x;
	short converged = 0;

	if(!A || !b){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; } // errore: NULL input
	if(A->n_rows != A->n_cols || b->n_rows != A->n_rows || b->n_cols != 1){
		SLAP_SET_ERR(SLAP_ERR_DIM); // errore: dimensioni errate
		return NULL;
	}

	n = A->n_rows;
	if(tol <= (TYPE)0.0) tol = SLAP_MIN_COEF;
	if(max_iter == 0) max_iter = n * 2;

	x  = mat_new(n, 1);
	rv = (TYPE *)malloc(n * sizeof(TYPE));
	p  = (TYPE *)malloc(n * sizeof(TYPE));
	Ap = (TYPE *)malloc(n * sizeof(TYPE));
	if(!x || !rv || !p || !Ap){
		mat_free(x);
		free(rv);
		free(p);
		free(Ap);
		SLAP_SET_ERR(SLAP_ERR_MEM); // errore: memoria, non e' riuscito ad allocare correttamente
		return NULL;
	}

	memcpy(rv, b->data, n * sizeof(TYPE));
	memcpy(p,  b->data, n * sizeof(TYPE));

	r_dot_r = (TYPE)0.0; // prodotto scalare di rv per se stesso
	for(i=0; i<n; i++) r_dot_r += rv[i] * rv[i];
	norm_b = SLAP_SQRT(r_dot_r); // potevo calcolarla con mat_l2norm
	if(norm_b == (TYPE)0.0){
		free(rv);
		free(p);
		free(Ap);
		SLAP_SET_ERR(SLAP_OK); // ha gia' trovato la soluzione
		return x;
	}

	for(k=0; k<max_iter; k++){ // ciclo di convergenza, fino al massimo delle iterazioni
		if(SLAP_SQRT(r_dot_r) / norm_b < tol) { converged = 1; break; } // convergenza

		/* Prodotto sparso Ap = A * p in O(nnz) */
		for(r=0; r<n; r++){
			sum = (TYPE)0.0;
			for(idx=A->row_ptr[r]; idx<A->row_ptr[r + 1]; idx++){
				sum += A->val[idx] * p[A->col_ind[idx]];
			}
			Ap[r] = sum;
		}

		p_Ap_dot = (TYPE)0.0;
		for(i=0; i<n; i++) p_Ap_dot += p[i] * Ap[i];

		if(p_Ap_dot <= SLAP_ALMOST_ZERO){
			mat_free(x); free(rv); free(p); free(Ap);
			SLAP_SET_ERR(SLAP_ERR_NOT_SPD);
			return NULL;
		}

		alpha = r_dot_r / p_Ap_dot;

		r_dot_r_new = (TYPE)0.0;
		for(i=0; i<n; i++){
			x->data[i]  += alpha * p[i];
			rv[i]       -= alpha * Ap[i];
			r_dot_r_new += rv[i] * rv[i];
		}

		if(SLAP_SQRT(r_dot_r_new) / norm_b < tol){ converged = 1; break; } // test convergenza

		beta = r_dot_r_new / r_dot_r; // rapporto tra norma nuova e vecchia
		for(i=0; i<n; i++) p[i] = rv[i] + beta * p[i];
		r_dot_r = r_dot_r_new; // aggiorna la norma (norma al quadrato)
	}

	free(rv);
	free(p);
	free(Ap);
	if(!converged) SLAP_SET_ERR(SLAP_ERR_CONVERGENCE);
	else SLAP_SET_ERR(SLAP_OK);
	return x;
}


/*
 * RISOLUTORE 2: Gauss-Seidel Sparso (per matrici generiche a dominanza diagonale).
 * Non richiede simmetria; zero vettori ausiliari oltre al risultato x.
 */
mat* matsp_gauss_seidel(const matsp *A, const mat *b, TYPE tol, unsigned int max_iter)
{
	unsigned int n, iter, r, idx, col;
	TYPE sum, diag, x_old, diff, max_diff, max_x;
	mat *x;

	if(!A || !b){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; } // errore: NULL input
	if(A->n_rows != A->n_cols || b->n_rows != A->n_rows || b->n_cols != 1){
		SLAP_SET_ERR(SLAP_ERR_DIM); // errore: dimensioni errate
		return NULL;
	}

	n = A->n_rows;
	if(tol <= (TYPE)0.0) tol = SLAP_MIN_COEF;
	if(max_iter == 0) max_iter = 1000;

	x = mat_new(n, 1);
	if(!x) return NULL;

	for(iter=0; iter<max_iter; iter++){ // ciclo
		max_diff = (TYPE)0.0;
		max_x    = (TYPE)0.0;

		for(r=0; r<n; r++){
			sum  = b->data[r];
			diag = (TYPE)0.0;

			for(idx=A->row_ptr[r]; idx<A->row_ptr[r+1]; idx++){
				col = A->col_ind[idx];
				if(col == r) diag = A->val[idx];
				else sum -= A->val[idx] * x->data[col];
			}

			if(SLAP_FABS(diag) < SLAP_ALMOST_ZERO){
				mat_free(x);
				SLAP_SET_ERR(SLAP_ERR_SINGULAR);
				return NULL;
			}

			x_old      = x->data[r];
			x->data[r] = sum / diag;

			diff = SLAP_FABS(x->data[r] - x_old);
			if(diff > max_diff) max_diff = diff;
			if(SLAP_FABS(x->data[r]) > max_x) max_x = SLAP_FABS(x->data[r]);
		}

		if(max_diff <= tol * ((TYPE)1.0 + max_x)){
			SLAP_SET_ERR(SLAP_OK);
			return x;
		}
	}

	mat_free(x);
	SLAP_SET_ERR(SLAP_ERR_CONVERGENCE);
	return NULL;
}


#endif /* SLAP_SPARSE */
