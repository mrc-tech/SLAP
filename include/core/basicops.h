/*
	Simple Linear Algebra Package (SLAP)
	basic operations
	
	TODO:
		- extract row/column
*/
#ifndef SLAP_BASICOPS
#define SLAP_BASICOPS




void mat_print(const mat* matrix)
{
	// FARE IN MODO CHE STAMPA COME UNA TABELLA PREORDINATA DAL NUMERO DELLE CIFRE (tutto compatto)
	unsigned int r, c;
	if(matrix == NULL){
		printf("NULL\n");
		return;
	}
	for(r=0; r<matrix->n_rows; r++){
		for(c=0; c<matrix->n_cols; c++){
//			printf(SLAP_FORMAT "\t", matrix->data[r * matrix->n_cols + c]); // LEGGERMENTE PIU'VELOCE???
			printf(SLAP_FORMAT "\t", mat_get(matrix, r,c));
		}
		printf("\n");
	}
}


short mat_equal(const mat* m1, const mat* m2, TYPE tolerance)
{
	// return 1 if m1 = m2, else returns 0
	unsigned int i;
	if(m1==NULL || m2==NULL) return 0; // basta che uno e' nullo per dire che sono diversi
	if((m1->n_rows != m2->n_rows) || (m1->n_cols != m2->n_cols)) return 0; // check dimensions
	for(i=0; i<m1->n_rows*m1->n_cols; i++){
		if(SLAP_FABS(m1->data[i] - m2->data[i]) > tolerance) return 0; // ATTENZIONE!!! fabs mi sa che ritorna sempre double. per i long forse c'e' fabl (come fabf per float?)
	}
	return 1;
}


mat* mat_copy(const mat *m)
{
	// Dynamically allocates a new Matrix
	// Initialise the matrix by copying another one
	mat *res;
	
	if(!m){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; } // errore: dati di ingresso non validi
	res = mat_new(m->n_rows, m->n_cols); // se la matrice m e' corretta allora alloca res
	if(!res){ return NULL; } // SENZA CODICE DI ERRORE???
	
//	for(i=0; i<res->n_rows*res->n_cols; i++) res->data[i] = m->data[i];
	memcpy(res->data, m->data, m->n_rows*m->n_cols * sizeof(TYPE)); // forse piu' veloce del for
	SLAP_SET_ERR(SLAP_OK);
	return res;
}


mat* mat_transpose(const mat* matrix)
{
	// QUALCOSA NON MI CONVINCE CON LA GESTIONE DELLA MEMORIA!!!!
	mat *m; // return matrix
	unsigned int r, c;
	
	if(!matrix){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; } // errore: matrice di input non valida
	m = mat_new(matrix->n_cols, matrix->n_rows);
	if(!m){ return NULL; } // SENZA CODICE DI ERRORE???
	
	for(r=0; r<m->n_rows; r++){
		for(c=0; c<m->n_cols; c++){
			m->data[r * m->n_cols + c] = matrix->data[c * m->n_rows + r];
		}
	}
	SLAP_SET_ERR(SLAP_OK);
	return m;
}

int mat_transpose_r(mat* m)
{
	// change the matrix by reference ("_r")
	// without swap dimensions this is a conversion between row-major and column-major
	TYPE *tmp;
	unsigned int r, c, old_rows;
	
	if(!m){ SLAP_SET_ERR(SLAP_ERR_NULL); return 0; } // errore: matrice input non inizializzata
	
	/* Fast path for vectors: data is already contiguous */
	if(m->n_rows==1 || m->n_cols==1){
		old_rows = m->n_rows; m->n_rows = m->n_cols; m->n_cols = old_rows; // swap dimensions
		SLAP_SUCCESS();
		return 1;
	}
	
	tmp = (TYPE*) malloc(m->n_rows*m->n_cols * sizeof(TYPE)); // allocate temporary array
	if(!tmp){ SLAP_SET_ERR(SLAP_ERR_MEM); return 0; } // errore: non riesce ad allocare il vettore temporaneo
	
	for(r=0; r<m->n_rows; r++){
		for(c=0; c<m->n_cols; c++){
			tmp[c * m->n_rows + r] = m->data[r * m->n_cols + c];
		}
	}
	free(m->data); // free the previous matrix
	m->data = tmp; // set the new matrix data
	old_rows = m->n_rows; m->n_rows = m->n_cols; m->n_cols = old_rows; // swap dimensions
	SLAP_SUCCESS(); // nessun errore
	return 1;
	/* !!!!
	la documentazione nel README dice che non alloca memoria quando in realta' alloca un array temporaneo!
	Ma che prende il posto del m->data, quindi non alloca nuova memoria...
	*/
}



int mat_scale_r(mat *m, TYPE num)
{
	// multiply matrix by a scalar (by reference)
	unsigned int i;
	if(!m){ SLAP_SET_ERR(SLAP_ERR_NULL); return 0; } // errore: matrice input non inizializzata
	for(i=0; i<m->n_rows*m->n_cols; i++) m->data[i] *= num;
	SLAP_SET_ERR(SLAP_OK); // nessun errore
	// CONTROLLO DELLA MEMORIA E RITORNARE VALORI DI CONTROLLO
	return 1;
}

mat* mat_scale(const mat *m, TYPE num)
{
	// multiply matrix by a scalar
	mat* res = mat_copy(m);
	if(!res) return NULL;
	mat_scale_r(res, num);
	return res;
}


int mat_add_r(mat *m1, mat *m2)
{
	// reference version (return value in matrix m1)
	unsigned int i;
	if(!m1 || !m2){ SLAP_SET_ERR(SLAP_ERR_NULL); return 0; } // errore: matrici input non inizializzate
	if((m1->n_rows != m2->n_rows) || (m1->n_cols != m2->n_cols)){
//		SLAP_ERROR(CANNOT_ADD);
		SLAP_SET_ERR(SLAP_ERR_DIM); // errore: dimensioni errate
		return 0;
	}
	for(i=0; i<m1->n_rows*m1->n_cols; i++) m1->data[i] += m2->data[i];
	SLAP_SET_ERR(SLAP_OK); // nessun errore
	return 1;
}

mat* mat_add(mat *m1, mat *m2) // forse dovrei usare const mat* ...
{
	mat *m = mat_copy(m1);
	if(!m) return NULL; // controlla che l'input non sia nullo
	if(!mat_add_r(m, m2)) { mat_free(m); return NULL; } // controlla se fallisce mat_add_r
	return m;
}

int mat_sub_r(mat *m1, mat *m2)
{
	// reference version (return value in matrix m1)
	unsigned int i;
	if(!m1 || !m2){ SLAP_SET_ERR(SLAP_ERR_NULL); return 0; } // errore: matrici input non inizializzate
	if((m1->n_rows != m2->n_rows) || (m1->n_cols != m2->n_cols)){
//		SLAP_ERROR(CANNOT_SUBTRACT);
		SLAP_SET_ERR(SLAP_ERR_DIM); // errore: dimensione errata
		return 0;
	}
	for(i=0; i<m1->n_rows*m1->n_cols; i++) m1->data[i] -= m2->data[i];
	SLAP_SET_ERR(SLAP_OK); // nessun errore
	return 1;
}

mat* mat_sub(mat *m1, mat *m2) // forse dovrei usare const mat* ...
{
	mat *m = mat_copy(m1);
	if(!m) return NULL; // controlla che l'input non sia nullo
	if(!mat_sub_r(m, m2)) { mat_free(m); return NULL; } // controlla se fallisce mat_sub_r
	return m;
}


TYPE mat_dot(const mat *v1, const mat *v2)
{
	// Prodotto scalare tra due vettori (senza allocazioni)
	// i vettori possono essere sia due vettori riga che due vettori colonna
	// se sono delle matrici, sono convertite in vettori equivalenti 
	// formati dalla concatenzazione di tutte le righe.
	TYPE sum = (TYPE)0.0;
	unsigned int i;
	if(!v1 || !v2){ SLAP_SET_ERR(SLAP_ERR_NULL); return (TYPE)0.0; } // errore: input non allocato
	if(v1->n_rows * v1->n_cols != v2->n_rows * v2->n_cols){
		SLAP_SET_ERR(SLAP_ERR_DIM); // errore: dimensione errata
		return (TYPE)0.0;
	}
	
	for(i=0; i < v1->n_rows * v1->n_cols; i++) sum += v1->data[i] * v2->data[i];
	SLAP_SET_ERR(SLAP_OK); // nessun errore
	return sum;
}


mat* mat_mul(const mat* m1, const mat* m2)
{
	// multiply two matrices
	mat *m;
	unsigned int r, c, i;
	TYPE m1_val; // valore temporaneo per ridurre il numero di moltiplicazioni
	if(!m1 || !m2){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; } // errore: NULL input
	if(!(m1->n_cols == m2->n_rows)){ // Controllo compatibilita' dimensioni
//		SLAP_ERROR(CANNOT_MULTIPLY);
		SLAP_SET_ERR(SLAP_ERR_DIM); // errore: dimensione matrici errata
		return NULL;
	}
	m = mat_new(m1->n_rows, m2->n_cols); // also set all values to zero
	if(!m) return NULL; // Controllo sicurezza allocazione
	for(r=0; r<m1->n_rows; r++){ // Cicli ottimizzati per Cache (Row-Major): R -> I -> C
		for(i=0; i<m1->n_cols; i++){
			m1_val = m1->data[r*m1->n_cols+i]; // Questo valore rimane costante per tutto l'ultimo ciclo
			if (fabs(m1_val) < SLAP_ALMOST_ZERO) continue; // Ottimizzazione: se m1_val e' "zero", possiamo saltare l'intera riga. Questo accelera incredibilmente il calcolo con matrici sparse o triangolari. ATTENZIONE A FABS PER I DOUBLE!!!
			for(c=0; c<m2->n_cols; c++){ // prima questo era messo tra "r" e "i"
				m->data[r*m->n_cols+c] += m1_val * m2->data[i*m2->n_cols+c];
			}
		}
	}
	SLAP_SET_ERR(SLAP_OK); // nessun errore
	return m;
}


TYPE mat_trace(const mat *m)
{
	// trace of the matrix m
	TYPE tr = (TYPE)0.0;
	unsigned int i;
	if(!m) { SLAP_SET_ERR(SLAP_ERR_NULL); return (TYPE)0.0; }
	for(i=0; i<MIN(m->n_rows,m->n_cols); i++) tr += m->data[i * m->n_cols + i];
	SLAP_SET_ERR(SLAP_OK);
	return tr;
}


TYPE mat_l2norm(const mat* m)
{
	// L-2 norm (Euclidean)
	unsigned int i, len;
	TYPE sum = 0.0;
	TYPE scale = (TYPE)0.0; // elemento piu' grande in assoluto
	TYPE abs_val, ratio;
	if(!m){SLAP_FAIL(SLAP_ERR_NULL, "mat_l2norm", "input vector is NULL"); return (TYPE)-1.0; } // QUA TORNA -1!!! (perche' la norma e' sempre positiva?)
	if(m->n_cols != 1 && m->n_rows != 1){ SLAP_FAIL(SLAP_ERR_NOT_VECTOR, "mat_l2norm", "expected row or column vector"); return (TYPE)-1.0; } // errore: only vectors
//	for(i=0; i<MAX(m->n_rows,m->n_cols); i++) sum += m->data[i] * m->data[i];
	/* accumulando direttamente sum += x[i] * x[i], un vettore con componenti intorno a 1e200 in double 
	manda sum a INF anche se la norma e' finita. Scalando per il massimo elemento assoluto (scale), 
	norm = scale * sqrt(sum((x[i]/scale)^2)), 
	il calcolo diventa immune sia a overflow che a underflow. */
	len = m->n_rows * m->n_cols;
	for(i=0; i<len; i++){
		abs_val = SLAP_FABS(m->data[i]);
		if(abs_val > scale) scale = abs_val;
	}
	if(scale==(TYPE)0.0){ SLAP_SUCCESS(); return (TYPE)0.0; } // vettore nullo
	for(i=0; i<len; i++){ ratio = m->data[i]/scale; sum += ratio*ratio; } // valido per vettori riga e colonna
	SLAP_SUCCESS();
	return scale * sqrt(sum); // ATTENZIONE!!! sqrt mi sa che torna SEMPRE double, non TYPE...
}


mat* mat_eye(unsigned int size)
{
	// identity square matrix
	unsigned int i;
	mat *m = mat_new(size, size);
	if(!m) return NULL;
	for(i=0; i<m->n_rows; i++) m->data[i*m->n_cols+i] = 1.0;
	return m;
}




#endif // SLAP_BASICOPS
