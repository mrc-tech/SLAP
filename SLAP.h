/*
	Simple Linear Algebra Package (SLAP)
*/
#include <stdlib.h>
#include <string.h>	// for memory menagement functions
#include <stdio.h>	// for error messages
#include <math.h>


// INITIAL DEFs:
// --- BEGIN: defs.h ---
#ifndef SLAP_DEFS
#define SLAP_DEFS



#include <float.h> // <-- FONDAMENTALE per i limiti numerici

#ifndef TYPE // data type of the matrix
    #ifdef __MSDOS__ // MS-DOS system
        #pragma message You are compiling using Borland C++ version __BORLANDC__.
        #define SLAP_DOS
        #define TYPE long double
        #define SLAP_FORMAT "%Lf" // L maiuscola per i long double
        
        // In MS-DOS long double e' spesso 80-bit.
        // LDBL_EPSILON e' circa 1.08e-19. 
        // Moltiplichiamo per 10 o 100 per avere una tolleranza sicura per gli arrotondamenti.
        #define SLAP_MIN_COEF (LDBL_EPSILON * 100.0L) 
        /* Se fai operazioni su una matrice (es. Gauss-Jordan o decomposizione QR), gli errori in 
		virgola mobile si accumulano a ogni moltiplicazione e addizione. Se la tua matrice e', per 
		esempio, 10x10 o 50x50, il rumore di fondo crescera'. Usare Epsilon * 100 (che per un double 
		moderno equivale a dire "considera zero tutto cio' che e' piu' piccolo di ~2e-14") garantisce 
		che l'algoritmo non scambi del rumore di arrotondamento per un pivot valido, 
		evitando divisioni disastrose.*/
        #define SLAP_ALMOST_ZERO 1.0e-50 // FARE MEGLIO!!!!!!!!!!!
        
    #else // other non-DOS systems
        #define TYPE double
        #define SLAP_FORMAT "%lf" // l minuscola per i double
        
        // Nei sistemi moderni double e' 64-bit.
        // DBL_EPSILON e' circa 2.22e-16.
        #define SLAP_MIN_COEF (DBL_EPSILON * 100.0)
        #define SLAP_ALMOST_ZERO 1.0e-100 // FARE MEGLIO!!!!!!!!!!!
        
    #endif
#endif // TYPE

#ifndef SLAP_DEBUG
#define SLAP_DEBUG 0 // no debug
#endif



#define MEM_CHECK(ptr) \
	if (!(ptr)) { \
		fprintf(stderr, "%s:%d NULL POINTER: %s n", __FILE__, __LINE__, (#ptr)); \
		exit(-1); \
	}


#define SWAP(a,b) \
	TYPE _temp = a; \
	a = b; \
	b = _temp;


#define MAX(a,b) (((a) > (b)) ? (a) : (b))
#define MIN(a,b) (((a) < (b)) ? (a) : (b))
	



#endif // SLAP_DEFS
// --- END: defs.h ---

// CORE:
// --- BEGIN: datatype.h ---
/*
	Simple Linear Algebra Package (SLAP)
	data type definition
	basic type is defined through TYPE preprocessor definition
*/
#ifndef SLAP_DATATYPE
#define SLAP_DATATYPE

#include <stdarg.h> // for variable argument list ("va_list")




typedef struct _mat{
	unsigned int n_rows;
	unsigned int n_cols;
	TYPE *data; // row-major matrix data array
} mat;



// --------------------------------------------------------------------


//#define MAT(m, row,col) ( &m + row*m.n_cols + col ) // row-major accessing member NOT WORKING!!


mat* mat_new(unsigned int num_rows, unsigned int num_cols)
{
	// create a new double matrix
	mat * m; // return matrix
	int i;
	
	if(num_rows == 0) { /*SLAP_ERROR(INVALID_ROWS);*/ return NULL; }
	if(num_cols == 0) { /*SLAP_ERROR(INVALID_COLS);*/ return NULL; }
	
	m = calloc(1, sizeof(*m)); // allocate space for the struct
	MEM_CHECK(m);
	m->n_rows = num_rows;
	m->n_cols = num_cols;
	m->data = calloc(num_rows*num_cols, sizeof(*m->data));
	MEM_CHECK(m->data);
	for(i=0; i<num_rows*num_cols; i++) m->data[i] = 0; // set to zero
	if(SLAP_DEBUG) printf("mat_new\n"); // for memory allocation check
	
	return m;
}

void mat_free(mat* matrix)
{
	if(matrix){
		if(matrix->data) free(matrix->data); // delete the data
		free(matrix); // delete the data structure
		if(SLAP_DEBUG) printf("mat_free\n"); // for memory allocation check
	}
}


inline TYPE mat_get(const mat* M, unsigned int row, unsigned int col) { return M->data[row*M->n_cols + col]; } // row-major CONTROLLARE LA VALIDITA` DEGLI INDICI!!!!!
inline void mat_set(const mat* M, unsigned int row, unsigned int col, TYPE val) { M->data[row*M->n_cols + col] = val; } // row-major CONTROLLARE LA VALIDITA` DEGLI INDICI!!!!!

inline unsigned int mat_size(const mat* M) { return M->n_rows * M->n_cols; }


mat* mat_init(unsigned int num_rows, unsigned int num_cols, TYPE data[])
{
	int i;
	mat *m = mat_new(num_rows,num_cols);
	for (i=0; i<num_rows*num_cols; i++) m->data[i] = data[i];
	return m;
}

#ifdef SLAP_DOS
#include <stdarg.h>
mat* mat_init_DOS(unsigned int num_rows, unsigned int num_cols, ...) {
	va_list valist;
	int i;
	mat *m = mat_new(num_rows, num_cols);
	if(!m) return NULL; // Controllo di sicurezza aggiuntivo
	va_start(valist, num_cols); // L'ultimo parametro fisso e' num_cols
	for (i=0; i<num_rows*num_cols; i++) {
		// Usa esplicitamente TYPE per far coincidere le dimensioni sullo stack
		m->data[i] = (TYPE)va_arg(valist, TYPE); 
	}
	va_end(valist);
	return m;
}
//mat* mat_init_DOS(unsigned int num_rows, unsigned int num_cols, ...)
//{
//	// non funziona con i vecchi compilatori perche` il secondo parametro di va_start(,) deve essere l'ultimo parametro passato alla funzione
//	// RISOLVERER LEGGENDO HELP DI BORLAND TURBO C!!!!!!!
//	va_list valist;
//	int i = num_rows*num_cols;
//	mat *m = mat_new(num_rows,num_cols);
//	va_start(valist, i); // initialize valist for num number of arguments
//	for (i=0; i<num_rows*num_cols; i++) m->data[i] = va_arg(valist, double);
//	va_end(valist); // clean memory reserved for valist
//	return m;
//}
//void matd_init(matd *m, unsigned num, ...)
//{
//	va_list valist;
//	int i;
//	double tmp;
//	va_start(valist, num); // initialize valist for num number of arguments
//	for (i=0; i<m->n_rows*m->n_cols; i++){
//		tmp = va_arg(valist, double);
//		m->data[i] = tmp;
//		printf("%lf\n", tmp);
//	}
//	va_end(valist); // clean memory reserved for valist
//}
#endif




#endif // SLAP_DATATYPE
// --- END: datatype.h ---
// --- BEGIN: basicops.h ---
/*
	Simple Linear Algebra Package (SLAP)
	basic operations
	
	TODO:
		- sum
		- multiply
		- extract row/column
*/
#ifndef SLAP_BASICOPS
#define SLAP_BASICOPS




void mat_print(const mat* matrix)
{
	// FARE IN MODO CHE STAMPA COME UNA TABELLA PREORDINATA DAL NUMERO DELLE CIFRE (tutto compatto)
	int r,c;
	if(matrix == NULL){
		printf("NULL\n");
		return;
	}
	for(r=0; r<matrix->n_rows; r++){
		for(c=0; c<matrix->n_cols; c++){
			printf(SLAP_FORMAT "\t", mat_get(matrix, r,c));
		}
		printf("\n");
	}
}


short mat_equal(const mat* m1, const mat* m2, TYPE tolerance)
{
	// return 1 if m1 = m2, else returns 0
	int i;
	if(m1==NULL || m2==NULL) return 0; // basta che uno e' nullo per dire che sono diversi
	if((m1->n_rows != m2->n_rows) || (m1->n_cols != m2->n_cols)) return 0; // check dimensions
	for(i=0; i<m1->n_rows*m1->n_cols; i++){
		if(fabs(m1->data[i] - m2->data[i]) > tolerance) return 0;
	}
	return 1;
}


mat* mat_copy(const mat *m)
{
	// Dynamically allocates a new Matrix
	// Initialise the matrix by copying another one
	mat *res = mat_new(m->n_rows, m->n_cols);
	int i;
	for(i=0; i<res->n_rows*res->n_cols; i++) res->data[i] = m->data[i];
	return res;
}


mat* mat_transpose(const mat* matrix)
{
	// QUALCOSA NON MI CONVINCE CON LA GESTIONE DELLA MEMORIA!!!!
	mat *m = mat_new(matrix->n_cols, matrix->n_rows); // return matrix
	int r,c;
	for(r=0; r<m->n_rows; r++){
		for(c=0; c<m->n_cols; c++){
			m->data[r * m->n_cols + c] = matrix->data[c * m->n_rows + r];
		}
	}
	return m;
}

int mat_transpose_r(mat* m)
{
	// change the matrix by reference ("_r")
	// without swap dimensions this is a conversion between row-major and column-major
	int i, j;
	TYPE temp;
	TYPE *tmp = (TYPE*) malloc(m->n_rows*m->n_cols * sizeof(TYPE)); // allocate temporary array
	for(i=0; i<m->n_rows*m->n_cols; i++){
		j = m->n_cols * (i % m->n_rows) + (i / m->n_rows);
		tmp[i] = m->data[j];
	}
	free(m->data); // free the previous matrix
	m->data = tmp; // set the new matrix data
	temp = m->n_cols; m->n_cols = m->n_rows; m->n_rows = temp; // swap dimensions
	return 1;
}



int mat_scale_r(mat *m, TYPE num)
{
	// multiply matrix by a scalar (by reference)
	int i;
	for(i=0; i<m->n_rows*m->n_cols; i++) m->data[i] *= num;
	// CONTROLLO DELLA MEMORIA E RITORNARE VALORI DI CONTROLLO
	return 1;
}

mat* mat_scale(const mat *m, TYPE num)
{
	// multiply matrix by a scalar
	mat* res = mat_copy(m);
	mat_scale_r(res,num);
	return res;
}


int mat_add_r(mat *m1, mat *m2)
{
	// reference version (return value in matrix m1)
	int i;
	if((m1->n_rows != m2->n_rows) && (m1->n_cols != m2->n_cols)){
//		SLAP_ERROR(CANNOT_ADD);
		return 0;
	}
	for(i=0; i<m1->n_rows*m1->n_cols; i++) m1->data[i] += m2->data[i];
	return 1;
}

mat* mat_add(mat *m1, mat *m2) // forse dovrei usare const mat* ...
{
	mat *m = mat_copy(m1);
	if(!mat_add_r(m, m2)) { mat_free(m); return NULL; }
	return m;
}

int mat_sub_r(mat *m1, mat *m2)
{
	// reference version (return value in matrix m1)
	int i;
	if((m1->n_rows != m2->n_rows) && (m1->n_cols != m2->n_cols)){
//		SLAP_ERROR(CANNOT_SUBTRACT);
		return 0;
	}
	for(i=0; i<m1->n_rows*m1->n_cols; i++) m1->data[i] -= m2->data[i];
	return 1;
}

mat* mat_sub(mat *m1, mat *m2) // forse dovrei usare const mat* ...
{
	mat *m = mat_copy(m1);
	if(!mat_sub_r(m, m2)) { mat_free(m); return NULL; }
	return m;
}


TYPE mat_dot(const mat *v1, const mat *v2)
{
	// Prodotto scalare tra due vettori (senza allocazioni)
	// i vettori possono essere sia due vettori riga che due vettori colonna
	// se sono delle matrici, sono convertite in vettori equivalenti 
	// formati dalla concatenzazione di tutte le righe.
	TYPE sum = 0.0;
	int i;
	if(v1->n_rows * v1->n_cols != v2->n_rows * v2->n_cols) return 0.0;
	for(i=0; i < v1->n_rows * v1->n_cols; i++) sum += v1->data[i] * v2->data[i];
	return sum;
}


mat* mat_mul(const mat* m1, const mat* m2)
{
	// multiply two matrices
	mat *m;
	int r, c, i;
	TYPE m1_val; // valore temporaneo per ridurre il numero di moltiplicazioni
	if(!(m1->n_cols == m2->n_rows)){ // Controllo compatibilita' dimensioni
//		SLAP_ERROR(CANNOT_MULTIPLY);
		return NULL;
	}
	m = mat_new(m1->n_rows, m2->n_cols); // also set all values to zero
	if(!m) return NULL; // Controllo sicurezza allocazione
	for(r=0; r<m1->n_rows; r++){ // Cicli ottimizzati per Cache (Row-Major): R -> I -> C
		for(i=0; i<m1->n_cols; i++){
			m1_val = m1->data[r*m1->n_cols+i]; // Questo valore rimane costante per tutto l'ultimo ciclo
			if (fabs(m1_val) < SLAP_ALMOST_ZERO) continue; // Ottimizzazione: se m1_val e' "zero", possiamo saltare l'intera riga. Questo accelera incredibilmente il calcolo con matrici sparse o triangolari.
			for(c=0; c<m2->n_cols; c++){ // prima questo era messo tra "r" e "i"
				m->data[r*m->n_cols+c] += m1_val * m2->data[i*m2->n_cols+c];
			}
		}
	}
	return m;
}


TYPE mat_trace(const mat *m)
{
	// trace of the matrix m
	TYPE tr = 0;
	int i;
	for(i=0; i<MIN(m->n_rows,m->n_cols); i++) tr += m->data[i * m->n_cols + i];
	return tr;
}


double mat_l2norm(const mat* m)
{
	// L-2 norm (Euclidean)
	int i;
	TYPE sum = 0.0;
	if(m->n_cols != 1 && m->n_rows != 1) return -1; // only vectors
	for(i=0; i<MAX(m->n_rows,m->n_cols); i++) sum += m->data[i] * m->data[i];
	return sqrt(sum);
}


mat* mat_eye(unsigned int size)
{
	// identity square matrix
	int i;
	mat *m = mat_new(size, size);
	for(i=0; i<m->n_rows; i++) m->data[i*m->n_cols+i] = 1.0;
	return m;
}




#endif // SLAP_BASICOPS
// --- END: basicops.h ---
// --- BEGIN: strmod.h ---
/*
	matrix structure modification
*/
#ifndef SLAP_STRMOD
#define SLAP_STRMOD


mat* mat_remcol(const mat *m, unsigned int column)
{
	// remove the i-th column (start counting from zero)
	mat *ret;
	int i, j, k;
	if(column >= m->n_cols){
//    	SLAP_FERROR(CANNOT_REMOVE_COLUMN, column, m->num_cols);
		return NULL;
	}
	ret = mat_new(m->n_rows, m->n_cols-1);
	for(i=0; i<m->n_rows; i++){
		for(j=0,k=0; j<m->n_cols; j++){
			if(column != j) ret->data[i*ret->n_cols + k++] = m->data[i*m->n_cols + j];
		}
	}
	return ret;
}

mat* mat_remrow(const mat *m, unsigned int row)
{
	// remove the i-th row (start counting from zero)
	mat *ret;
	int i, j, k;
	if(row >= m->n_rows){
//    	SLAP_FERROR(CANNOT_REMOVE_ROW, row, m->num_rows);
		return NULL;
	}
	ret = mat_new(m->n_rows-1, m->n_cols);
	for(i=0,k=0; i<m->n_rows; i++){
		if(row != i){
			for(j=0; j<m->n_cols; j++){
				ret->data[k*ret->n_cols + j] = m->data[i*ret->n_cols + j];
			}
			k++;
		}
	}
	return ret;
}



mat *mat_getcol(const mat *m, unsigned int col)
{
	// return matrix column
	int j;
	mat *res;
	if(col >= m->n_cols){
//		SLAP_FERROR(CANNOT_GET_COLUMN, col, m->num_cols);
		return NULL;
	}
	res = mat_new(m->n_rows, 1);
	for(j=0; j<res->n_rows; j++) res->data[j*res->n_cols] = m->data[j*m->n_cols+col];
	return res;
}

double *mat_getcol_array(const mat *m, unsigned int col)
{
	// return column via array
	int i;
	TYPE *res;
	if(col >= m->n_cols) return NULL;
	res = (TYPE*)malloc(m->n_rows * sizeof(TYPE));
	for(i=0; i<m->n_rows; i++) res[i] = m->data[i*m->n_cols+col];
	return res;
}

mat *mat_getrow(const mat *m, unsigned int row)
{
	// return matrix row
	mat *res;
	if(row >= m->n_rows){
//		SLAP_FERROR(CANNOT_GET_ROW, row, m->num_rows);
		return NULL;
	}
	res = mat_new(1, m->n_cols);
	memcpy(&res->data[0], &m->data[row*m->n_cols], m->n_cols * sizeof(res->data[0]));
	return res;
}

double *mat_getrow_array(const mat *m, unsigned int row)
{
	// return a row via array
	TYPE *res;
	if(row >= m->n_rows) return NULL;
	res = (TYPE*)malloc(m->n_cols * sizeof(TYPE));
	memcpy(&res, &m->data[row*m->n_cols], m->n_cols * sizeof(TYPE));
	return res;
}


mat* mat_get_diag(const mat *m)
{
	// returns the diagonal of the matrix m as a column vector
	int N = MIN(m->n_rows,m->n_cols); // for non-square matrices
	mat *d = mat_new(N,1); // column vector
	int i;
	for(i=0; i<N; i++) d->data[i] = m->data[i*m->n_cols+i];
	return d;
}

mat* mat_new_diag(unsigned int n, TYPE data[])
{
	// create a square diagonal matrix
	int i;
	mat *m = mat_new(n,n); // square matrix
	for (i=0; i<n; i++) m->data[i * m->n_cols + i] = data[i];
	return m;
}





mat* mat_cathor(int N, mat **marr) // NON VERIFICATO!!!!!!
{
	// concatenate matrices horizontally (same number of rows, aumented number of columns)
	mat *m;
	int i, j, k, offset;
	unsigned int lrow, ncols;
	if (N == 0) return NULL; // No matrices, nothing to return
	if (N == 1) return mat_copy(marr[0]); // no need for additional computations
    
	// We calculate the total number of columns to know how to allocate memory for the resulting matrix:
	lrow  = marr[0]->n_rows;
	ncols = marr[0]->n_cols;
	for(k=1; k<N; k++){
		if (NULL == marr[k]){
//			SLAP_ERROR(INCONSITENT_ARRAY, k, mnum);
			return 0;
		}
		if (lrow != marr[k]->n_rows){
//			SLAP_ERROR(CANNOT_CONCATENATE_H, lrow, marr[k]->num_rows);
			return 0;
		}
		ncols += marr[k]->n_cols;
	}
	// allocate memory for the resulting matrix
	m = mat_new(lrow, ncols);
	for(i=0; i<m->n_rows; i++){
		k = 0;
		offset = 0;
		for(j=0; j<m->n_cols; j++){
			// If the column index of marr[k] overflows
			if(j-offset == marr[k]->n_cols){
				offset += marr[k]->n_cols;
				k++; // jump to the next matrix in the array
			}
		m->data[i*m->n_cols+j] = marr[k]->data[i*marr[k]->n_cols + j - offset];
		}
	}
	return m;
}


mat* mat_catver(unsigned int N, mat **marr)
{
	// concatenate vertically N matrices
	mat *res;
	unsigned int numrows = 0;
	int lcol, i, j, k, offset;
	if(N == 0) return NULL;
	if(N == 1) return mat_copy(marr[0]);
	
	lcol = marr[0]->n_cols;
	for(i=0; i<N; i++){
		if(marr[i] == 0){
//			SLAP_FERROR(INCONSITENT_ARRAY, i, mnum);
			return NULL;
		}
		if(lcol != marr[i]->n_cols){
//			SLAP_FERROR(CANNOT_CONCATENATE_V,lcol,marr[i]->num_cols);
			return NULL;
		}
		numrows += marr[i]->n_rows;
	}
	res = mat_new(numrows, lcol);
	for(j=0; j<res->n_cols; j++){
		offset = 0;
		k = 0;
		for(i=0; i<res->n_rows; i++){
			if(i - offset == marr[k]->n_rows){
				offset += marr[k]->n_rows;
				k++;
			}
			res->data[i * res->n_cols + j] = marr[k]->data[(i-offset) * res->n_cols + j];
		}
	}
	return res;
}



#endif // SLAP_STRMOD
// --- END: strmod.h ---

// DECOMPOSITIONS:
// --- BEGIN: LUp.h ---
/*
	LU factorialization (or decomposition) with partial pivoting
	
	P * A = L * U
		A : square matrix to be decomposed
		P : represents any valid (row) permutation of the Identity I matrix, and it’s computed during the process
		L : is a lower diagonal matrix, with all the elements of the first diagonal = 1
		U : is an upper diagonal matrix
*/
#ifndef SLAP_LUP
#define SLAP_LUP

// --- BEGIN: Gauss.h ---
/*
	Gauss Elimination
*/
#ifndef SLAP_GAUSS
#define SLAP_GAUSS



int mat_row_smul_r(mat *m, unsigned int row, TYPE num)
{
	int i;
	if(row >= m->n_rows){
//		SLAP_FERROR(CANNOT_ROW_MULTIPLY, row, m->num_rows);
		return 0;
	}
	for(i=0; i<m->n_cols; i++) m->data[row*m->n_cols+i] *= num;
	return 1;
}

int mat_col_smul_r(mat *m, unsigned int col, TYPE num)
{
	int i;
	if(col >= m->n_cols){
//		SLAP_FERROR(CANNOT_COL_MULTIPLY, row, m->num_rows);
		return 0;
	}
	for(i=0; i<m->n_rows; i++) m->data[i*m->n_cols+col] *= num;
	return 1;
}


int mat_row_addrow_r(mat *m, unsigned int where, unsigned int row, TYPE multiplier)
{
	int i = 0;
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
	int i;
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
inline int mat_pivot_id(const mat *m, unsigned int col, unsigned int row)
{
	int i;
	for(i=row; i<m->n_rows; i++) if(fabs(m->data[i*m->n_cols+col]) > SLAP_ALMOST_ZERO) return i;
	return -1;
}

// Find the max element from the column "col" under the row "row"
// This is needed to pivot in Gauss-Jordan elimination
// Return the maximum pivot for numerical stability. If pivot is not found, return -1
int mat_pivot_maxid(const mat *m, unsigned int col, unsigned int row)
{
	int i, maxi;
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
	mat *r = mat_copy(m);
	int i=0, j=0, k, pivot;
	while(j < r->n_cols && i < r->n_rows){
		// Find the pivot - the first non-zero entry in the first column of the matrix
		pivot = mat_pivot_maxid(r, j, i);
		if(pivot<0){ // All elements on the column are zeros
			j++; // Move to the next column without doing anything
			continue;
		}
		if(pivot != i) mat_row_swap_r(r, i, pivot); // We interchange rows moving the pivot to the first row that doesn't have already a pivot in place
		mat_row_smul_r(r, i, 1.0/r->data[i*r->n_cols+j]); // Multiply each element in the pivot row by the inverse of the pivot
		for(k=i+1; k<r->n_rows; k++){
			if(fabs(r->data[k*r->n_cols+j]) > SLAP_ALMOST_ZERO){
				mat_row_addrow_r(r, k, i, -(r->data[k*r->n_cols+j])); // We add multiplies of the pivot so every element on the column equals 0
			}
		}
		i++; j++;
	}
	return r;
}







#endif // SLAP_GAUSS
// --- END: Gauss.h ---


typedef struct _mat_lup {
	mat *L;
	mat *U;
	mat *P;
	unsigned int num_permutations; // useful when computing the determinant
} mat_lup;


mat_lup* mat_lup_new(mat *L, mat *U, mat *P, unsigned int num_permutations)
{
	mat_lup *m = malloc(sizeof(*m));
	MEM_CHECK(m);
	m->L = L;
	m->U = U;
	m->P = P;
	m->num_permutations = num_permutations;
	return m;
}

void mat_lup_free(mat_lup* lu)
{
	if(lu){
		mat_free(lu->L);
		mat_free(lu->U);
		mat_free(lu->P);
		free(lu);
	}
}


int mat_setdiag(mat *m, TYPE value)
{
	// Sets all elements of the matrix to given value
	int i;
	if(m->n_rows != m->n_cols){ /* SLAP_ERROR(CANNOT_SET_DIAG, value); */ return 0; }
	for(i=0; i<m->n_rows; i++) m->data[i*m->n_cols+i] = value;
	return 1;
}


int mat_absmaxr(const mat *m, unsigned int k)
{
	// Finds the id of the max on the column (starting from k -> num_rows)
	int i;
	TYPE max = fabs(m->data[k*m->n_cols+k]);
	int maxIdx = k;
	for(i=k+1; i<m->n_rows; i++){
		if(fabs(m->data[i*m->n_cols+k]) > max){
			max = fabs(m->data[i*m->n_cols+k]);
			maxIdx = i;
		}
	}
	return maxIdx;
}


mat_lup* mat_lup_solve(const mat *m)
{
	// perform the LU(P) factorization
	mat *L, *U, *P;
	int j,i, pivot;
	unsigned int num_permutations = 0;
	TYPE mul;
	if(m->n_rows != m->n_cols){
//		SLAP_ERROR(CANNOT_LU_MATRIX_SQUARE, m->num_rows, m-> num_cols);
		return NULL;
	}
	L = mat_new(m->n_rows, m->n_rows);
	U = mat_copy(m);
	P = mat_eye(m->n_rows);
	
	for(j=0; j<U->n_cols; j++){
		// Retrieves the row with the biggest element for column (j)
		pivot = mat_absmaxr(U, j);
		if(fabs(U->data[pivot*U->n_cols+j]) < SLAP_ALMOST_ZERO){ // evita la divisione per zero
//			SLAP_ERROR(CANNOT_LU_MATRIX_DEGENERATE); // MOSTRARE ANCHE LA RIGA E COLONNA CHE HA FALLITO??
			mat_free(L); mat_free(U); mat_free(P); // Evita il memory leak liberando la memoria prima di uscire
			return NULL;
		}
		if(pivot!=j){
			// Pivots LU and P accordingly to the rule
			mat_row_swap_r(U, j, pivot);
			mat_row_swap_r(L, j, pivot);
			mat_row_swap_r(P, j, pivot);
			num_permutations++; // Keep the number of permutations to easily calculate the determinant sign afterwards
		}
		for(i=j+1; i<U->n_rows; i++){
			mul = U->data[i*U->n_cols+j] / U->data[j*U->n_cols+j];
			mat_row_addrow_r(U, i, j, -mul); // Building the U upper rows
			L->data[i*L->n_cols+j] = mul; // Store the multiplier in L
		}
	}
	mat_setdiag(L, 1.0); // set the diagonal to 1.0
	
	return mat_lup_new(L, U, P, num_permutations);
}



// Forward substitution algorithm
// Solves the linear system L * x = b
//
// L is lower triangular matrix of size NxN
// B is column matrix of size Nx1
// x is the solution column matrix of size Nx1
//
// Note: In case L is not a lower triangular matrix, the algorithm will try to
// select only the lower triangular part of the matrix L and solve the system
// with it.
//
// Note: In case any of the diagonal elements (L[i][i]) are 0 the system cannot
// be solved
//
// Note: This function is usually used with an L matrix from a LU decomposition
mat *solvefwd_lu(const mat *L, const mat *b)
{
	mat *x = mat_new(L->n_cols, 1);
	int i,j;
	TYPE tmp;
	for(i=0; i<L->n_cols; i++){
		tmp = b->data[i*b->n_cols];
		for(j=0; j<i; j++){
			tmp -= L->data[i*L->n_cols+j] * x->data[j*x->n_cols];
		}
		x->data[i*x->n_cols] = tmp / L->data[i*L->n_cols+i];
	}
	return x;
}

// Back substition algorithm
// Solves the linear system U *x = b
//
// U is an upper triangular matrix of size NxN
// B is a column matrix of size Nx1
// x is the solution column matrix of size Nx1
//
// Note in case U is not an upper triangular matrix, the algorithm will try to
// select only the upper triangular part of the matrix U and solve the system
// with it
//
// Note: In case any of the diagonal elements (U[i][i]) are 0 the system cannot
// be solved
mat *solvebck_lu(const mat *U, const mat *b)
{
	mat *x = mat_new(U->n_cols, 1);
	int i = U->n_cols, j;
	TYPE tmp;
	while(i-- > 0){
		tmp = b->data[i*b->n_cols];
		for(j=i; j<U->n_cols; j++) tmp -= U->data[i*U->n_cols+j] * x->data[j*x->n_cols];
		x->data[i*x->n_cols] = tmp / U->data[i*U->n_cols+i];
	}
	return x;
}



mat *solve_lu(const mat_lup *lu, const mat* b)
{
	mat *Pb, *x, *y;
	if(lu == NULL){
//		SLAP_ERROR(CANNOT_SOLVE_LIN_SYS_INVALID_LU);
		return NULL;
	}
	if(lu->U->n_rows != b->n_rows || b->n_cols != 1){
//		SLAP_ERROR(CANNOT_SOLVE_LIN_SYS_INVALID_B,b->n_rows,b->n_cols,lu->U->n_rows,1);
		return NULL;
	}
	Pb = mat_mul(lu->P, b);
	
	y = solvefwd_lu(lu->L, Pb); // We solve L*y = P*b using forward substition
	x = solvebck_lu(lu->U, y); // We solve U*x=y
	
	mat_free(y);
	mat_free(Pb);
	return x;
}





#endif // SLAP_LUP

// --- END: LUp.h ---
// --- BEGIN: QR.h ---
/*
	QR decomposition
*/
#ifndef SLAP_QR
#define SLAP_QR



typedef struct _mat_qr {
	mat *Q;
	mat *R;
} mat_qr;


mat_qr* mat_qr_new()
{
	mat_qr *qr = (mat_qr*)malloc(sizeof(*qr));
	MEM_CHECK(qr);
	return qr;
}

void mat_qr_free(mat_qr *qr)
{
	if(qr){
		if(qr->Q) mat_free(qr->Q);
		if(qr->R) mat_free(qr->R);
		free(qr);
	}
}






//mat_qr* mat_qr_solve(mat *m)
//{
//	// find the QR decomposition of the matrix m
//	mat_qr *qr = mat_qr_new();
//	mat *Q = mat_copy(m);
//	mat *R = mat_new(m->n_rows, m->n_cols); // n_cols and n_rows have to be equal
//	
//	int j, k;
//	TYPE l2norm;
//	mat *rkj = mat_new(1,1); // scalar MEMORY ALLOCATED!!!!
//	mat *aj, *qk;
//	for(j=0; j<m->n_cols; j++){
//		aj = mat_getcol(m, j); // j-th column of the matrix m
//		for(k=0; k<j; k++){
//			rkj = mat_mul(mat_transpose(mat_getcol(m,j)), mat_getcol(Q,k)); // scalar product MEMORY LEAKAGE
//			R->data[k*R->n_cols+j] = rkj->data[0];
//			qk = mat_getcol(Q, k);
//			mat_col_smul_r(qk, 0, rkj->data[0]);
//			mat_sub_r(aj, qk);
//			mat_free(rkj); mat_free(qk); // free rjk and qk each iteration
//		}
//		for(k=0; k<Q->n_rows; k++) Q->data[k*Q->n_cols+j] = aj->data[k]; // set the j-th column of Q
//		l2norm = mat_l2norm(mat_getcol(Q, j)); // L2-norm (Euclidean) o the j-th column of Q MEMORY LEAKAGE!!!!!
//		mat_col_smul_r(Q, j, 1/l2norm); // divide by the norm
//		R->data[j*R->n_cols+j] = l2norm;
//		mat_free(aj);
//	}
//	qr->Q = Q;
//	qr->R = R;
//	return qr;
//}

mat_qr* mat_qr_solve(const mat *m) 
{
	if (!m || m->n_cols == 0 || m->n_rows == 0) return NULL;// Controlli di sicurezza di base
	mat_qr *qr = mat_qr_new();
	mat *Q = mat_copy(m); // Q inizia come una copia speculare di A (m) e verrà modificata "in-place"
	
	// R è una matrice triangolare superiore.
	// Nota: idealmente R per una decomposizione "thin" è di dimensioni (n_cols x n_cols).
	// Mantengo le dimensioni originali per non rompere il resto del tuo codice.
	mat *R = mat_new(m->n_rows, m->n_cols); 

	int i, j, k;
	unsigned int rows = Q->n_rows;
	unsigned int cols = Q->n_cols;

	// Modified Gram-Schmidt (MGS) Algorithm
	/* Il passaggio dalla versione Gram-Schmidt Classica (CGS) alla Gram-Schmidt Modificata (MGS)
	consiste in una sottile differenza matematica . Nel metodo Classico, calcoli tutte le proiezioni
	rispetto ai vettori originali. Nel metodo Modificato, aggiorni i vettori in place mano a mano che
	trovi le basi ortogonali, riducendo immensamente l'errore di arrotondamento (cancellazione numerica). */
	for(k=0; k<cols; k++) {
		
		// 1. Calcolo della norma L2 della colonna k-esima di Q
		TYPE norm_sq = 0.0;
		for(i=0; i<rows; i++) {
			TYPE val = Q->data[i*cols+k];
			norm_sq += val * val;
		}
		TYPE l2norm = sqrt(norm_sq);
		R->data[k*R->n_cols+k] = l2norm; // R_{k,k} = ||q_k||

		// Prevenzione della divisione per zero in caso di matrici singolari/dipendenti
		if(l2norm < SLAP_ALMOST_ZERO) {
			// Se la colonna è un vettore nullo, evitiamo NaN e saltiamo la normalizzazione
			l2norm = 1.0; 
		}else{
			// 2. Normalizzazione della colonna k-esima di Q: q_k = v_k / ||v_k||
			for(i=0; i<rows; i++) {
				Q->data[i*cols+k] /= l2norm;
			}
		}

		// 3. Ortogonalizzazione di tutte le colonne successive j contro la colonna ortogonale k
		for(j=k+1; j<cols; j++) {
			TYPE dot_product = 0.0;
			
			// Prodotto scalare: R_{k,j} = q_k^T * v_j
			for(i=0; i<rows; i++) {
				dot_product += Q->data[i*cols+k] * Q->data[i*cols+j];
			}
			R->data[k*R->n_cols+j] = dot_product;

			// Sottrazione della proiezione: v_j = v_j - R_{k,j} * q_k
			for(i=0; i<rows; i++) {
				Q->data[i*cols+j] -= dot_product * Q->data[i*cols+k];
			}
		}
	}

	qr->Q = Q;
	qr->R = R;
	
	return qr;
}
/*
- Zero Allocazioni all'interno del ciclo: La tua versione originale chiamava mat_getcol, mat_transpose, e mat_mul decine o centinaia di volte. Sotto al cofano, il C invocava malloc e free a ripetizione, operazione lentissima e prona alla frammentazione della memoria. Qui allochiamo solo Q e R in partenza: zero malloc nascoste nel core loop.
- Accesso diretto in Memoria (Pointer Math): Accedendo ai valori con Q->data[i * cols + j], facciamo calcoli scalari purissimi. Il compilatore (anche quelli vecchi per MS-DOS) riesce a ottimizzare o vettorizzare questi cicli nativamente (se compili con -O2 o -O3 in GCC).
- Stabilità (MGS): Noterai che l'indice j parte da k + 1 (guarda avanti) e modifichiamo direttamente Q per sottrarre le componenti. Questo è l'algoritmo Modified Gram-Schmidt, che preserva l'ortogonalità della matrice $Q$ molto meglio rispetto alla versione in cui k va da 0 a j.
- Gestione dello zero: Ho aggiunto un controllo if (l2norm < SLAP_MIN_COEF). Senza questo, se calcoli il QR di una matrice non a rango massimo (con vettori linearmente dipendenti), divideresti per zero ottenendo NaN in tutta la matrice.
*/



//mat_qr* mat_qr_solve(const mat *m) // without memory leakage
//{
//	// find the QR decomposition of the matrix m
//	mat_qr *qr = mat_qr_new();
//	mat *Q = mat_copy(m);
//	mat *R = mat_new(m->n_rows, m->n_cols); // n_cols and n_rows have to be equal
//	
//	int j, k;
//	TYPE l2norm;
//	mat *rkj; // scalar
//	mat *aj, *qk; // column vectors of A and Q
//	mat *tmp1, *tmp2; // temporary matrices for correct memory menagement
//	for(j=0; j<m->n_cols; j++){
//		aj = mat_getcol(m, j); // j-th column of the matrix m
//		for(k=0; k<j; k++){
//			tmp1 = mat_getcol(m,j); mat_transpose_r(tmp1); // transpose of the j-th column of matrix m (row-vector)
//			tmp2 = mat_getcol(Q,k); // k-th column of the matrix Q (column-vector)
//			rkj = mat_mul(tmp1, tmp2); // scalar product
//			mat_free(tmp1); mat_free(tmp2); // free temp mem
//			R->data[k*R->n_cols+j] = rkj->data[0];
//			qk = mat_getcol(Q, k);
//			mat_col_smul_r(qk, 0, rkj->data[0]);
//			mat_sub_r(aj, qk);
//			mat_free(rkj); mat_free(qk); // free rjk and qk each iteration
//		}
//		for(k=0; k<Q->n_rows; k++) Q->data[k*Q->n_cols+j] = aj->data[k]; // set the j-th column of Q
//		tmp1 = mat_getcol(Q, j); // j-th column of Q
//		l2norm = mat_l2norm(tmp1); // L2-norm (Euclidean)
//		mat_free(tmp1); // free temp mem
//		mat_col_smul_r(Q, j, 1/l2norm); // divide by the norm
//		R->data[j*R->n_cols+j] = l2norm;
//		mat_free(aj);
//	}
//	qr->Q = Q;
//	qr->R = R;
//	return qr;
//}


#endif // SLAP_QR
// --- END: QR.h ---
// --- BEGIN: conjgrad.h ---
/*
	Conjugate gradient solver
*/
#ifndef SLAP_CONJ_GRAD
#define SLAP_CONJ_GRAD

inline TYPE first_member(mat *m){ return m->data[0]; }


mat* mat_conjgrad(const mat *A, const mat *b)
{
	/* * Risolve il sistema lineare Ax = b usando il Gradiente Coniugato.
	 * A deve essere Simmetrica e Definita Positiva.
	 * x è il vettore "initial guess" (di solito inizializzato a zero) e 
	 * conterrà il risultato finale.
	 */
	int n = A->n_rows;
	int i, k, c, r;
	int max_iter = n * 2; // Limite di sicurezza classico per CG
	mat *x = mat_new(b->n_rows,1); // column vector (all zero)
	
	TYPE alpha, beta, r_dot_r, r_dot_r_new, p_Ap_dot, sum;
	TYPE norm_b = sqrt(mat_dot(b, b)); // Prima del ciclo calcola la norma di b
	
	mat *rv = mat_new(1, n); // Allocazioni iniziali (vengono fatte UNA SOLA VOLTA)
	mat *p  = mat_new(1, n); // vettori riga sono piu' veloci in row-major
	mat *Ap = mat_new(1, n); 
	
	// 1. Inizializzazione: r = b - A*x
	mat *Ax = mat_mul(A, x);
	for(i = 0; i < n; i++) {
		rv->data[i] = b->data[i] - Ax->data[i];
		p->data[i] = rv->data[i]; // All'inizio, la direzione p_0 è uguale al residuo r_0
	}
	mat_free(Ax); // Liberiamo subito Ax, non ci serve più
	
	r_dot_r = mat_dot(rv, rv); // Calcoliamo il prodotto scalare r^T * r iniziale
	
	if (norm_b == 0.0) norm_b = 1.0; // Evita divisioni per zero
	
	// CICLO PRINCIPALE
	for(k=0; k<max_iter; k++){
		
		if (sqrt(r_dot_r) / norm_b < SLAP_MIN_COEF) break; // Condizione di uscita: il residuo è abbastanza vicino a zero?
		// in questo caso SLAP_MIN_COEF e' usata come una tolleranza normalizzata
		
		// -----------------------------------------------------------
		// CALCOLO DI Ap = A * p (INLINE E IN-PLACE)
		// -----------------------------------------------------------
		// Niente chiamate a funzione, niente malloc. Calcolo puro.
		for(r = 0; r < n; r++) {
			sum = 0.0;
			for(c=0; c<n; c++) sum += A->data[r*A->n_cols+c] * p->data[c];
			Ap->data[r] = sum; // Scriviamo nel vettore pre-allocato!
		}
		// -----------------------------------------------------------
		
		p_Ap_dot = mat_dot(p, Ap); // Prodotto scalare p^T * A * p
		
		// Sicurezza per evitare divisioni per zero se la matrice è malcondizionata
		if (fabs(p_Ap_dot) < SLAP_ALMOST_ZERO) {
			mat_free(Ap);
			break;
		}
		alpha = r_dot_r / p_Ap_dot; // alpha = (r^T * r) / (p^T * A * p)
		
		// AGGIORNAMENTO VETTORIALE INLINE
		// Sostituisce mat_add, mat_sub, mat_scale risparmiando 4 allocazioni a ciclo!
		for(i = 0; i < n; i++) {
			x ->data[i] += alpha * p->data[i];  // x_{k+1} = x_k + alpha * p_k
			rv->data[i] -= alpha * Ap->data[i]; // r_{k+1} = r_k - alpha * A * p_k
		}
		r_dot_r_new = mat_dot(rv, rv); // r_{k+1}^T * r_{k+1}
		beta = r_dot_r_new / r_dot_r; // beta = (r_{k+1}^T * r_{k+1}) / (r_k^T * r_k)
		
		// AGGIORNAMENTO DIREZIONE INLINE
		for(i = 0; i < n; i++) {
			p->data[i] = rv->data[i] + beta * p->data[i]; // p_{k+1} = r_{k+1} + beta * p_k
		}
		r_dot_r = r_dot_r_new; // Prepariamo r_dot_r per il prossimo ciclo
	}
	
	// Pulizia finale della memoria
	mat_free(rv);
	mat_free(p);
	mat_free(Ap);
	
	return x;
}


//mat* mat_conjgrad(mat *A, mat *b) // forse dovrei usare const mat* ...
//{
//	// solve linear system A*x=b with conjugate gradient method
//	mat *x = mat_new(b->n_rows,1); // column vector (all zero)
//	mat *r, *p, *Ap;
//	TYPE rold, rnew, alpha;
//	int i;
//	
//	r = mat_mul(A, x); r = mat_sub(b, r);
//	p = mat_copy(r);
//	rold = first_member(mat_mul(mat_transpose(r), r)); // scalar product MEMORY LEAK!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
//	
//	for(i=0; i<x->n_rows; i++){
//		Ap = mat_mul(A, p);
//		alpha = rold / first_member(mat_mul(mat_transpose(p), Ap)); // MEMORY LEAK!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
//		mat_add_r(x, mat_scale(p,  alpha)); // update x
//		mat_sub_r(r, mat_scale(Ap, alpha)); // update r
//		rnew = first_member(mat_mul(mat_transpose(r),r)); // MEMORY LEAK!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
//		if (sqrt(rnew) < 1e-10) break; // convergence on desired precision
//		p = mat_add(r, mat_scale(p, rnew/rold)); // MEMORY LEAK!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
//		rold = rnew; // update (r^T * r)
//	}
//	
//	mat_free(r); mat_free(p); mat_free(Ap);
//	return x;
//}


#endif // SLAP_CONJ_GRAD
// --- END: conjgrad.h ---

// OPERATIONS:
// --- BEGIN: FUN.h ---
/*
	matrix functions
*/
#ifndef SLAP_FUN
#define SLAP_FUN

// --- BEGIN: mul.h ---
// --- efficient matrix multiplication ---

mat* mat_mul_cache1(const mat* m1, const mat* m2)
{
	// multiply two matrices
	// cache optimization with loop interchanging
	mat *m;
	int r, c, i;
	if(!(m1->n_cols == m2->n_rows)){
//		SLAP_ERROR(CANNOT_MULTIPLY);
		return NULL;
	}
	m = mat_new(m1->n_rows, m2->n_cols); // also set all values to zero
	for(r=0; r<m->n_rows; r++){
		for(i=0; i<m1->n_cols; i++){ // swapped with the for below
			for(c=0; c<m->n_cols; c++){
				m->data[r*m->n_cols+c] += m1->data[r*m1->n_cols+i] * m2->data[i*m2->n_cols+c];
			}
		}
	}
	
	return m;
}


int mat_mul_Hadamard_r(mat* A, mat* B)
{
	// tensor inner product (element-wise)
	// put the result into A (reference)
	int i;
	if((A->n_rows != B->n_rows) || (A->n_cols != B->n_cols)) return 0; // dimension of A and B must be the same
	for(i=0; i<A->n_rows*A->n_cols; i++){
		A->data[i] *= B->data[i];
	}
	return 1;
}
// --- END: mul.h ---
// --- BEGIN: det.h ---

TYPE mat_det(const mat *m)
{
	mat_lup *lu;
	TYPE det = 1.0;
	unsigned int i;
	
	if (m->n_rows != m->n_cols) return 0.0; // Solo matrici quadrate
	
	lu = mat_lup_solve(m);
	if(!lu) return 0.0; // Matrice singolare (non invertibile/degenere)
	
	for(i=0; i<lu->U->n_rows; i++){
		det *= lu->U->data[i * lu->U->n_cols + i];
	}
	
	// Se il numero di permutazioni delle righe e' dispari, il segno si inverte
	if(lu->num_permutations % 2 != 0){
		det = -det;
	}
	
	mat_lup_free(lu);
	return det;
}


// --- END: det.h ---
// --- BEGIN: inv.h ---

mat* mat_inv(const mat *m) {
	mat_lup *lu;
	mat *inv, *e, *col_inv;
	unsigned int i, j;
	
	if(m->n_rows != m->n_cols) return NULL;
	
	lu = mat_lup_solve(m);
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


// --- END: inv.h ---
// --- BEGIN: exp.h ---
/*
	matrix exponent exp(A)
*/
// --- END: exp.h ---
// --- BEGIN: conj.h ---
/*
	Conjugate matrix
*/
// --- END: conj.h ---
// --- BEGIN: norm.h ---
// matrix norm

double mat_norm_col(const mat *m)
{
	// matrix norm: max column sum
	double sum;
	double max = 0; // max sum
	int r,c;
	
	for(c=0; c<m->n_cols; c++){
		sum = 0;
		for(r=0; r<m->n_rows; r++){
			sum += fabs(m->data[r*m->n_cols+c]);
		}
		if(sum > max) max = sum; // update max
	}
	
	return max;
}


double mat_norm_row(const mat *m)
{
	// matrix norm: max row sum
	double sum;
	double max = 0; // max sum
	int r,c;
	
	for(r=0; r<m->n_rows; r++){
		sum = 0;
		for(c=0; c<m->n_cols; c++){
			sum += fabs(m->data[r*m->n_cols+c]);
		}
		if(sum > max) max = sum; // update max
	}
	
	return max;
}


double mat_norm_Frobenius(const mat *m)
{
	// matrix norm: Frobenius
	mat *tmp = mat_transpose(m);
	tmp = mat_mul(m,tmp);
	double res = mat_trace(tmp);
	mat_free(tmp);
	return res;
}

// --- END: norm.h ---
// --- BEGIN: vec_prod.h ---
/*
	vector product
	multiply two vector (row or column vector) with dimension 3 (1x3 or 3x1)
*/
mat* vec_prod(const mat *u, const mat *v) // CHIAMARE LA FUNZIONE "cross" ?????????????!!!!!!!!!!!!!
{
	mat* w;
	if((u->n_rows != v->n_rows) || (u->n_cols != v->n_cols)) return NULL; // ERROR!! must be same size
	if((u->n_rows != 1) && (u->n_cols != 1)) return NULL; // u must be a vector (at least one dimension have to be 1)
	if((v->n_rows != 1) && (v->n_cols != 1)) return NULL; // v must be a vector (at least one dimension have to be 1)
	if((mat_size(u) < 3) || (mat_size(u) < 3)) return NULL; // not big enough
	if(u->n_rows > u->n_cols) w = mat_new(3,1); // row vector
	else w = mat_new(1,3); // column vector
	
	w->data[0] = u->data[1]*v->data[2] - u->data[2]*v->data[1];
	w->data[1] = u->data[2]*v->data[0] - u->data[0]*v->data[2];
	w->data[2] = u->data[0]*v->data[1] - u->data[1]*v->data[0];
	
	return w;
}
// --- END: vec_prod.h ---

#endif // SLAP_FUN
// --- END: FUN.h ---

// SOLVERS:

// EIGEN:
// --- BEGIN: eigen_qr.h ---
/*
	Eigen-analysis using QR decomposition
*/
#ifndef SLAP_EIGEN_QR
#define SLAP_EIGEN_QR


mat* eigen_qr(const mat *m, TYPE tolerance, int max_iter)
{
	mat *A = mat_copy(m);
	mat_qr *qr;
	int i, r, c;
	short converged;
	
	if(m->n_rows != m->n_cols) {
		mat_free(A);
		return NULL; // ERROR!! not square matrix
	}
	
	for(i=0; i<max_iter; i++){
		qr = mat_qr_solve(A);
		mat_free(A); // avoid memory leakage
		A = mat_mul(qr->R, qr->Q); // update A matrix for i-th step
		mat_qr_free(qr); // free used memory for QR decomposition
		
		converged = 1; // Assumiamo sia convergente
		
		// Esaminiamo solo la parte SOTTO la diagonale principale
		for(c=0; c<A->n_cols-1; c++) {
			for(r=c+1; r<A->n_rows; r++) {
				if(fabs(A->data[r*A->n_cols+c]) > tolerance) {
					converged = 0; // Trovato un elemento troppo grande, non ha ancora finito!
					break; 
				}
			}
			if(!converged) break;
		}

		if(converged) {
			#if SLAP_DEBUG
			printf("QR Autovalori convergenza raggiunta in %d iterazioni.\n", i);
			#endif
			break;
		}
	}
//	mat_print(A);
	mat *diag = mat_get_diag(A);
	mat_free(A); // libera la memoria prima di uscire
	return diag;
}


#endif // SLAP_EIGEN_QR
// --- END: eigen_qr.h ---
// --- BEGIN: eigen_iterative.h ---
/*
	Eigen-analysis using iterative methods
*/
#ifndef SLAP_EIGEN_ITERATIVE
#define SLAP_EIGEN_ITERATIVE




TYPE eigen_power_method(const mat *A, mat *eigenvec_out, TYPE tolerance, int max_iter) 
{
	/* * Trova l'autovalore dominante e il suo autovettore.
	 * A: Matrice quadrata
	 * eigenvec_out: (Opzionale) Vettore colonna pre-allocato nx1 dove salvare l'autovettore
	 * tolerance: Tolleranza per la convergenza (es. 1e-6)
	 * max_iter: Limite di sicurezza (es. 1000)
	 */
	int n = A->n_rows;
	mat *v = mat_new(n, 1);
	mat *w = mat_new(n, 1);
	int i, r, c, iter;
	TYPE lambda = 0.0, lambda_old = 0.0, norm;

	if(A->n_rows != A->n_cols) return 0.0; // Solo matrici quadrate

	// 1. Inizializziamo il vettore v con tutti 1.0 e lo normalizziamo
	for(i=0; i<n; i++) v->data[i] = 1.0;
	norm = mat_l2norm(v);
	for(i=0; i<n; i++) v->data[i] /= norm;

	for(iter = 0; iter < max_iter; iter++) {
		
		// 2. w = A * v (Fatto "inline" per evitare malloc/free lente in DOS)
		for(r = 0; r < n; r++) {
			w->data[r] = 0.0;
			for(c = 0; c < n; c++) {
				w->data[r] += A->data[r * A->n_cols + c] * v->data[c];
			}
		}

		// 3. Calcolo del Quoziente di Rayleigh (lambda = v^T * w)
		lambda = 0.0;
		for(i = 0; i < n; i++) {
			lambda += v->data[i] * w->data[i];
		}

		// 4. Controllo di convergenza
		if (fabs(lambda - lambda_old) < tolerance) break;
		lambda_old = lambda;

		// 5. Normalizziamo w per ottenere il nuovo v
		norm = mat_l2norm(w);
		if(norm < SLAP_ALMOST_ZERO) break; // Evita divisioni per zero
		for(i = 0; i < n; i++) {
			v->data[i] = w->data[i] / norm;
		}
	}

	// Se l'utente ha passato un vettore output, salviamo l'autovettore
	if(eigenvec_out && eigenvec_out->n_rows == n && eigenvec_out->n_cols == 1) {
		for(i = 0; i < n; i++) eigenvec_out->data[i] = v->data[i];
	}

	mat_free(v);
	mat_free(w);
	return lambda;
}


#endif // SLAP_EIGEN_ITERATIVE
// --- END: eigen_iterative.h ---


// UTILITIES:
// --- BEGIN: utils.h ---
#ifndef SLAP_UTILS
#define SLAP_UTILS

#include <stdio.h> // per "FILE"


mat* mat_fromfile(FILE *f)
{
	mat *m;
	int r,c;
	unsigned int num_rows = 0, num_cols = 0;
	fscanf(f, "%u", &num_rows);
	fscanf(f, "%u", &num_cols);
	m = mat_new(num_rows, num_cols);
	for(r=0; r<m->n_rows; r++){
		for(c=0; c<m->n_cols; c++){
			fscanf(f, SLAP_FORMAT, &m->data[r * m->n_cols + c]);
		}
	}
	return m;
}

mat* mat_fromfilename(const char *file)
{
	mat *m;
	FILE *m_file = fopen(file, "r");
	if (!m_file) {
//		SLAP_FERROR(CANNOT_OPEN_FILE, file);
		return NULL;
	}
	m = mat_fromfile(m_file);
	fclose(m_file);
	return m;
}

#endif // SLAP_UTILS
// --- END: utils.h ---
// --- BEGIN: random.h ---
/*
	random number generator

	TODO:
		- Random number generator (mod-type)
		- Uniform distribution sampler
		- Normal distribution sampler (Box-Muller based)
		- Reliable random generator (research)
*/
#ifndef SLAP_RANDOM
#define SLAP_RANDOM





#endif // SLAP_RANDOM
// --- END: random.h ---
// --- BEGIN: constant.h ---
/*
	scientific constants
*/
#ifndef SLAP_CONSTANTS
#define SLAP_CONSTANTS

#define PI 3.14159265359
#define E  2.718281828459045
#define FI 1.61803398875 // golden ratio

#endif // SLAP_CONSTANTS
// --- END: constant.h ---

