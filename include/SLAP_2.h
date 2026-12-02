/*
	Simple Linear Algebra Package (SLAP)
	version: 0.4-beta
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

/* Platform detection */
#if defined(__MSDOS__) || defined(MSDOS) || defined(_MSDOS)
    #define SLAP_DOS 1
#endif


#ifndef TYPE // data type of the matrix
    #ifdef __MSDOS__ // MS-DOS system
    	#ifdef __BORLANDC__
        	#pragma message You are compiling using Borland C++ version __BORLANDC__.
        #endif
        #define SLAP_DOS
        #define TYPE long double
        #define SLAP_FORMAT "%Lf" // L maiuscola per i long double
        /*Definire TYPE come long double su DOS e' controproducente: senza coprocessore 8087 
		l'emulazione software e' lentissima, occupa 10 byte per elemento (riducendo ancora il 
		limite di 64 KB per singola malloc in Real Mode 16-bit) e tutte le chiamate a fabs() 
		e sqrt() nel codice convertono silenziosamente a double, annullando il vantaggio di 
		precisione. Molto meglio default su double (con #ifndef SLAP_TYPE per permettere 
		all'utente di scegliere float su DOS/embedded) e definire macro wrapper SLAP_FABS(x) 
		e SLAP_SQRT(x) (fabsf/fabs/fabsl).*/
        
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


/* Portable inline qualifier (C89 fallback to static) */
#if defined(__STDC_VERSION__) && __STDC_VERSION__ >= 199901L
    #define SLAP_INLINE static inline
#elif defined(_MSC_VER)
    #define SLAP_INLINE static __inline
#else
    #define SLAP_INLINE static
#endif // SLAP_INLINE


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

#define SLAP_SWAP(a, b)         \
	do {                        \
		TYPE slap_tmp_ = (a);   \
		(a) = (b);              \
		(b) = slap_tmp_;        \
	} while (0)


#define MAX(a,b) (((a) > (b)) ? (a) : (b))
#define MIN(a,b) (((a) < (b)) ? (a) : (b))

/* C89-safe math wrappers (fabsf/sqrtf are C99-only) */
#define SLAP_FABS(x) ((TYPE)fabs((double)(x)))
#define SLAP_SQRT(x) ((TYPE)sqrt((double)(x)))

/*
Per il valore assoluto ti conviene una funzione inline pura senza <math.h>, 
che funziona alla massima precisione per float, double e long double:
SLAP_INLINE TYPE slap_fabs(TYPE x) { return (x < (TYPE)0.0) ? -x : x; }
*/
	
/* Error codes */
typedef enum {
	SLAP_OK = 0,
	SLAP_ERR_NULL, // NULL input
	SLAP_ERR_MEM,
	SLAP_ERR_DIM,
	SLAP_ERR_INDEX,
	SLAP_ERR_OVERFLOW,
	SLAP_ERR_SINGULAR,
	SLAP_ERR_NOT_VECTOR,
	SLAP_ERR_NOT_SPD,  // Matrice non simmetrica o non definita positiva (Cholesky)
	SLAP_ERR_CONVERGENCE   /* Algoritmo iterativo non convergente */
} slap_error_t;

extern int slap_errno;

#define SLAP_SET_ERR(code)   \
	do {                     \
		slap_errno = (code); \
	} while (0)

//#ifdef SLAP_IMPLEMENTATION
int slap_errno = SLAP_OK;
//#endif


#endif /* SLAP_DEFS */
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
	TYPE *data; // matrix data array (row-major contiguous buffer)
} mat;



// --------------------------------------------------------------------


//#define MAT(m, row,col) ( &m + row*m.n_cols + col ) // row-major accessing member NOT WORKING!!


mat* mat_new(unsigned int num_rows, unsigned int num_cols)
{
	// create a new double matrix
	mat * m; // return matrix
	unsigned int count;
	
	if(num_rows == 0 || num_cols == 0) { SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; } // errore: dimensioni errate
	
	/* Prevent size_t multiplication overflow (critical on 16-bit DOS) */
	if(num_rows > ((unsigned int)-1) / num_cols){
		SLAP_SET_ERR(SLAP_ERR_OVERFLOW);
		/* Forse, invece di questi messaggi di errore generici, voglio mettere dei messaggi
		piu' specifici: come ad esempio "mat_new: multiplcation overflow".
		In questo modo capisco esattamente dove nel codice ha fallito.
		Forse potrei fare ENTRAMBI: codice enum e stringa unica */
		return NULL;
	}
	count = num_rows * num_cols;
	if (count > ((unsigned int)-1) / sizeof(TYPE)) { SLAP_SET_ERR(SLAP_ERR_OVERFLOW); return NULL; }
	/* controlli che num_rows * num_cols non superi unsigned int, ma poi passi count * sizeof(TYPE) a calloc. 
	Su Turbo C++ (16-bit) size_t arriva a 65535 byte: una matrice 90 x 90 di long double (8100 elementi, 81000 byte) 
	supera il controllo, wrappa a 15464 byte e corrompe l'heap. */
	
	m = (mat*)malloc(sizeof(mat));
//	MEM_CHECK(m);
	if(!m){ SLAP_SET_ERR(SLAP_ERR_MEM); return NULL; } // controlla l'allocazione (INVECE DI MEM_CHECK?)
	
//	m->data = calloc(num_rows*num_cols, sizeof(*m->data));
//	MEM_CHECK(m->data);
	m->data = (TYPE*)calloc(count, sizeof(TYPE)); // allocate space for the data
	if(!m->data) { free(m); SLAP_SET_ERR(SLAP_ERR_MEM); return NULL; } // controlla l'allocazione
	
	m->n_rows = num_rows;
	m->n_cols = num_cols;
	SLAP_SET_ERR(SLAP_OK); // andato a buon fine
	
//	for(i=0; i<num_rows*num_cols; i++) m->data[i] = 0; // set to zero --- GIA' FATTO DA calloc ---
//	if(SLAP_DEBUG) printf("mat_new\n"); // for memory allocation check
#if SLAP_DEBUG
	printf("mat_new (%lu x %lu)\n", (unsigned long)num_rows, (unsigned long)num_cols);
#endif
	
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

SLAP_INLINE unsigned int mat_size(const mat* M)
{
	if(!M){ SLAP_SET_ERR(SLAP_ERR_NULL); return 0; } // errore: matrice non inizializzata
	return M->n_rows * M->n_cols;
}

SLAP_INLINE TYPE mat_get(const mat* M, unsigned int row, unsigned int col)
{
	if(!M){ SLAP_SET_ERR(SLAP_ERR_NULL); return (TYPE)0.0; } // errore: matrice non inizializzata
	if(row>=M->n_rows || col>=M->n_cols){ SLAP_SET_ERR(SLAP_ERR_INDEX); return (TYPE)0.0; } // errore: indici sbagliati
	return M->data[row*M->n_cols + col];  // row-major
}

SLAP_INLINE int mat_set(const mat* M, unsigned int row, unsigned int col, TYPE val)
{
	if(!M){ SLAP_SET_ERR(SLAP_ERR_NULL); return 0; } // errore: matrice non inizializzata
	if(row>=M->n_rows || col>=M->n_cols){ SLAP_SET_ERR(SLAP_ERR_INDEX); return 0; } // errore: indici sbagliati
	M->data[row*M->n_cols + col] = val; // row-major
	return 1; // non ci sono stati errori
}



mat* mat_init(unsigned int num_rows, unsigned int num_cols, TYPE data[])
{
	mat *m;
	if(!data){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; } // controlla errori nei dati
	m = mat_new(num_rows, num_cols);
	if(!m){ return NULL; } // SENZA MESSAGGI DI ERRORE?????
//	for(i=0; i<num_rows*num_cols; i++) m->data[i] = data[i];
	memcpy(m->data, data, num_rows*num_cols * sizeof(TYPE)); // copia la memoria
	return m;
}

#ifdef SLAP_DOS
#include <stdarg.h>
mat* mat_init_DOS(unsigned int num_rows, unsigned int num_cols, ...)
{
	/* in C gli argomenti variadici non vengono convertiti al tipo atteso. 
	Se l'utente scrive mat_init_DOS(2, 2, 1, 2, 3, 4), gli interi vengono 
	messi sullo stack come int (2 byte in DOS!), ma va_arg(valist, TYPE) 
	legge double (8 byte) o long double (10 byte), corrompendo la lettura. 
	In C89 l'alternativa davvero sicura e portabile e' passare un array statico 
	locale (static TYPE d[] = {1, 2, 3, 4}; mat_init(2, 2, d);), che funziona 
	identico su Turbo C, MSVC e GCC.*/
	va_list valist;
	unsigned int i;
	mat *m = mat_new(num_rows, num_cols);
	if(!m) return NULL; // Controllo di sicurezza aggiuntivo
	va_start(valist, num_cols); // L'ultimo parametro fisso e' num_cols
	for(i=0; i<num_rows*num_cols; i++) {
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
		if(fabs(m1->data[i] - m2->data[i]) > tolerance) return 0; // ATTENZIONE!!! fabs mi sa che ritorna sempre double. per i long forse c'e' fabl (come fabf per float?)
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
	SLAP_SET_ERR(SLAP_OK); // nessun errore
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
	unsigned int i;
	TYPE sum = 0.0;
	TYPE scale = (TYPE)0.0; // elemento piu' grande in assoluto
	if(!m){ SLAP_SET_ERR(SLAP_ERR_NULL); return (TYPE)-1.0; } // QUA TORNA -1!!! (perche' la norma e' sempre positiva?)
	if(m->n_cols != 1 && m->n_rows != 1){ SLAP_SET_ERR(SLAP_ERR_NOT_VECTOR); return (TYPE)-1.0; } // errore: only vectors
//	for(i=0; i<MAX(m->n_rows,m->n_cols); i++) sum += m->data[i] * m->data[i];
	/* accumulando direttamente sum += x[i] * x[i], un vettore con componenti intorno a 1e200 in double 
	manda sum a INF anche se la norma e' finita. Scalando per il massimo elemento assoluto (scale), 
	norm = scale * sqrt(sum((x[i]/scale)^2)), 
	il calcolo diventa immune sia a overflow che a underflow. */
	for(i=0; i<m->n_rows*m->n_cols; i++) if(fabs(m->data[i]) > scale) scale = fabs(m->data[i]); // scale = massimo del valore assoluto
	for(i=0; i<MAX(m->n_rows,m->n_cols); i++) sum += (m->data[i]/scale) * (m->data[i]/scale); // valido per vettori riga e colonna
	SLAP_SET_ERR(SLAP_OK);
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
// --- END: basicops.h ---
// --- BEGIN: strmod.h ---
/*
	matrix structure modification
*/
#ifndef SLAP_STRMOD
#define SLAP_STRMOD


mat* mat_remcol(const mat *m, unsigned int col)
{
	// remove the i-th column (start counting from zero)
	mat *res;
	unsigned int r, c, dst_c;
	if(!m){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
	if(m->n_cols <= 1){ SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }
	if(col >= m->n_cols){
//    	SLAP_FERROR(CANNOT_REMOVE_COLUMN, column, m->num_cols);
		SLAP_SET_ERR(SLAP_ERR_INDEX);
		return NULL;
	}
	res = mat_new(m->n_rows, m->n_cols-1);
	if(!res) return NULL;
	for(r=0; r<m->n_rows; r++){
		for(c=0,dst_c=0; c<m->n_cols; c++){
//			if(column != j) ret->data[i*ret->n_cols + k++] = m->data[i*m->n_cols + j]; VECCHIO CODICE
			if(c == col) continue;
			res->data[r * res->n_cols + dst_c] = m->data[r * m->n_cols + c];
			dst_c++;
		}
	}
	return res;
}

mat* mat_remrow(const mat *m, unsigned int row)
{
	// remove the i-th row (start counting from zero)
	mat *res;
	unsigned int r, dst_r;
	if(!m){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
	if(m->n_rows <= 1){ SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }
	if(row >= m->n_rows){
//    	SLAP_FERROR(CANNOT_REMOVE_ROW, row, m->num_rows);
		SLAP_SET_ERR(SLAP_ERR_INDEX);
		return NULL;
	}
	res = mat_new(m->n_rows-1, m->n_cols);
	if(!res) return NULL;
//	for(i=0,k=0; i<m->n_rows; i++){
//		if(row != i){
//			for(j=0; j<m->n_cols; j++){
//				res->data[k*ret->n_cols + j] = m->data[i*ret->n_cols + j];
//			}
//			k++;
//		}
//	} VECCHIO CODICE
	dst_r = 0;
	for(r=0; r<m->n_rows; r++){
        if(r == row) continue;
		memcpy(&res->data[dst_r * res->n_cols], &m->data[r * m->n_cols], m->n_cols * sizeof(TYPE));
		dst_r++;
	}
	return res;
}



mat *mat_getcol(const mat *m, unsigned int col)
{
	// return matrix column
	mat *res;
	unsigned int j; // indice per la riga
	if(!m){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; } // errore: matrice input non inizializzata
	if(col >= m->n_cols){
//		SLAP_FERROR(CANNOT_GET_COLUMN, col, m->num_cols);
		SLAP_SET_ERR(SLAP_ERR_INDEX);
		return NULL;
	}
	res = mat_new(m->n_rows, 1); // vettore
	if(!res) return NULL;
//	for(j=0; j<res->n_rows; j++) res->data[j*res->n_cols] = m->data[j*m->n_cols+col];
	for(j=0; j<res->n_rows; j++) res->data[j] = m->data[j*m->n_cols+col]; // i dati sono contigui per i vettori, sia per vettori colonna che riga
	SLAP_SET_ERR(SLAP_OK);
	return res;
}

TYPE *mat_getcol_array(const mat *m, unsigned int col)
{
	// return column via array
	TYPE *res;
	unsigned int i;
	if(!m){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
	if(col >= m->n_cols){ SLAP_SET_ERR(SLAP_ERR_INDEX); return NULL; }
	res = (TYPE*)malloc(m->n_rows * sizeof(TYPE));
	if(!res){ SLAP_SET_ERR(SLAP_ERR_MEM); return NULL; } // errore: non riesce ad allocare la memoria
	for(i=0; i<m->n_rows; i++) res[i] = m->data[i*m->n_cols+col];
	SLAP_SET_ERR(SLAP_OK);
	return res;
}

mat *mat_getrow(const mat *m, unsigned int row)
{
	// return matrix row
	mat *res;
	if(!m){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
	if(row >= m->n_rows){
//		SLAP_FERROR(CANNOT_GET_ROW, row, m->num_rows);
		SLAP_SET_ERR(SLAP_ERR_INDEX);
		return NULL;
	}
	res = mat_new(1, m->n_cols);
	if(!res) return NULL;
	memcpy(res->data, &m->data[row*m->n_cols], m->n_cols * sizeof(TYPE)); // memcopy perche' le matrici sono row-major (non vale per get_col)
	SLAP_SET_ERR(SLAP_OK);
	return res;
}

TYPE *mat_getrow_array(const mat *m, unsigned int row)
{
	// return a row via array
	TYPE *res;
	if(!m){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
	if(row >= m->n_rows){ SLAP_SET_ERR(SLAP_ERR_INDEX); return NULL; }
	res = (TYPE*)malloc(m->n_cols * sizeof(TYPE));
	if(!res){ SLAP_SET_ERR(SLAP_ERR_MEM); return NULL; } // errore: non riesce ad allocare la memoria
	memcpy(res, &m->data[row*m->n_cols], m->n_cols * sizeof(TYPE));
	SLAP_SET_ERR(SLAP_OK);
	return res;
}


mat* mat_get_diag(const mat *m)
{
	// returns the diagonal of the matrix m as a column vector
	unsigned int N = MIN(m->n_rows,m->n_cols); // for non-square matrices
	mat *d = mat_new(N,1); // column vector
	unsigned int i;
	for(i=0; i<N; i++) d->data[i] = m->data[i*m->n_cols+i];
	return d;
}

mat* mat_new_diag(unsigned int n, TYPE data[])
{
	// create a square diagonal matrix
	unsigned int i;
	mat *m = mat_new(n,n); // square matrix
	for (i=0; i<n; i++) m->data[i * m->n_cols + i] = data[i];
	return m;
}



int mat_setcol(mat *m, unsigned int col, const mat *v)
{
	// set the 'col' column of matrix m with vector v
	unsigned int r;
	
    if(!m || !v){ SLAP_SET_ERR(SLAP_ERR_NULL); return 0; } // errore: null input
	if(col >= m->n_cols){ SLAP_SET_ERR(SLAP_ERR_INDEX); return 0; } // errore: indice errato
	if((v->n_rows * v->n_cols) != m->n_rows){ SLAP_SET_ERR(SLAP_ERR_DIM); return 0; } // errore: dimensioni errate
	for(r=0; r<m->n_rows; r++) m->data[r * m->n_cols + col] = v->data[r]; // for perche' le matrici sono row-major
	SLAP_SET_ERR(SLAP_OK);
	return 1;
}

int mat_setrow(mat *m, unsigned int row, const mat *v)
{
	// set the 'row' row of matrix m with vector v
	if(!m || !v){ SLAP_SET_ERR(SLAP_ERR_NULL); return 0; }
	if(row >= m->n_rows){ SLAP_SET_ERR(SLAP_ERR_INDEX); return 0; }
	if((v->n_rows * v->n_cols) != m->n_cols){ SLAP_SET_ERR(SLAP_ERR_DIM); return 0; }
	
	memcpy(&m->data[row * m->n_cols], v->data, m->n_cols * sizeof(TYPE));
	SLAP_SET_ERR(SLAP_OK);
	return 1;
}

int mat_swaprows(mat *m, unsigned int r1, unsigned int r2)
{
	// scambia la riga r1 con la riga r2 nella matrice m
	unsigned int c;
	TYPE *row1;
	TYPE *row2;
	
	if(!m){ SLAP_SET_ERR(SLAP_ERR_NULL); return 0; }
	if(r1 >= m->n_rows || r2 >= m->n_rows){ SLAP_SET_ERR(SLAP_ERR_INDEX); return 0; }
	if(r1 == r2){ SLAP_SET_ERR(SLAP_OK); return 1; } // non scambia, risparmiando calcoli
	
	row1 = &m->data[r1 * m->n_cols];
	row2 = &m->data[r2 * m->n_cols];
	for(c=0; c<m->n_cols; c++) SLAP_SWAP(row1[c], row2[c]);
	SLAP_SET_ERR(SLAP_OK);
	return 1;
}

int mat_swapcols(mat *m, unsigned int c1, unsigned int c2)
{
	// scambia la colonna c1 con la colonna c2 della matrice m
	unsigned int r;
	
	if(!m){ SLAP_SET_ERR(SLAP_ERR_NULL); return 0; }
	if(c1 >= m->n_cols || c2 >= m->n_cols){ SLAP_SET_ERR(SLAP_ERR_INDEX); return 0; }
	if(c1 == c2){ SLAP_SET_ERR(SLAP_OK); return 1; }
	
	for(r=0; r<m->n_rows; r++) SLAP_SWAP(m->data[r * m->n_cols + c1], m->data[r * m->n_cols + c2]);
	SLAP_SET_ERR(SLAP_OK);
	return 1;
}




mat* mat_cathor(unsigned int N, mat **marr) // NON VERIFICATO!!!!!!
{
	// concatenate matrices horizontally (same number of rows, aumented number of columns)
	mat *m;
	unsigned int i, j, k, offset;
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
	unsigned int lcol, i, j, k, offset;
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


mat *mat_hcat(const mat *m1, const mat *m2)
{
	// concatena le due matrici orizzontalmente
	/* mat_hcat(m1,m2) = [m1 m2] */
	mat *res;
	unsigned int r;
	if(!m1 || !m2){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
	if(m1->n_rows != m2->n_rows){ SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }
	res = mat_new(m1->n_rows, m1->n_cols + m2->n_cols); // rialloca la memoria per la nuova matrice
	if(!res) return NULL;
	for(r=0; r<res->n_rows; r++){
		memcpy(&res->data[r * res->n_cols], &m1->data[r * m1->n_cols], m1->n_cols * sizeof(TYPE));
		memcpy(&res->data[r * res->n_cols + m1->n_cols], &m2->data[r * m2->n_cols], m2->n_cols * sizeof(TYPE));
	}
	return res;
}

mat *mat_vcat(const mat *m1, const mat *m2)
{
	// concatena le due matrici verticalmente
	/* mat_vcat(m1,m2) = [m1]
	                     [m2] */
	mat *res;
	if(!m1 || !m2){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
	if(m1->n_cols != m2->n_cols){ SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }
    res = mat_new(m1->n_rows + m2->n_rows, m1->n_cols); // rialloca la memoria per la nuova matrice
	if(!res) return NULL;
	memcpy(res->data, m1->data, m1->n_rows*m1->n_cols * sizeof(TYPE));
	memcpy(&res->data[m1->n_rows*m1->n_cols], m2->data, m2->n_rows*m2->n_cols * sizeof(TYPE));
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
	Gaussian and Gauss-Jordan elimination (ANSI C89)
*/
#ifndef SLAP_GAUSS
#define SLAP_GAUSS



int mat_row_smul_r(mat *m, unsigned int row, TYPE num)
{
	unsigned int i;
	if(row >= m->n_rows){
//		SLAP_FERROR(CANNOT_ROW_MULTIPLY, row, m->num_rows);
		return 0;
	}
	for(i=0; i<m->n_cols; i++) m->data[row*m->n_cols+i] *= num;
	return 1;
}

int mat_col_smul_r(mat *m, unsigned int col, TYPE num)
{
	unsigned int i;
	if(col >= m->n_cols){
//		SLAP_FERROR(CANNOT_COL_MULTIPLY, row, m->num_rows);
		return 0;
	}
	for(i=0; i<m->n_rows; i++) m->data[i*m->n_cols+col] *= num;
	return 1;
}


int mat_row_addrow_r(mat *m, unsigned int where, unsigned int row, TYPE multiplier)
{
	unsigned int i = 0;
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
	unsigned int i;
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
SLAP_INLINE int mat_pivot_id(const mat *m, unsigned int col, unsigned int row)
{
	unsigned int i;
	for(i=row; i<m->n_rows; i++) if(fabs(m->data[i*m->n_cols+col]) > SLAP_ALMOST_ZERO) return i;
	return -1;
}

// Find the max element from the column "col" under the row "row"
// This is needed to pivot in Gauss-Jordan elimination
// Return the maximum pivot for numerical stability. If pivot is not found, return -1
int mat_pivot_maxid(const mat *m, unsigned int col, unsigned int row)
{
	unsigned int i;
	int maxi;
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
	unsigned int i=0, j=0, k;
	int pivot;
	while(j < r->n_cols && i < r->n_rows){
		// Find the pivot - the first non-zero entry in the first column of the matrix
		pivot = mat_pivot_maxid(r, j, i);
		if(pivot<0){ // All elements on the column are zeros
			j++; // Move to the next column without doing anything
			continue;
		}
		/* ATTENZIONE!!! si fa un cast da int a unsigned int (possibile overflow?) */
		if(pivot != (int)i) mat_row_swap_r(r, i, pivot); // We interchange rows moving the pivot to the first row that doesn't have already a pivot in place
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



// ----------------------------------------------------------------------------------------

mat *mat_ref(const mat *m)
{
	// eliminazione di Gauss -> Row Echelon Form
	mat *res;
	unsigned int lead_row, col, r, c, pivot_row;
	TYPE max_val, val, factor;
	
	res = mat_copy(m);
	if(!res) return NULL;
	
	lead_row = 0;
	for(col=0; col<res->n_cols && lead_row<res->n_rows; col++){
		/* Partial pivoting */
		pivot_row = lead_row;
		max_val = fabs(res->data[lead_row * res->n_cols + col]); // ATTENZIONE A FABS
		for(r=lead_row+1; r<res->n_rows; r++){
			val = fabs(res->data[r * res->n_cols + col]); // ATTENZIONE A FABS (non ritorna TYPE?)
			if(val > max_val){ max_val = val; pivot_row = r; } // prende il pivot nella riga in cui c'e' il valore massimo
		}
        if(max_val < SLAP_MIN_COEF) continue; // praticamente una riga nulla
		if(pivot_row != lead_row) mat_swaprows(res, lead_row, pivot_row);
        /* Eliminate entries below pivot */
		for(r=lead_row+1; r<res->n_rows; r++){
			factor = res->data[r * res->n_cols + col] / res->data[lead_row * res->n_cols + col];
			res->data[r * res->n_cols + col] = (TYPE)0.0;
			for(c=col+1; c<res->n_cols; c++){
				res->data[r * res->n_cols + c] -= factor * res->data[lead_row * res->n_cols + c];
			}
		}
		lead_row++;
	}
	
	SLAP_SET_ERR(SLAP_OK);
	return res;
}

mat *mat_rref(const mat *m)
{
	// vero Gauss-Jordan -> Reduced Row Echelon Form, 
	// con pivot normalizzati a 1 e zeri sia sopra che sotto
	// A CHE SERVE? dovrebbe tornare sempre una matrice identita'...
	mat *res;
	unsigned int lead_row, col, r, c, pivot_row;
	TYPE max_val, val, pivot_val, factor;
	
	res = mat_copy(m);
	if(!res) return NULL;
	
	lead_row = 0;
	for(col=0; col<res->n_cols && lead_row<res->n_rows; col++){
		pivot_row = lead_row;
		max_val = fabs(res->data[lead_row * res->n_cols + col]); // ATTENZIONE A FABS
		for(r=lead_row+1; r<res->n_rows; r++){
			val = fabs(res->data[r * res->n_cols + col]); // ATTENZIONE A FABS
			if(val > max_val){ max_val = val; pivot_row = r; }
		}
		if(max_val < SLAP_MIN_COEF) continue;
		if(pivot_row != lead_row) mat_swaprows(res, lead_row, pivot_row);
        /* Normalize pivot row */
		pivot_val = res->data[lead_row * res->n_cols + col];
		res->data[lead_row * res->n_cols + col] = (TYPE)1.0;
		for(c=col+1; c<res->n_cols; c++) res->data[lead_row * res->n_cols + c] /= pivot_val;
        /* Eliminate entries both above and below pivot */
		for(r=0; r<res->n_rows; r++){
			if(r == lead_row) continue;
			factor = res->data[r * res->n_cols + col];
			if(fabs(factor) < SLAP_ALMOST_ZERO) continue; // ATTENZIONE A FABS
			res->data[r * res->n_cols + col] = (TYPE)0.0;
			for(c=col+1; c<res->n_cols; c++){
				res->data[r * res->n_cols + c] -= factor * res->data[lead_row * res->n_cols + c];
			}
		}
		lead_row++;
	}
	
	SLAP_SET_ERR(SLAP_OK);
	return res;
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
	unsigned int i;
	if(m->n_rows != m->n_cols){ /* SLAP_ERROR(CANNOT_SET_DIAG, value); */ return 0; }
	for(i=0; i<m->n_rows; i++) m->data[i*m->n_cols+i] = value;
	return 1;
}


int mat_absmaxr(const mat *m, unsigned int k)
{
	// Finds the id of the max on the column (starting from k -> num_rows)
	unsigned int i;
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
	mat_lup *lu;
	unsigned int n, i, j, k, pivot_row;
	TYPE max_val, val, factor;
	if(!m){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
	if(m->n_rows != m->n_cols){
//		SLAP_ERROR(CANNOT_LU_MATRIX_SQUARE, m->num_rows, m-> num_cols);
		SLAP_SET_ERR(SLAP_ERR_DIM);
		return NULL;
	}
	
	n = m->n_rows;
	lu = (mat_lup *)malloc(sizeof(mat_lup));
	if(!lu){ SLAP_SET_ERR(SLAP_ERR_MEM); return NULL; }
	
	lu->L = mat_eye(m->n_rows); // mat_new(m->n_rows, m->n_rows); ?? tanto e' sempre quadrata...
	lu->U = mat_copy(m);
	lu->P = mat_eye(m->n_rows);
	lu->num_permutations = 0;
	if(!lu->L || !lu->U || !lu->P){ mat_lup_free(lu); return NULL; }
	
	for(k=0; k<m->n_cols; k++){
		/* Partial pivoting */
		// Retrieves the row with the biggest element for column (k)
		pivot_row = k;
		max_val = fabs(lu->U->data[k * n + k]); // ATTENZIONE A FABS
		for(i=k+1; i<m->n_rows; i++){
			val = fabs(lu->U->data[i * n + k]); // ATTENZIONE A FABS
			if(val > max_val){ max_val = val; pivot_row = i; }
		}
		if(max_val < SLAP_ALMOST_ZERO){ // evita la divisione per zero
//			SLAP_ERROR(CANNOT_LU_MATRIX_DEGENERATE); // MOSTRARE ANCHE LA RIGA E COLONNA CHE HA FALLITO??
			mat_lup_free(lu); // Evita il memory leak liberando la memoria prima di uscire
			SLAP_SET_ERR(SLAP_ERR_SINGULAR); // errore: divisione per zero
			return NULL;
		}
		if(pivot_row != k){
			// Pivots LU and P accordingly to the rule
			mat_swaprows(lu->U, k, pivot_row);
			mat_swaprows(lu->P, k, pivot_row);
			for(j=0; j<k; j++) SLAP_SWAP(lu->L->data[k*m->n_rows+j], lu->L->data[pivot_row*m->n_rows+j]); /* Swap already computed columns of L */
			lu->num_permutations++; // Keep the number of permutations to easily calculate the determinant sign afterwards
		}
		for(i=k+1; i<m->n_rows; i++){
			factor = lu->U->data[i*m->n_rows+k] / lu->U->data[k*m->n_rows+k];
			lu->L->data[i*m->n_rows+k] = factor;
			lu->U->data[i*m->n_rows+k] = (TYPE)0.0;
			for(j=k+1; j<m->n_rows; j++) lu->U->data[i*m->n_rows+j] -= factor * lu->U->data[k*m->n_rows+j];
		}
	}
//	mat_setdiag(L, 1.0); // set the diagonal to 1.0
	SLAP_SET_ERR(SLAP_OK);
	return lu;
}

mat *mat_solve_lup(const mat_lup *lu, const mat *b)
{
	// dovrebbe sostituire la funzione solve_lu e funzioni ausiliarie
	mat *pb, *y, *x;
	unsigned int n, i, j;
	TYPE sum;
	
	if(!lu || !b){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
	n = lu->U->n_rows;
	if(b->n_rows != n || b->n_cols != 1){ SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }
	
	pb = mat_mul(lu->P, b);
	y = mat_new(n, 1);
	x = mat_new(n, 1);
	if(!pb || !y || !x){ mat_free(pb); mat_free(y); mat_free(x); return NULL; }
	
	/* Forward substitution: L * y = P * b (L has unit diagonal) */
	for(i=0; i<n; i++){
		sum = pb->data[i];
		for(j=0; j<i; j++) sum -= lu->L->data[i*n+j] * y->data[j];
		y->data[i] = sum;
	}
	
	/* Backward substitution: U * x = y */
	for(i=n; i-->0; ) {
		sum = y->data[i];
		for(j=i+1; j<n; j++) sum -= lu->U->data[i*n+j] * x->data[j];
		x->data[i] = sum / lu->U->data[i*n+i];
    }
    
	mat_free(pb);
	mat_free(y);
	SLAP_SET_ERR(SLAP_OK);
	return x;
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
	unsigned int i, j;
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
	unsigned int i = U->n_cols, j;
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
	QR decomposition via Modified Gram-Schmidt
*/
#ifndef SLAP_QR
#define SLAP_QR



typedef struct _mat_qr {
	mat *Q;
	mat *R;
} mat_qr;


mat_qr* mat_qr_new(void)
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
	mat_qr *qr;
	unsigned int i, j, k;
	unsigned int rows;
	unsigned int cols;
	TYPE norm_sq, norm, dot_product;
	
	if(!m){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
	if(m->n_cols == 0 || m->n_rows == 0) return NULL; // Controlli di sicurezza di base ????
	if(m->n_rows < m->n_cols){ SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }
	
	rows = m->n_rows;
	cols = m->n_cols;
	
	qr = (mat_qr *)malloc(sizeof(mat_qr));
	if(!qr){ SLAP_SET_ERR(SLAP_ERR_MEM); return NULL; }
	
	qr->Q = mat_copy(m); // Q inizia come una copia speculare di A (m) e verra' modificata "in-place"
	// R e' una matrice triangolare superiore.
	// Nota: idealmente R per una decomposizione "thin" e' di dimensioni (n_cols x n_cols).
	// Mantengo le dimensioni originali per non rompere il resto del tuo codice.
	qr->R = mat_new(m->n_rows, m->n_cols); // mat_new(cols, cols) ???
	if(!qr->Q || !qr->R){ mat_qr_free(qr); return NULL; }
	
	// Modified Gram-Schmidt (MGS) Algorithm
	// (in-place on Q, zero inner allocations)
	/* Il passaggio dalla versione Gram-Schmidt Classica (CGS) alla Gram-Schmidt Modificata (MGS)
	consiste in una sottile differenza matematica . Nel metodo Classico, calcoli tutte le proiezioni
	rispetto ai vettori originali. Nel metodo Modificato, aggiorni i vettori in place mano a mano che
	trovi le basi ortogonali, riducendo immensamente l'errore di arrotondamento (cancellazione numerica). */
	for(k=0; k<cols; k++){
		// 1. Calcolo della norma L2 della colonna k-esima di Q
		norm_sq = (TYPE)0.0;
		for(i=0; i<rows; i++) {
			TYPE v = qr->Q->data[i*cols+k];
			norm_sq += v * v;
		}
		norm = sqrt(norm_sq); // ATTENZIONE: sqrt non ritorna TYPE

		// Prevenzione della divisione per zero in caso di matrici singolari/dipendenti
		if(norm < SLAP_MIN_COEF){
			mat_qr_free(qr);
			SLAP_SET_ERR(SLAP_ERR_SINGULAR);
			return NULL;
		}
		
		qr->R->data[k*cols+k] = norm; // R_{k,k} = ||q_k||
		if(norm < SLAP_ALMOST_ZERO){
			// Se la colonna e' un vettore nullo, evitiamo NaN e saltiamo la normalizzazione
			norm = 1.0; // QUESTO CONTROLLO PENSO SIA SBAGLIATO e comunque anche inutile, perche' gia' lo facciamo prima
		}else{
			// 2. Normalizzazione della colonna k-esima di Q: q_k = v_k / ||v_k||
			for(i=0; i<rows; i++) qr->Q->data[i*cols+k] /= norm;
		}

		// 3. Ortogonalizzazione di tutte le colonne successive j contro la colonna ortogonale k
		for(j=k+1; j<cols; j++){
			dot_product = (TYPE)0.0;
			
			// Prodotto scalare: R_{k,j} = q_k^T * v_j
			for(i=0; i<rows; i++) dot_product += qr->Q->data[i*cols+k] * qr->Q->data[i*cols+j];
			qr->R->data[k*cols+j] = dot_product;

			// Sottrazione della proiezione: v_j = v_j - R_{k,j} * q_k
			for(i=0; i<rows; i++) qr->Q->data[i*cols+j] -= dot_product * qr->Q->data[i*cols+k];
		}
	}
	
	SLAP_SET_ERR(SLAP_OK);
	return qr;
}
/*
- Zero Allocazioni all'interno del ciclo: La tua versione originale chiamava mat_getcol, mat_transpose, e mat_mul decine o centinaia di volte. Sotto al cofano, il C invocava malloc e free a ripetizione, operazione lentissima e prona alla frammentazione della memoria. Qui allochiamo solo Q e R in partenza: zero malloc nascoste nel core loop.
- Accesso diretto in Memoria (Pointer Math): Accedendo ai valori con Q->data[i * cols + j], facciamo calcoli scalari purissimi. Il compilatore (anche quelli vecchi per MS-DOS) riesce a ottimizzare o vettorizzare questi cicli nativamente (se compili con -O2 o -O3 in GCC).
- Stabilita' (MGS): Noterai che l'indice j parte da k + 1 (guarda avanti) e modifichiamo direttamente Q per sottrarre le componenti. Questo e' l'algoritmo Modified Gram-Schmidt, che preserva l'ortogonalita' della matrice $Q$ molto meglio rispetto alla versione in cui k va da 0 a j.
- Gestione dello zero: Ho aggiunto un controllo if (l2norm < SLAP_MIN_COEF). Senza questo, se calcoli il QR di una matrice non a rango massimo (con vettori linearmente dipendenti), divideresti per zero ottenendo NaN in tutta la matrice.
*/


mat *mat_solve_qr(const mat_qr *qr, const mat *b)
{
	mat *x;
	TYPE *qtb;
	unsigned int rows, cols, i, j;
	TYPE sum;
	
	if(!qr || !b){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
	
	rows = qr->Q->n_rows;
	cols = qr->Q->n_cols;
	if(b->n_rows != rows || b->n_cols != 1){ SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }
	
	x = mat_new(cols, 1);
	qtb = (TYPE *)malloc(cols * sizeof(TYPE));
	if(!x || !qtb){
		mat_free(x);
		free(qtb);
		SLAP_SET_ERR(SLAP_ERR_MEM);
		return NULL;
	}
	
	/* Compute Q^T * b directly without transposing Q */
	for(j=0; j<cols; j++){
		sum = (TYPE)0.0;
		for(i=0; i<rows; i++) sum += qr->Q->data[i * cols + j] * b->data[i];
		qtb[j] = sum;
	}
	
	/* Backward substitution: R * x = Q^T * b */
	for(i=cols; i-->0; ){
		sum = qtb[i];
		for(j=i+1; j<cols; j++) sum -= qr->R->data[i * cols + j] * x->data[j];
		x->data[i] = sum / qr->R->data[i * cols + i];
	}
	
	free(qtb);
	SLAP_SET_ERR(SLAP_OK);
	return x;
}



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
// --- BEGIN: Cholesky.h ---
/*
	Cholesky factorization (decomposition)
	
	A = L * L^T
		A : symmetric positive-definite (SPD) square matrix
		L : lower triangular matrix with strictly positive diagonal entries
*/
#ifndef SLAP_CHOLESKY
#define SLAP_CHOLESKY


/*
 * Calcola la fattorizzazione di Cholesky A = L * L^T
 * utilizzando l'algoritmo di Cholesky-Banachiewicz (per righe).
 * Restituisce NULL e imposta slap_errno se A non e' quadrata,
 * non e' simmetrica oppure non e' definita positiva.
 */
mat* mat_chol_solve(const mat *A)
{
	mat *L; // matrice triangolare inferiore (output)
	unsigned int n, i, j, k;
	TYPE sum, diag_val, aij, aji, tol;

	if(!A){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
	if(A->n_rows != A->n_cols){ SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }

	n = A->n_rows;

	/* 1. Verifica preliminare di simmetria: A_{i,j} == A_{j,i}
	 * Tolleranza scalata sulla grandezza degli elementi per gestire
	 * matrici con ordini di grandezza elevati (es. A = B^T * B). */
	for(i=0; i<n; i++) {
		for(j=i+1; j<n; j++) {
			aij = A->data[i * n + j];
			aji = A->data[j * n + i];
			tol = SLAP_MIN_COEF * ((TYPE)1.0 + SLAP_FABS(aij) + SLAP_FABS(aji));
			if(SLAP_FABS(aij - aji) > tol){ SLAP_SET_ERR(SLAP_ERR_NOT_SPD); return NULL; }
		}
	}
	
	/* mat_new usa calloc: la parte triangolare superiore e' gia' a 0.0 */
	L = mat_new(n, n);
	if(!L){ return NULL; }
	
	/* 2. Ciclo principale per righe (cache-friendly in row-major) */
	for(i=0; i<n; i++){
		/* 2a. Calcolo degli elementi sottodiagonali L_{i,j} con j < i */
		for(j=0; j<i; j++){
			sum = (TYPE)0.0;
			/* Entrambi gli accessi scorrono contiguamente sulle righe i e j */
			for(k=0; k<j; k++) sum += L->data[i * n + k] * L->data[j * n + k];
			L->data[i * n + j] = (A->data[i * n + j] - sum) / L->data[j * n + j];
		}
		/* 2b. Calcolo dell'elemento diagonale L_{i,i} */
		sum = (TYPE)0.0;
		for (k = 0; k < i; k++) {
			TYPE lik = L->data[i * n + k];
			sum += lik * lik;
		}
		diag_val = A->data[i * n + i] - sum;
		/* Se diag_val <= 0, la matrice non e' definita positiva */
		if (diag_val <= SLAP_MIN_COEF) {
			mat_free(L);
			SLAP_SET_ERR(SLAP_ERR_NOT_SPD);
			return NULL;
		}
		L->data[i * n + i] = SLAP_SQRT(diag_val);
	}
	
	SLAP_SET_ERR(SLAP_OK);
	return L;
}


/*
 * Risolve il sistema lineare A * x = b sfruttando A = L * L^T.
 */
mat* mat_solve_chol(const mat *L, const mat *b)
{
	mat *x;
	TYPE *y;
	unsigned int n, i, j;
	TYPE sum;

	if(!L || !b){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }

	n = L->n_rows;
	if (L->n_cols != n || b->n_rows != n || b->n_cols != 1) {
		SLAP_SET_ERR(SLAP_ERR_DIM);
		return NULL;
	}

	x = mat_new(n, 1);
	y = (TYPE *)malloc(n * sizeof(TYPE));
	if (!x || !y) {
		mat_free(x);
		free(y);
		SLAP_SET_ERR(SLAP_ERR_MEM);
		return NULL;
	}

	/* 1. Sostituzione in avanti: L * y = b */
	for (i = 0; i < n; i++) {
		sum = b->data[i];
		for (j=0; j<i; j++) sum -= L->data[i * n + j] * y[j];
		y[i] = sum / L->data[i * n + i];
	}

	/* 2. Sostituzione all'indietro: L^T * x = y
	 * Si accede a (L^T)_{i,j} = L_{j,i} senza allocare la trasposta */
	for (i = n; i-- > 0; ) {
		sum = y[i];
		for (j = i + 1; j < n; j++) sum -= L->data[j * n + i] * x->data[j];
		x->data[i] = sum / L->data[i * n + i];
	}

	free(y);
	SLAP_SET_ERR(SLAP_OK);
	return x;
}





#endif /* SLAP_CHOLESKY */
// --- END: Cholesky.h ---
// --- BEGIN: conjgrad.h ---
/*
	Conjugate gradient solver
*/
#ifndef SLAP_CONJ_GRAD
#define SLAP_CONJ_GRAD

SLAP_INLINE TYPE first_member(mat *m){ return m->data[0]; }


mat* mat_conjgrad(const mat *A, const mat *b)
{
	/* * Risolve il sistema lineare Ax = b usando il Gradiente Coniugato.
	 * A deve essere Simmetrica e Definita Positiva.
	 * x e' il vettore "initial guess" (di solito inizializzato a zero) e 
	 * conterra' il risultato finale.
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
//	mat *Ax = mat_mul(A, x); // x e' zero. Quindi fa O(n^2) moltiplicazioni per zero e un'allocazione superflua
//	for(i = 0; i < n; i++) {
//		rv->data[i] = b->data[i] - Ax->data[i];
//		p->data[i] = rv->data[i]; // All'inizio, la direzione p_0 e' uguale al residuo r_0
//	}
//	mat_free(Ax); // Liberiamo subito Ax, non ci serve più
	memcpy(rv->data, b->data, n*sizeof(TYPE));
	memcpy(p->data,  b->data, n*sizeof(TYPE));
	
	r_dot_r = mat_dot(rv, rv); // Calcoliamo il prodotto scalare r^T * r iniziale
	
	if (norm_b == 0.0) norm_b = 1.0; // Evita divisioni per zero
	
	// CICLO PRINCIPALE
	for(k=0; k<max_iter; k++){
		
		if (sqrt(r_dot_r) / norm_b < SLAP_MIN_COEF) break; // Condizione di uscita: il residuo e' abbastanza vicino a zero?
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
		
		
		if (fabs(p_Ap_dot) < SLAP_ALMOST_ZERO) break; // Sicurezza per evitare divisioni per zero se la matrice e' malcondizionata
		alpha = r_dot_r / p_Ap_dot; // alpha = (r^T * r) / (p^T * A * p)
		
		// AGGIORNAMENTO VETTORIALE INLINE
		// Sostituisce mat_add, mat_sub, mat_scale risparmiando 4 allocazioni a ciclo!
		for(i = 0; i < n; i++) {
			x ->data[i] += alpha * p->data[i];  // x_{k+1} = x_k + alpha * p_k
			rv->data[i] -= alpha * Ap->data[i]; // r_{k+1} = r_k - alpha * A * p_k
		}
		r_dot_r_new = mat_dot(rv, rv); // r_{k+1}^T * r_{k+1}
		/* conviene spostare il controllo di convergenza subito dopo r_dot_r_new = mat_dot(rv, rv); 
		per uscire prima di aggiornare beta e p quando il residuo e' gia' sotto soglia.*/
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
// --- BEGIN: SVD.h ---
/*
	Thin Singular Value Decomposition (SVD) via One-Sided Jacobi (Hestenes)
	
	A = U * diag(S) * V^T
		A : m x n matrix
		U : m x k matrix with orthonormal columns (k = min(m, n))
		S : k x 1 column vector of non-negative singular values (sorted descending)
		V : n x k matrix with orthonormal columns
*/
#ifndef SLAP_SVD
#define SLAP_SVD

#define SLAP_SVD_MAX_SWEEPS 64


typedef struct _mat_svd {
	mat *U;
	mat *S;
	mat *V;
} mat_svd;


void mat_svd_free(mat_svd *svd)
{
	if(svd){
		if (svd->U) mat_free(svd->U);
		if (svd->S) mat_free(svd->S);
		if (svd->V) mat_free(svd->V);
		free(svd);
	}
}


/*
 * Funzione ausiliaria interna: calcola la norma L2 di un array contiguo.
 * Usa lo scaling per il massimo elemento per evitare overflow/underflow.
   QUESTO DOVREI AVERLO GIA' IMPLEMENTATO IN BASICOPS
 */
static TYPE slap_vec_norm2_(const TYPE *v, unsigned int len)
{
	unsigned int i;
	TYPE scale = (TYPE)0.0;
	TYPE sum = (TYPE)0.0;
	TYPE abs_val, ratio;

	for(i=0; i<len; i++){
		abs_val = SLAP_FABS(v[i]);
		if (abs_val > scale) scale = abs_val;
	}
	if(scale == (TYPE)0.0) return (TYPE)0.0;

	for(i=0; i<len; i++){
		ratio = v[i] / scale;
		sum += ratio * ratio;
	}
	return scale * SLAP_SQRT(sum);
}


/*
 * Funzione ausiliaria interna: completa le righe nulle di Wt (dim: cols x rows,
 * con rows >= cols) costruendo versori ortogonali alle righe 0..start_row-1.
 * Garantisce che U^T * U = I anche per matrici singolari o nulle.
 */
static void slap_svd_complete_basis_(mat *Wt, unsigned int start_row)
{
	unsigned int cols = Wt->n_rows;
	unsigned int rows = Wt->n_cols;
	unsigned int j, c, pass, p, i;
	TYPE *w, *up, dot, norm;

	for(j=start_row; j<cols; j++){
		w = &Wt->data[j * rows];

		for(c=0; c<rows; c++){
			/* Inizializza w con il c-esimo versore canonico e_c */
			for(i=0; i<rows; i++) w[i] = (i == c) ? (TYPE)1.0 : (TYPE)0.0;

			/* Doppia ortogonalizzazione di Gram-Schmidt rispetto alle righe precedenti */
			for(pass=0; pass<2; pass++){
				for(p=0; p<j; p++){
					up = &Wt->data[p * rows];
					dot = (TYPE)0.0;
					for(i=0; i<rows; i++) dot += up[i] * w[i];
					for(i=0; i<rows; i++) w[i] -= dot * up[i];
				}
			}

			norm = slap_vec_norm2_(w, rows);
			if (norm > (TYPE)0.1) {
				for (i = 0; i < rows; i++) w[i] /= norm;
				break;
			}
		}
	}
}


/*
 * Calcola la Thin SVD di A: A = U * diag(S) * V^T.
 */
mat_svd* mat_svd_solve(const mat *A)
{
	mat_svd *svd;
	mat *Wt, *Vt;
	unsigned int m, n, rows, cols, k;
	unsigned int sweep, p, q, r, max_idx, zero_start;
	short transposed, converged;
	TYPE *wp, *wq, *vp, *vq;
	TYPE alpha, beta, gamma, zeta, t, c, s, tmp, norm, tol;

	if(!A){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
	if(A->n_rows == 0 || A->n_cols == 0){ SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }

	m = A->n_rows;
	n = A->n_cols;
	k = MIN(m, n);

	/* Se m < n lavoriamo su A^T in modo da avere sempre rows >= cols */
	if(m >= n) {
		rows = m;
		cols = n;
		transposed = 0;
	}else{
		rows = n;
		cols = m;
		transposed = 1;
	}

	/* Wt (cols x rows): ogni riga contiene una colonna della matrice di lavoro */
	Wt = mat_new(cols, rows);
	Vt = mat_eye(cols);
	if (!Wt || !Vt) {
		mat_free(Wt);
		mat_free(Vt);
		return NULL;
	}

	if (!transposed) {
		for (p = 0; p < cols; p++) {
			for (r = 0; r < rows; r++) {
				Wt->data[p * rows + r] = A->data[r * cols + p];
			}
		}
	} else {
		/* A e' m x n = cols x rows: le righe di A sono gia' le colonne di A^T */
		memcpy(Wt->data, A->data, cols * rows * sizeof(TYPE));
	}

	/* Tolleranza di ortogonalita' coerente con la precisione di TYPE */
	tol = SLAP_MIN_COEF * (TYPE)0.01;

	/* 1. Sweep di Jacobi a un lato (Hestenes) */
	converged = 0;
	for (sweep = 0; sweep < SLAP_SVD_MAX_SWEEPS; sweep++) {
		converged = 1;

		for (p = 0; p < cols - 1; p++) {
			for (q = p + 1; q < cols; q++) {
				wp = &Wt->data[p * rows];
				wq = &Wt->data[q * rows];

				alpha = (TYPE)0.0;
				beta  = (TYPE)0.0;
				gamma = (TYPE)0.0;

				/* Scansioni contigue in memoria (cache-friendly in row-major) */
				for (r = 0; r < rows; r++) {
					alpha += wp[r] * wp[r];
					beta  += wq[r] * wq[r];
					gamma += wp[r] * wq[r];
				}

				if (alpha == (TYPE)0.0 || beta == (TYPE)0.0) continue;

				/* Verifica ortogonalita' tra le colonne p e q */
				if (SLAP_FABS(gamma) <= tol * SLAP_SQRT(alpha) * SLAP_SQRT(beta)) {
					continue;
				}

				converged = 0;

				/* Calcolo stabile dell'angolo di rotazione di Jacobi */
				zeta = (beta - alpha) / ((TYPE)2.0 * gamma);
				if (zeta >= (TYPE)0.0) {
					t = (TYPE)1.0 / (zeta + SLAP_SQRT((TYPE)1.0 + zeta * zeta));
				} else {
					t = (TYPE)-1.0 / (-zeta + SLAP_SQRT((TYPE)1.0 + zeta * zeta));
				}

				c = (TYPE)1.0 / SLAP_SQRT((TYPE)1.0 + t * t);
				s = c * t;

				/* Rotazione su Wt */
				for (r = 0; r < rows; r++) {
					tmp   = wp[r];
					wp[r] = c * tmp - s * wq[r];
					wq[r] = s * tmp + c * wq[r];
				}

				/* Accumulo della rotazione su Vt */
				vp = &Vt->data[p * cols];
				vq = &Vt->data[q * cols];
				for (r = 0; r < cols; r++) {
					tmp   = vp[r];
					vp[r] = c * tmp - s * vq[r];
					vq[r] = s * tmp + c * vq[r];
				}
			}
		}

		if (converged) break;
	}

	if (!converged) {
		mat_free(Wt);
		mat_free(Vt);
		SLAP_SET_ERR(SLAP_ERR_CONVERGENCE);
		return NULL;
	}

	svd = (mat_svd *)malloc(sizeof(mat_svd));
	if (!svd) {
		mat_free(Wt);
		mat_free(Vt);
		SLAP_SET_ERR(SLAP_ERR_MEM);
		return NULL;
	}
	svd->U = NULL;
	svd->V = NULL;
	svd->S = mat_new(k, 1);
	if (!svd->S) {
		mat_free(Wt);
		mat_free(Vt);
		mat_svd_free(svd);
		return NULL;
	}

	/* 2. Estrazione valori singolari e normalizzazione delle righe di Wt */
	for (p = 0; p < cols; p++) {
		wp = &Wt->data[p * rows];
		norm = slap_vec_norm2_(wp, rows);
		svd->S->data[p] = norm;

		if (norm > SLAP_ALMOST_ZERO) {
			for (r = 0; r < rows; r++) wp[r] /= norm;
		} else {
			svd->S->data[p] = (TYPE)0.0;
			for (r = 0; r < rows; r++) wp[r] = (TYPE)0.0;
		}
	}

	/* 3. Ordinamento decrescente dei valori singolari (selection sort) */
	for (p = 0; p < cols - 1; p++) {
		max_idx = p;
		for (q = p + 1; q < cols; q++) {
			if (svd->S->data[q] > svd->S->data[max_idx]) {
				max_idx = q;
			}
		}
		if (max_idx != p) {
			SLAP_SWAP(svd->S->data[p], svd->S->data[max_idx]);
			mat_swaprows(Wt, p, max_idx);
			mat_swaprows(Vt, p, max_idx);
		}
	}

	/* 4. Completamento base ortonormale per eventuali valori singolari nulli */
	zero_start = cols;
	for (p = 0; p < cols; p++) {
		if (svd->S->data[p] == (TYPE)0.0) {
			zero_start = p;
			break;
		}
	}
	if (zero_start < cols) {
		slap_svd_complete_basis_(Wt, zero_start);
	}

	/* 5. Costruzione di U e V con orientamento corretto */
	if (!transposed) {
		svd->U = mat_transpose(Wt); /* m x n */
		svd->V = mat_transpose(Vt); /* n x n */
	} else {
		/* A^T = W * S * V^T  ==>  A = V * S * W^T */
		svd->U = mat_transpose(Vt); /* m x m */
		svd->V = mat_transpose(Wt); /* n x m */
	}

	mat_free(Wt);
	mat_free(Vt);

	if (!svd->U || !svd->V) {
		mat_svd_free(svd);
		return NULL;
	}

	SLAP_SET_ERR(SLAP_OK);
	return svd;
}


/*
 * Calcola la soglia automatica di troncamento per valori singolari trascurabili:
 * tol = max(m, n) * sigma_0 * eps.
 */
static TYPE slap_svd_default_tol_(const mat_svd *svd)
{
	unsigned int max_dim;
	TYPE eps;

	max_dim = MAX(svd->U->n_rows, svd->V->n_rows);
	eps = SLAP_MIN_COEF * (TYPE)0.01;
	return (TYPE)max_dim * svd->S->data[0] * eps;
}


/*
 * Restituisce il rango numerico di A a partire dalla sua SVD.
 * Se tol <= 0, usa la soglia automatica di default.
 */
unsigned int mat_svd_rank(const mat_svd *svd, TYPE tol)
{
	unsigned int i, rank = 0;
	TYPE thresh;

	if (!svd || !svd->S || !svd->U || !svd->V) {
		SLAP_SET_ERR(SLAP_ERR_NULL);
		return 0;
	}

	thresh = (tol > (TYPE)0.0) ? tol : slap_svd_default_tol_(svd);
	for (i = 0; i < svd->S->n_rows; i++) {
		if (svd->S->data[i] > thresh) rank++;
	}

	SLAP_SET_ERR(SLAP_OK);
	return rank;
}


/*
 * Risolve A * x = b nel senso dei minimi quadrati a norma minima
 * usando la SVD troncata: x = V * Sigma^+ * U^T * b.
 * Se tol <= 0, usa la soglia automatica di default.
 */
mat* mat_solve_svd(const mat_svd *svd, const mat *b, TYPE tol)
{
	mat *x;
	TYPE *utb;
	unsigned int m, n, k, i, j;
	TYPE thresh, sum, coeff;

	if (!svd || !svd->U || !svd->S || !svd->V || !b) {
		SLAP_SET_ERR(SLAP_ERR_NULL);
		return NULL;
	}

	m = svd->U->n_rows;
	n = svd->V->n_rows;
	k = svd->S->n_rows;

	if (b->n_rows != m || b->n_cols != 1) {
		SLAP_SET_ERR(SLAP_ERR_DIM);
		return NULL;
	}

	x   = mat_new(n, 1);
	utb = (TYPE *)malloc(k * sizeof(TYPE));
	if (!x || !utb) {
		mat_free(x);
		free(utb);
		SLAP_SET_ERR(SLAP_ERR_MEM);
		return NULL;
	}

	thresh = (tol > (TYPE)0.0) ? tol : slap_svd_default_tol_(svd);

	/* 1. Calcola y = Sigma^+ * (U^T * b) */
	for (j = 0; j < k; j++) {
		if (svd->S->data[j] > thresh) {
			sum = (TYPE)0.0;
			for (i = 0; i < m; i++) {
				sum += svd->U->data[i * k + j] * b->data[i];
			}
			utb[j] = sum / svd->S->data[j];
		} else {
			utb[j] = (TYPE)0.0;
		}
	}

	/* 2. Calcola x = V * y */
	for (i = 0; i < n; i++) {
		sum = (TYPE)0.0;
		for (j = 0; j < k; j++) {
			coeff = utb[j];
			if (coeff != (TYPE)0.0) {
				sum += svd->V->data[i * k + j] * coeff;
			}
		}
		x->data[i] = sum;
	}

	free(utb);
	SLAP_SET_ERR(SLAP_OK);
	return x;
}


/*
 * Calcola la pseudoinversa di Moore-Penrose A^+ = V * Sigma^+ * U^T.
 * Se tol <= 0, usa la soglia automatica di default.
 */
mat* mat_pinv(const mat *A, TYPE tol)
{
	mat_svd *svd;
	mat *pinv;
	unsigned int m, n, k, r, c, j;
	TYPE thresh, inv_s, sum;

	svd = mat_svd_solve(A);
	if (!svd) return NULL;

	m = svd->U->n_rows;
	n = svd->V->n_rows;
	k = svd->S->n_rows;

	pinv = mat_new(n, m);
	if (!pinv) {
		mat_svd_free(svd);
		return NULL;
	}

	thresh = (tol > (TYPE)0.0) ? tol : slap_svd_default_tol_(svd);

	/* (A^+)_{r, c} = sum_{j: sigma_j > tol} V_{r, j} * (1 / sigma_j) * U_{c, j} */
	for (j = 0; j < k; j++) {
		if (svd->S->data[j] <= thresh) continue;
		inv_s = (TYPE)1.0 / svd->S->data[j];

		for (r = 0; r < n; r++) {
			sum = svd->V->data[r * k + j] * inv_s;
			for (c = 0; c < m; c++) {
				pinv->data[r * m + c] += sum * svd->U->data[c * k + j];
			}
		}
	}

	mat_svd_free(svd);
	SLAP_SET_ERR(SLAP_OK);
	return pinv;
}


#endif /* SLAP_SVD */
// --- END: SVD.h ---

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
	unsigned int r, c, i;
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
	unsigned int i;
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



/*
 * Calcola det(A) = (prod_i L_{i,i})^2 in tempo O(n) a partire dalla decomposizione di Cholesky
 */
TYPE mat_det_Chol(const mat *m)
{
	unsigned int n, i;
	TYPE prod = (TYPE)1.0;
	mat *L;

	if(!m){ SLAP_SET_ERR(SLAP_ERR_NULL); return (TYPE)0.0; }
	L = mat_chol_solve(m);
	if(!L){ SLAP_SET_ERR(SLAP_ERR_NULL); return (TYPE)0.0; } // forse ridondante come controllo...

	n = L->n_rows;
	for(i=0; i<n; i++) prod *= L->data[i * n + i]; // prodotto degli elementi della diagonale

	SLAP_SET_ERR(SLAP_OK);
	return prod * prod;
}


// --- END: det.h ---
// --- BEGIN: inv.h ---


mat *mat_inv(const mat *m)
{
	// inverse of matrix m
	// evaluated with LUp decomposition
	mat_lup *lu;
	mat *inv; // inverse (result)
	TYPE *y, *x;
	unsigned int n, col, i, j;
	TYPE sum;
	
	lu = mat_lup_solve(m);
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
	
	lu = mat_lup_solve(m);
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
	if((mat_size(u) != 3) || (mat_size(v) != 3)) return NULL; // not big enough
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


mat* eigen_qr(const mat *m, TYPE tolerance, unsigned int max_iter)
{
	/* l'algoritmo QR base senza shift funziona bene per matrici simmetriche 
	(autovalori reali), ma su matrici generiche con autovalori complessi coniugati 
	(come una matrice di rotazione) gli elementi sottodiagonali oscillano senza mai andare a zero, 
	consumando sempre tutte le max_iter iterazioni. 
	Tienilo a mente nei test finché non aggiungerai la riduzione di Hessenberg e lo shift di Wilkinson. */
	mat *A, *diag;
	mat_qr *qr;
	unsigned int i, r, c;
	short converged;
	
	if(m->n_rows != m->n_cols) {
		return NULL; // ERROR!! not square matrix
	}
	
	A = mat_copy(m);
	
	for(i=0; i<max_iter; i++){
		qr = mat_qr_solve(A);
		if(!qr) return NULL; // MI SA CHE DA PROBLEMI DI GESTIONE DELLA MEMORIA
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
	diag = mat_get_diag(A);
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




TYPE eigen_power_method(const mat *A, mat *eigenvec_out, TYPE tolerance, unsigned int max_iter) 
{
	/* * Trova l'autovalore dominante e il suo autovettore.
	 * A: Matrice quadrata
	 * eigenvec_out: (Opzionale) Vettore colonna pre-allocato nx1 dove salvare l'autovettore
	 * tolerance: Tolleranza per la convergenza (es. 1e-6)
	 * max_iter: Limite di sicurezza (es. 1000)
	 */
	unsigned int n = A->n_rows;
	mat *v, *w;
	unsigned int i, r, c, iter;
	TYPE lambda = 0.0, lambda_old = 0.0, norm;

	if(A->n_rows != A->n_cols) return 0.0; // Solo matrici quadrate
	
	v = mat_new(n, 1);
	w = mat_new(n, 1);

	// 1. Inizializziamo il vettore v con tutti 1.0 e lo normalizziamo
//	for(i=0; i<n; i++) v->data[i] = 1.0;
	/* inizializza v con valori non tutti uguali per evitare che v sia ortogonale 
	all'autovettore dominante su matrici simmetriche. */
	for(i=0; i<n; i++) v->data[i] = (TYPE)(1.0 + 0.1 * (double)i);
	norm = mat_l2norm(v);
	for(i=0; i<n; i++) v->data[i] /= norm; // versore (normalizzato)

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
		if (iter > 0 && fabs(lambda - lambda_old) < tolerance) break;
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

// SPARSE:
// --- BEGIN: sparse.h ---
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
		if(SLAP_SQRT(r_dot_r) / norm_b < tol) break; // convergenza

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

		if(SLAP_FABS(p_Ap_dot) < SLAP_ALMOST_ZERO){
			mat_free(x);
			free(rv);
			free(p);
			free(Ap);
			SLAP_SET_ERR(SLAP_ERR_SINGULAR); // errore: matrice singolare?
			return NULL;
		}

		alpha = r_dot_r / p_Ap_dot;

		r_dot_r_new = (TYPE)0.0;
		for(i=0; i<n; i++){
			x->data[i]  += alpha * p[i];
			rv[i]       -= alpha * Ap[i];
			r_dot_r_new += rv[i] * rv[i];
		}

		if(SLAP_SQRT(r_dot_r_new) / norm_b < tol) break; // test convergenza

		beta = r_dot_r_new / r_dot_r; // rapporto tra norma nuova e vecchia
		for(i=0; i<n; i++) p[i] = rv[i] + beta * p[i];
		r_dot_r = r_dot_r_new; // aggiorna la norma (norma al quadrato)
	}

	free(rv);
	free(p);
	free(Ap);
	SLAP_SET_ERR(SLAP_OK);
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
// --- END: sparse.h ---


// UTILITIES:
// --- BEGIN: utils.h ---
#ifndef SLAP_UTILS
#define SLAP_UTILS

#include <stdio.h> // per "FILE"


mat* mat_fromfile(FILE *f)
{
	mat *m;
	unsigned int r, c;
	unsigned int num_rows = 0, num_cols = 0;
	fscanf(f, "%u", &num_rows);
	fscanf(f, "%u", &num_cols);
	/*
	NON CONTROLLA IL VALORE TORNATO DA FSCANF!!!
	*/
	m = mat_new(num_rows, num_cols);
	if(m != NULL) for(r=0; r<m->n_rows; r++){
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




