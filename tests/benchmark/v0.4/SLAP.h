/*
	Simple Linear Algebra Package (SLAP)
	Author: Andrea Marchi
*/
#include <stdlib.h>
#include <string.h>	// for memory menagement functions
#include <stdio.h>	// for error messages
#include <math.h>

/*****************************/
#define SLAP_VERSION "0.4-beta"
/*****************************/

#ifndef MRC_SLAP
#define MRC_SLAP

// INITIAL DEFs:
// --- BEGIN: defs.h ---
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
	SLAP_ERR_NULL,        /* Puntatore NULL in ingresso */
	SLAP_ERR_MEM,         /* Fallimento malloc / calloc / realloc */
	SLAP_ERR_DIM,         /* Dimensioni incompatibili o nulle */
	SLAP_ERR_INDEX,       /* Indice riga/colonna fuori range */
	SLAP_ERR_OVERFLOW,    /* Overflow aritmetico su size_t / unsigned int */
	SLAP_ERR_SINGULAR,    /* Matrice singolare o pivot nullo */
	SLAP_ERR_NOT_VECTOR,  /* Atteso vettore riga o colonna */
	SLAP_ERR_NOT_SPD,     /* Matrice non simmetrica o non definita positiva (Cholesky) */
	SLAP_ERR_CONVERGENCE, /* Metodo iterativo non convergente */
	SLAP_ERR_IO,          /* Errore apertura/lettura file */
	SLAP_ERR_PARSE        /* Formato dati non valido in input */
} slap_error_t;

/* Stato globale dell'ultimo errore (zero allocazioni) */
extern int         slap_errno;
extern const char *slap_err_func;
extern const char *slap_err_msg;
extern const char *slap_err_file;
extern int         slap_err_line;

#define SLAP_SET_ERR(code) \
	do { if ((code) == SLAP_OK) { SLAP_SUCCESS(); } else { SLAP_FAIL((code), "", ""); } } while (0)

/* Opzionale: se definito prima di includere SLAP.h, interrompe su errore (utile nei test) */
#ifdef SLAP_ABORT_ON_ERROR
	#define SLAP_ON_FAIL_() do { slap_perror("SLAP FATAL"); exit(EXIT_FAILURE); } while (0)
#else
	#define SLAP_ON_FAIL_() ((void)0)
#endif

#define SLAP_SUCCESS()              \
	do {                            \
		slap_errno    = SLAP_OK;    \
		slap_err_func = "";         \
		slap_err_msg  = "";         \
		slap_err_file = "";         \
		slap_err_line = 0;          \
	} while (0)

#define SLAP_FAIL(code, func, msg)        \
	do {                                  \
		slap_errno    = (code);           \
		slap_err_func = (func);           \
		slap_err_msg  = (msg);            \
		slap_err_file = __FILE__;         \
		slap_err_line = __LINE__;         \
		SLAP_ON_FAIL_();                  \
	} while (0)



//#ifdef SLAP_IMPLEMENTATION

int         slap_errno    = SLAP_OK;
const char *slap_err_func = "";
const char *slap_err_msg  = "";
const char *slap_err_file = "";
int         slap_err_line = 0;

const char* slap_strerror(int code)
{
	switch (code) {
		case SLAP_OK:              return "Success";
		case SLAP_ERR_NULL:        return "Null pointer argument";
		case SLAP_ERR_MEM:         return "Memory allocation failed";
		case SLAP_ERR_DIM:         return "Invalid or incompatible matrix dimensions";
		case SLAP_ERR_INDEX:       return "Index out of bounds";
		case SLAP_ERR_OVERFLOW:    return "Integer or memory size overflow";
		case SLAP_ERR_SINGULAR:    return "Matrix is singular or degenerate";
		case SLAP_ERR_NOT_VECTOR:  return "Expected row or column vector";
		case SLAP_ERR_NOT_SPD:     return "Matrix is not symmetric positive-definite";
		case SLAP_ERR_CONVERGENCE: return "Iterative solver failed to converge";
		case SLAP_ERR_IO:          return "File I/O error";
		case SLAP_ERR_PARSE:       return "Malformed input data";
		default:                   return "Unknown SLAP error";
	}
}

void slap_perror(const char *prefix)
{
	if(slap_errno == SLAP_OK) return;
	
	if(prefix && prefix[0] != '\0') fprintf(stderr, "%s: ", prefix);
	fprintf(stderr, "[%s] %s",
	        (slap_err_func && slap_err_func[0]) ? slap_err_func : "SLAP",
	        slap_strerror(slap_errno));
	
	if(slap_err_msg && slap_err_msg[0]) fprintf(stderr, " - %s", slap_err_msg);
#if SLAP_DEBUG
	if(slap_err_file && slap_err_file[0]) fprintf(stderr, " (%s:%d)", slap_err_file, slap_err_line);
#endif
	fprintf(stderr, "\n");
}

//#endif /* SLAP_IMPLEMENTATION */
// --- END: defs.h ---

// CORE:
// --- BEGIN: datatype.h ---
/*
	Simple Linear Algebra Package (SLAP)
	data type definition
	basic type is defined through TYPE preprocessor definition
*/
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
	
	if(num_rows == 0 || num_cols == 0) { SLAP_FAIL(SLAP_ERR_DIM, "mat_new", "dimensions must be > 0"); return NULL; } // errore: dimensioni errate
	
	/* Prevent size_t multiplication overflow (critical on 16-bit DOS) */
	if(num_rows > ((unsigned int)-1) / num_cols){
//		SLAP_SET_ERR(SLAP_ERR_OVERFLOW);
		SLAP_FAIL(SLAP_ERR_OVERFLOW, "mat_new", "rows * cols overflow");
		/* Forse, invece di questi messaggi di errore generici, voglio mettere dei messaggi
		piu' specifici: come ad esempio "mat_new: multiplcation overflow".
		In questo modo capisco esattamente dove nel codice ha fallito.
		Forse potrei fare ENTRAMBI: codice enum e stringa unica */
		return NULL;
	}
	count = num_rows * num_cols;
	if(count > ((unsigned int)-1) / sizeof(TYPE)){ SLAP_FAIL(SLAP_ERR_OVERFLOW, "mat_new", "byte size overflow"); return NULL; }
	/* controlli che num_rows * num_cols non superi unsigned int, ma poi passi count * sizeof(TYPE) a calloc. 
	Su Turbo C++ (16-bit) size_t arriva a 65535 byte: una matrice 90 x 90 di long double (8100 elementi, 81000 byte) 
	supera il controllo, wrappa a 15464 byte e corrompe l'heap. */
	
	m = (mat*)malloc(sizeof(mat));
//	MEM_CHECK(m);
	if(!m){ SLAP_FAIL(SLAP_ERR_MEM, "mat_new", "failed to allocate mat struct"); return NULL; } // controlla l'allocazione (INVECE DI MEM_CHECK?)
	
//	m->data = calloc(num_rows*num_cols, sizeof(*m->data));
//	MEM_CHECK(m->data);
	m->data = (TYPE*)calloc(count, sizeof(TYPE)); // allocate space for the data
	if(!m->data) { free(m); SLAP_FAIL(SLAP_ERR_MEM, "mat_new", "failed to allocate matrix buffer"); return NULL; } // controlla l'allocazione
	
	m->n_rows = num_rows;
	m->n_cols = num_cols;
	SLAP_SUCCESS(); // andato a buon fine
	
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
	if(!M){ SLAP_FAIL(SLAP_ERR_NULL, "mat_size", "input matrix is NULL"); return 0; } // errore: matrice non inizializzata
	SLAP_SUCCESS();
	return M->n_rows * M->n_cols;
}

SLAP_INLINE TYPE mat_get(const mat* M, unsigned int row, unsigned int col)
{
	if(!M){ SLAP_SET_ERR(SLAP_ERR_NULL); return (TYPE)0.0; } // errore: matrice non inizializzata
	if(row>=M->n_rows || col>=M->n_cols){ SLAP_SET_ERR(SLAP_ERR_INDEX); return (TYPE)0.0; } // errore: indici sbagliati
	SLAP_SUCCESS();
	return M->data[row*M->n_cols + col];  // row-major
}

SLAP_INLINE int mat_set(const mat* M, unsigned int row, unsigned int col, TYPE val)
{
	if(!M){ SLAP_SET_ERR(SLAP_ERR_NULL); return 0; } // errore: matrice non inizializzata
	if(row>=M->n_rows || col>=M->n_cols){ SLAP_SET_ERR(SLAP_ERR_INDEX); return 0; } // errore: indici sbagliati
	M->data[row*M->n_cols + col] = val; // row-major
	SLAP_SUCCESS();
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
	SLAP_SUCCESS();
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


// --- END: datatype.h ---
// --- BEGIN: basicops.h ---
/*
	Simple Linear Algebra Package (SLAP)
	basic operations
	
	TODO:
		- extract row/column
*/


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


// --- END: basicops.h ---
// --- BEGIN: strmod.h ---
/*
	matrix structure modification
*/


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
	unsigned int N, i;
	mat *d;
	if(!m){ SLAP_FAIL(SLAP_ERR_NULL, "mat_get_diag", "input matrix is NULL"); return NULL; }
	N = MIN(m->n_rows,m->n_cols); // for non-square matrices
	d = mat_new(N, 1); // column vector
	if(!d) return NULL;
	for(i=0; i<N; i++) d->data[i] = m->data[i*m->n_cols+i];
	SLAP_SUCCESS();
	return d;
}

mat* mat_new_diag(unsigned int n, TYPE data[])
{
	// create a square diagonal matrix
	unsigned int i;
	mat *m;
	if(!data){ SLAP_FAIL(SLAP_ERR_NULL, "mat_new_diag", "input array is NULL"); return NULL; }
	m = mat_new(n,n); // square matrix
	if(!m) return NULL;
	for(i=0; i<n; i++) m->data[i * m->n_cols + i] = data[i];
	SLAP_SUCCESS();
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
	
	if (!marr) { SLAP_FAIL(SLAP_ERR_NULL, "mat_cathor", "matrix array is NULL"); return NULL; }
	if (N == 0) { SLAP_FAIL(SLAP_ERR_DIM, "mat_cathor", "N must be > 0"); return NULL; } // No matrices, nothing to return
	if (!marr[0]) { SLAP_FAIL(SLAP_ERR_NULL, "mat_cathor", "element 0 is NULL"); return NULL; }
	if (N == 1) return mat_copy(marr[0]); // no need for additional computations
    
	// We calculate the total number of columns to know how to allocate memory for the resulting matrix:
	lrow  = marr[0]->n_rows;
	ncols = marr[0]->n_cols;
	for(k=1; k<N; k++){
		if(NULL == marr[k]){ SLAP_FAIL(SLAP_ERR_NULL, "mat_cathor", "null matrix in array"); return NULL; }
		if(lrow != marr[k]->n_rows){ SLAP_FAIL(SLAP_ERR_DIM, "mat_cathor", "row count mismatch"); return NULL; }
		ncols += marr[k]->n_cols;
	}
	// allocate memory for the resulting matrix
	m = mat_new(lrow, ncols);
	if(!m) return NULL;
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
	SLAP_SUCCESS();
	return m;
}


mat* mat_catver(unsigned int N, mat **marr)
{
	// concatenate vertically N matrices
	mat *res;
	unsigned int numrows = 0;
	unsigned int lcol, i, j, k, offset;
	
	if (!marr) { SLAP_FAIL(SLAP_ERR_NULL, "mat_catver", "matrix array is NULL"); return NULL; }
	if (N == 0) { SLAP_FAIL(SLAP_ERR_DIM, "mat_catver", "N must be > 0"); return NULL; }
	if (!marr[0]) { SLAP_FAIL(SLAP_ERR_NULL, "mat_catver", "element 0 is NULL"); return NULL; }
	if (N == 1) return mat_copy(marr[0]);
	
	lcol = marr[0]->n_cols;
	for(i=0; i<N; i++){
		if(marr[i] == 0){ SLAP_FAIL(SLAP_ERR_NULL, "mat_catver", "null matrix in array"); return NULL; }
		if(lcol != marr[i]->n_cols){ SLAP_FAIL(SLAP_ERR_DIM, "mat_catver", "column count mismatch"); return NULL; }
		numrows += marr[i]->n_rows;
	}
	res = mat_new(numrows, lcol);
	if (!res) return NULL;
	for(j=0; j<res->n_cols; j++){
		offset = 0;
		k = 0;
		for(i=0; i<res->n_rows; i++){
			if(i-offset == marr[k]->n_rows){
				offset += marr[k]->n_rows;
				k++;
			}
			res->data[i * res->n_cols + j] = marr[k]->data[(i-offset) * res->n_cols + j];
		}
	}
	SLAP_SUCCESS();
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

//#include "Gauss.h" // for the Gaussian elimination routines solvebkw??


typedef struct _mat_lup {
	mat *L;
	mat *U;
	mat *P;
	unsigned int num_permutations; // useful when computing the determinant
} mat_lup;


mat_lup* mat_lup_new(mat *L, mat *U, mat *P, unsigned int num_permutations)
{
	if(!L || !U || !P){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
	mat_lup *m = malloc(sizeof(*m));
//	MEM_CHECK(m);
	if(!m){ SLAP_SET_ERR(SLAP_ERR_MEM); return NULL; }
	m->L = L;
	m->U = U;
	m->P = P;
	m->num_permutations = num_permutations;
	SLAP_SUCCESS();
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



mat_lup* mat_decomp_lup(const mat *m)
{
	// perform the LU(P) factorization
	mat_lup *lu;
	unsigned int n, i, j, k, pivot_row;
	TYPE max_scaled, scaled_val, val, factor;
	TYPE *row_scale; // scala per ogni riga
	TYPE norm_A, sing_tol; // per la tolleranza
	
	if(!m){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
	if(m->n_rows != m->n_cols){ SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }
	
	n = m->n_rows;
	lu = (mat_lup*)malloc(sizeof(mat_lup));
	row_scale = (TYPE *)malloc(n * sizeof(TYPE));
	if(!lu || !row_scale){ free(lu); free(row_scale); SLAP_SET_ERR(SLAP_ERR_MEM); return NULL; }
	
	lu->L = mat_eye(n); // mat_new(m->n_rows, m->n_rows); ?? tanto e' sempre quadrata...
	lu->U = mat_copy(m);
	lu->P = mat_eye(n);
	lu->num_permutations = 0;
	if(!lu->L || !lu->U || !lu->P){ free(row_scale); mat_lup_free(lu); return NULL; }
	
	/* Calcola il fattore di scala (massimo valore assoluto) di ogni riga */
	for(i=0; i<n; i++){
		row_scale[i] = (TYPE)0.0;
		for(j=0; j<n; j++){
			val = SLAP_FABS(m->data[i*n + j]);
			if(val > row_scale[i]) row_scale[i] = val;
		}
		/* Se una riga e' interamente nulla, la matrice e' singolare */
		if(row_scale[i] <= SLAP_ALMOST_ZERO){
			free(row_scale); mat_lup_free(lu);
			SLAP_SET_ERR(SLAP_ERR_SINGULAR);
			return NULL;
		}
	}
	
	/* Prima del ciclo for(k=0; ...), calcola il massimo elemento assoluto di m (norma infinito/max) */
	norm_A = (TYPE)0.0;
	for(i=0; i<n; i++) for(j=0; j<n; j++){ val = SLAP_FABS(m->data[j*n+i]) / row_scale[i]; if(val>norm_A) norm_A = val; }
	sing_tol = SLAP_MIN_COEF * ((TYPE)1.0 + norm_A);
	
	// eliminazione di Gauss con pivoting parziale scalato
	for(k=0; k<m->n_cols; k++){
		/* Partial pivoting */
		// Retrieves the row with the biggest element for column (k)
		pivot_row = k;
		max_scaled = SLAP_FABS(lu->U->data[k*n + k]) / row_scale[k]; // massimo valore scalato
		for(i=k+1; i<n; i++){
			scaled_val = SLAP_FABS(lu->U->data[i*n + k]) / row_scale[i];
			if(scaled_val > max_scaled){ max_scaled = scaled_val; pivot_row = i; }
		}
		/* Verifica singolarita' relativa alla scala della riga */
//		if(max_scaled < SLAP_ALMOST_ZERO){ // evita la divisione per zero --- CON QUESTO NON PASSA IL TEST!!!
//		if(max_scaled < (TYPE)n*SLAP_MIN_COEF){ // non so come mai, ma questo fa passare il test MI SA CHE ERA MEGLIO PRIMA
		if(max_scaled < sing_tol){ // questo controllo mi sembra il migliore.
			free(row_scale);
			mat_lup_free(lu); // Evita il memory leak liberando la memoria prima di uscire
			SLAP_SET_ERR(SLAP_ERR_SINGULAR); // errore: divisione per zero
//			SLAP_ERROR(CANNOT_LU_MATRIX_DEGENERATE); // MOSTRARE ANCHE LA RIGA E COLONNA CHE HA FALLITO??
			return NULL;
		}
		if(pivot_row != k){
			// Pivots LU and P accordingly to the rule
			mat_swaprows(lu->U, k, pivot_row);
			mat_swaprows(lu->P, k, pivot_row);
			SLAP_SWAP(row_scale[k], row_scale[pivot_row]); /* Scambia anche i fattori di scala */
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
	free(row_scale);
	SLAP_SET_ERR(SLAP_OK);
	return lu;
}

mat *mat_solve_lup(const mat_lup *lu, const mat *b)
{
	// dovrebbe sostituire la funzione solve_lu e funzioni ausiliarie
	mat *pb, *y, *x;
	unsigned int n, i, j;
	TYPE sum;
	TYPE norm_A, sing_tol, val;
	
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
	
	/* calcola il massimo elemento assoluto di m (norma infinito/max) */
	norm_A = (TYPE)0.0;
	for(i=0; i<n*n; i++){ val = SLAP_FABS(lu->U->data[i]); if(val>norm_A) norm_A = val; }
	sing_tol = SLAP_MIN_COEF * ((TYPE)1.0 + norm_A);
	
	/* Backward substitution: U * x = y */
	// METTERE FUNZIONI solvebkw??? Oppure e' meglio questa implementazione???
	for(i=n; i-->0; ) {
//		if(SLAP_FABS(lu->U->data[i*n+i]) < SLAP_ALMOST_ZERO){
		if(SLAP_FABS(lu->U->data[i*n+i]) < sing_tol){
			mat_free(pb); mat_free(y); mat_free(x);
			SLAP_FAIL(SLAP_ERR_SINGULAR, "mat_solve_lup", "zero diagonal entry in U");
			return NULL;
		}
		sum = y->data[i];
		for(j=i+1; j<n; j++) sum -= lu->U->data[i*n+j] * x->data[j];
		x->data[i] = sum / lu->U->data[i*n+i];
    }
    
	mat_free(pb);
	mat_free(y);
	SLAP_SET_ERR(SLAP_OK);
	return x;
}



/* VECCHIA VERSIONE:
mat *mat_solve_lup(const mat_lup *lu, const mat* b)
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
}*/


// --- END: LUp.h ---
// --- BEGIN: QR.h ---
/*
	QR decomposition via Modified Gram-Schmidt
*/

//#include "Gauss.h" solvebkw??


typedef struct _mat_qr {
	mat *Q;
	mat *R;
} mat_qr;


mat_qr* mat_qr_new(void)
{
	mat_qr *qr = (mat_qr*)malloc(sizeof(*qr));
	if(!qr){ SLAP_FAIL(SLAP_ERR_MEM, "mat_qr_new", "failed to allocate mat_qr"); return NULL; }
	qr->Q = NULL;
	qr->R = NULL;
	SLAP_SUCCESS();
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


mat_qr* mat_decomp_qr(const mat *m) 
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
//	qr->R = mat_new(m->n_rows, m->n_cols); // mat_new(cols, cols) ???
	qr->R = mat_new(cols, cols); // NEI CALCOLI SUCCESSIVI ASSUME R QUADRATA, MA SARA' CORRETTO?????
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
		for(i=0; i<rows; i++) qr->Q->data[i*cols+k] /= norm; // Normalizzazione della colonna k-esima di Q: q_k = v_k / ||v_k||
//		if(norm < SLAP_ALMOST_ZERO){
//			// Se la colonna e' un vettore nullo, evitiamo NaN e saltiamo la normalizzazione
//			norm = 1.0; // QUESTO CONTROLLO PENSO SIA SBAGLIATO e comunque anche inutile, perche' gia' lo facciamo prima
//		}else{
//			// 2. Normalizzazione della colonna k-esima di Q: q_k = v_k / ||v_k||
//			for(i=0; i<rows; i++) qr->Q->data[i*cols+k] /= norm;
//		}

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
	
	if(!qr || !b || !qr->Q || !qr->R){ SLAP_FAIL(SLAP_ERR_NULL, "mat_solve_qr", "NULL QR decomposition or vector b"); return NULL; }
	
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
	
	/* Backward substitution: R * x = Q^T * b */ // METTERE LA FUNZIONE SOLVE_BKW???
	// METTERE FUNZIONI solvebkw??? Oppure e' meglio questa implementazione???
	for(i=cols; i-->0; ){
		if(SLAP_FABS(qr->R->data[i * cols + i]) < SLAP_ALMOST_ZERO){
			mat_free(x);
			free(qtb);
			SLAP_FAIL(SLAP_ERR_SINGULAR, "mat_solve_qr", "R is singular");
			return NULL;
		}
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


// --- END: QR.h ---
// --- BEGIN: Cholesky.h ---
/*
	Cholesky factorization (decomposition)
	
	A = L * L^T
		A : symmetric positive-definite (SPD) square matrix
		L : lower triangular matrix with strictly positive diagonal entries
*/


/*
 * Calcola la fattorizzazione di Cholesky A = L * L^T
 * utilizzando l'algoritmo di Cholesky-Banachiewicz (per righe).
 * Restituisce NULL e imposta slap_errno se A non e' quadrata,
 * non e' simmetrica oppure non e' definita positiva.
 */
mat* mat_decomp_Chol(const mat *A)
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
mat* mat_solve_Chol(const mat *L, const mat *b)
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
	// USARE solvebkw???
	for (i = n; i-- > 0; ) {
		sum = y[i];
		for (j = i + 1; j < n; j++) sum -= L->data[j * n + i] * x->data[j];
		x->data[i] = sum / L->data[i * n + i];
	}

	free(y);
	SLAP_SET_ERR(SLAP_OK);
	return x;
}




// --- END: Cholesky.h ---
// --- BEGIN: SVD.h ---
/*
	Thin Singular Value Decomposition (SVD) via One-Sided Jacobi (Hestenes)
	
	A = U * diag(S) * V^T
		A : m x n matrix
		U : m x k matrix with orthonormal columns (k = min(m, n))
		S : k x 1 column vector of non-negative singular values (sorted descending)
		V : n x k matrix with orthonormal columns
*/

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
mat_svd* mat_decomp_svd(const mat *A)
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

	svd = mat_decomp_svd(A);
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


// --- END: SVD.h ---
// --- BEGIN: PCA.h ---
/*
	Principal Component Analysis (PCA) via Thin SVD

	Dato un dataset X (N x p) con N osservazioni (righe) e p feature (colonne):
		1. Centratura (e opzionale standardizzazione z-score) -> X_norm
		2. Thin SVD: X_norm = U * diag(S) * V^T
		3. Componenti principali (loadings): prime r colonne di V (p x r)
		4. Varianze spiegate (autovalori):   lambda_j = S_j^2 / (N - 1)
		5. Proiezione (scores):              Z = X_norm * V_r  (M x r)
		6. Ricostruzione:                    X_hat = (Z * V_r^T) * scale + mean
	
	dipende da mat_svd, mat_decomp_svd e mat_svd_free
	
	100% ANSI C89: dichiarazioni a inizio blocco, compatibile anche con compilatori 
	datati/DOS come il resto della libreria.   
	
	Zero allocazioni intermedie in transform e inverse_transform: i prodotti matriciali 
	sono eseguiti inline con cicli cache-friendly in ordine row-major, in linea con mat_mul.   
	
	Gestione sicura delle feature costanti: se una colonna ha deviazione standard nulla 
	durante la standardizzazione, la scala viene impostata a 1.0 evitando divisioni per 
	zero o NaN.
	
	Segno deterministico: normalizzazione convenzionale del segno degli autovettori.
*/


typedef struct _mat_pca {
	unsigned int n_samples;         /* N: numero di campioni usati nel fit */
	unsigned int n_features;        /* p: numero di variabili originali */
	unsigned int n_components;      /* r: numero di componenti mantenute */
	short standardized;             /* 0 = covarianza (centratura), 1 = correlazione (z-score) */
	mat *mean;                      /* 1 x p: media di ciascuna feature */
	mat *scale;                     /* 1 x p: dev. std. di ciascuna feature (1.0 se standardized == 0) */
	mat *components;                /* p x r: assi principali / autovettori (uno per colonna) */
	mat *explained_variance;        /* r x 1: autovalori lambda_j = sigma_j^2 / (N - 1) */
	mat *explained_variance_ratio;  /* r x 1: lambda_j / total_variance */
	TYPE total_variance;            /* Varianza totale del dataset (somma di tutti gli autovalori) */
} mat_pca;


/*
 * Libera tutta la memoria associata al modello PCA.
 */
void mat_pca_free(mat_pca *pca)
{
	if (pca) {
		if (pca->mean)                     mat_free(pca->mean);
		if (pca->scale)                    mat_free(pca->scale);
		if (pca->components)               mat_free(pca->components);
		if (pca->explained_variance)       mat_free(pca->explained_variance);
		if (pca->explained_variance_ratio) mat_free(pca->explained_variance_ratio);
		free(pca);
	}
}


/*
 * Funzione ausiliaria interna: rende deterministico il segno di ciascuna
 * colonna di components (p x r), imponendo che l'elemento con massimo
 * valore assoluto in ogni colonna sia positivo.
 */
static void slap_pca_fix_signs_(mat *components)
{
	unsigned int p, r, i, j, max_row;
	TYPE max_abs, val;

	p = components->n_rows;
	r = components->n_cols;

	for(j=0; j<r; j++){
		max_row = 0;
		max_abs = SLAP_FABS(components->data[j]);

		for(i=1; i<p; i++){
			val = SLAP_FABS(components->data[i * r + j]);
			if(val>max_abs){
				max_abs = val;
				max_row = i;
			}
		}

		/* Se l'elemento dominante e' negativo, invertiamo l'intera colonna */
		if(components->data[max_row*r+j] < (TYPE)0.0){
			for(i=0; i<p; i++) components->data[i*r+j] = -components->data[i*r+j];
		}
	}
}


/*
 * Addestra (fit) un modello PCA sui dati X (N x p).
 *
 * Parametri:
 *   X            : matrice dei dati (N righe = campioni, p colonne = feature).
 *                  Richiede N >= 2 e p >= 1.
 *   n_components : numero r di componenti principali da mantenere.
 *                  Se 0, mantiene automaticamente tutte le min(N, p) componenti.
 *                  Se > min(N, p), fallisce impostando SLAP_ERR_DIM.
 *   standardize  : se 0, applica solo centratura (PCA su matrice di covarianza).
 *                  se != 0, applica z-score (PCA su matrice di correlazione).
 *
 * Restituisce:
 *   Puntatore a mat_pca allocato dinamicamente, oppure NULL in caso di errore.
 */
mat_pca* mat_pca_fit(const mat *X, unsigned int n_components, short standardize)
{
	mat_pca *pca;
	mat *X_norm;
	mat_svd *svd;
	unsigned int n, p, k_max, r, i, j;
	TYPE inv_n, inv_dof, diff, sum_sq, std_val, sigma, var_j, total_var;

	if(!X){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
	/* Servono almeno 2 campioni per definire la varianza campionaria (N - 1 > 0) */
	if(X->n_rows<2 || X->n_cols==0){ SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }

	n = X->n_rows;
	p = X->n_cols;
	k_max = MIN(n, p);

	if(n_components == 0) r = k_max;
	else if(n_components > k_max){ SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }
	else r = n_components;

	/* Allocazione struttura modello */
	pca = (mat_pca *)malloc(sizeof(mat_pca));
	if(!pca){ SLAP_SET_ERR(SLAP_ERR_MEM); return NULL; }
	pca->n_samples    = n;
	pca->n_features   = p;
	pca->n_components = r;
	pca->standardized = (standardize != 0) ? 1 : 0;
	pca->mean                     = NULL;
	pca->scale                    = NULL;
	pca->components               = NULL;
	pca->explained_variance       = NULL;
	pca->explained_variance_ratio = NULL;
	pca->total_variance           = (TYPE)0.0;

	pca->mean                     = mat_new(1, p);
	pca->scale                    = mat_new(1, p);
	pca->components               = mat_new(p, r);
	pca->explained_variance       = mat_new(r, 1);
	pca->explained_variance_ratio = mat_new(r, 1);
	X_norm                        = mat_new(n, p);

	if(!pca->mean || !pca->scale || !pca->components ||
	    !pca->explained_variance || !pca->explained_variance_ratio || !X_norm){
		mat_free(X_norm);
		mat_pca_free(pca);
		return NULL;
	}

	/* 1. Calcolo della media per colonna (scansione row-major cache-friendly) */
	for(i=0; i<n; i++){
		for(j=0; j<p; j++){
			pca->mean->data[j] += X->data[i * p + j];
		}
	}
	inv_n = (TYPE)1.0 / (TYPE)n;
	for(j=0; j<p; j++) pca->mean->data[j] *= inv_n;

	/* 2. Calcolo deviazione standard (se richiesta) e costruzione di X_norm */
	inv_dof = (TYPE)1.0 / (TYPE)(n - 1);

	if(pca->standardized){
		/* Accumulo della somma dei quadrati degli scarti */
		for(j=0; j<p; j++){
			sum_sq = (TYPE)0.0;
			for(i=0; i<n; i++){
				diff = X->data[i*p+j] - pca->mean->data[j];
				sum_sq += diff * diff;
			}
			std_val = SLAP_SQRT(sum_sq * inv_dof);
			/* Protezione contro feature costanti (varianza ~ 0) */
			pca->scale->data[j] = (std_val > SLAP_MIN_COEF) ? std_val : (TYPE)1.0;
		}
	}else{
		for(j=0; j<p; j++) pca->scale->data[j] = (TYPE)1.0;
	}

	/* Popolamento di X_norm: (X_{i,j} - mean_j) / scale_j */
	for(i=0; i<n; i++){
		for(j=0; j<p; j++){
			X_norm->data[i*p+j] = (X->data[i*p+j] - pca->mean->data[j]) / pca->scale->data[j];
		}
	}

	/* 3. Decomposizione ai valori singolari Thin SVD: X_norm = U * diag(S) * V^T */
	svd = mat_decomp_svd(X_norm);
	mat_free(X_norm); /* X_norm non serve piu' */
	if(!svd){ mat_pca_free(pca); return NULL; } /* slap_errno e' gia' stato impostato da mat_decomp_svd */

	/* 4. Calcolo della varianza totale su TUTTI i k_max valori singolari */
	total_var = (TYPE)0.0;
	for(j=0; j<k_max; j++){
		sigma = svd->S->data[j];
		total_var += (sigma * sigma) * inv_dof;
	}
	pca->total_variance = total_var;

	/* 5. Estrazione delle prime r componenti da V (p x k_max) e delle varianze */
	for(i=0; i<p; i++){
		for(j=0; j<r; j++){
			pca->components->data[i*r+j] = svd->V->data[i*k_max+j];
		}
	}

	for(j=0; j<r; j++){
		sigma = svd->S->data[j];
		var_j = (sigma * sigma) * inv_dof;
		pca->explained_variance->data[j] = var_j;
		if(total_var > SLAP_ALMOST_ZERO){
			pca->explained_variance_ratio->data[j] = var_j / total_var;
		}else{
			pca->explained_variance_ratio->data[j] = (TYPE)0.0;
		}
	}

	mat_svd_free(svd);

	/* 6. Convenzione deterministica del segno sugli autovettori */
	slap_pca_fix_signs_(pca->components);

	SLAP_SET_ERR(SLAP_OK);
	return pca;
}


/*
 * Proietta i dati X (M x p) nello spazio delle componenti principali.
 * Restituisce la matrice degli scores Z (M x r):
 *     Z = ((X - mean) / scale) * components
 *
 * Non alloca matrici temporanee intermedie; il ciclo j -> c e' ottimizzato
 * per l'accesso sequenziale in memoria row-major.
 */
mat* mat_pca_transform(const mat_pca *pca, const mat *X)
{
	mat *Z;
	unsigned int m, p, r, i, j, c;
	TYPE val;

	if(!pca || !X || !pca->mean || !pca->scale || !pca->components){
		SLAP_SET_ERR(SLAP_ERR_NULL);
		return NULL;
	}
	if(X->n_cols != pca->n_features){
		SLAP_SET_ERR(SLAP_ERR_DIM);
		return NULL;
	}

	m = X->n_rows;
	p = pca->n_features;
	r = pca->n_components;

	Z = mat_new(m, r); /* calloc azzera tutti gli elementi */
	if(!Z) return NULL;

	for(i=0; i<m; i++){
		for(j=0; j<p; j++){
			val = (X->data[i*p+j] - pca->mean->data[j]) / pca->scale->data[j];
			if(SLAP_FABS(val) < SLAP_ALMOST_ZERO) continue;
			for(c=0; c<r; c++){
				Z->data[i*r+c] += val * pca->components->data[j*r+c];
			}
		}
	}

	SLAP_SET_ERR(SLAP_OK);
	return Z;
}


/*
 * Ricostruisce i dati nello spazio originale a partire dagli scores Z (M x r):
 *     X_hat = (Z * components^T) * scale + mean
 *
 * Restituisce una matrice M x p.
 */
mat* mat_pca_inverse_transform(const mat_pca *pca, const mat *Z)
{
	mat *X_hat;
	unsigned int m, p, r, i, j, c;
	TYPE sum;

	if(!pca || !Z || !pca->mean || !pca->scale || !pca->components){
		SLAP_SET_ERR(SLAP_ERR_NULL);
		return NULL;
	}
	if(Z->n_cols != pca->n_components){
		SLAP_SET_ERR(SLAP_ERR_DIM);
		return NULL;
	}

	m = Z->n_rows;
	p = pca->n_features;
	r = pca->n_components;

	X_hat = mat_new(m, p);
	if(!X_hat) return NULL;

	for(i=0; i<m; i++){
		for(j=0; j<p; j++){
			sum = (TYPE)0.0;
			/* Entrambe le righe (i di Z, j di components) sono contigue in memoria */
			for(c=0; c<r; c++){
				sum += Z->data[i*r+c] * pca->components->data[j*r+c];
			}
			X_hat->data[i*p+j] = sum * pca->scale->data[j] + pca->mean->data[j];
		}
	}

	SLAP_SET_ERR(SLAP_OK);
	return X_hat;
}


/*
 * Utility: restituisce il numero minimo di componenti principali necessarie
 * per spiegare almeno una frazione `target_ratio` (in (0, 1]) della varianza totale.
 * Utile dopo aver eseguito mat_pca_fit(X, 0, standardize) per esplorare lo spettro.
 */
unsigned int mat_pca_components_for_variance(const mat_pca *pca, TYPE target_ratio)
{
	unsigned int j;
	TYPE cumsum = (TYPE)0.0;

	if(!pca || !pca->explained_variance_ratio){
		SLAP_SET_ERR(SLAP_ERR_NULL);
		return 0;
	}
	if(target_ratio <= (TYPE)0.0){ SLAP_SET_ERR(SLAP_OK); return 1; }

	for(j=0; j<pca->n_components; j++){
		cumsum += pca->explained_variance_ratio->data[j];
		if(cumsum >= target_ratio){ SLAP_SET_ERR(SLAP_OK); return j+1; }
	}

	SLAP_SET_ERR(SLAP_OK);
	return pca->n_components;
}


/*
 * Utility: calcola l'errore quadratico medio (MSE) di ricostruzione tra
 * la matrice originale X e la sua ricostruzione X_hat (entrambe M x p).
 */
TYPE mat_pca_reconstruction_mse(const mat *X, const mat *X_hat)
{
	unsigned int total, i;
	TYPE diff, sum_sq = (TYPE)0.0;

	if(!X || !X_hat){ SLAP_SET_ERR(SLAP_ERR_NULL); return (TYPE)-1.0; }
	if(X->n_rows != X_hat->n_rows || X->n_cols != X_hat->n_cols){
		SLAP_SET_ERR(SLAP_ERR_DIM);
		return (TYPE)-1.0;
	}

	total = X->n_rows * X->n_cols;
	for(i=0; i<total; i++){
		diff = X->data[i] - X_hat->data[i];
		sum_sq += diff * diff;
	}

	SLAP_SET_ERR(SLAP_OK);
	return sum_sq / (TYPE)total;
}


// --- END: PCA.h ---

// OPERATIONS:
// --- BEGIN: mul.h ---
// --- efficient matrix multiplication ---

/* mat_mul_cache1 (mul.h): Era il primo prototipo di ottimizzazione cache, 
ormai completamente superato da mat_mul (che ha in più lo skip sugli zeri) 
e da mat_mul_blocked / mat_mul_Winograd. */
//mat* mat_mul_cache1(const mat* m1, const mat* m2)
//{
//	// multiply two matrices
//	// cache optimization with loop interchanging
//	mat *m;
//	unsigned int r, c, i;
//	if(!m1 || !m2){ SLAP_FAIL(SLAP_ERR_NULL, "mat_mul_cache1", "m1 or m2 is NULL"); return NULL; }
//	if(m1->n_cols != m2->n_rows){ SLAP_FAIL(SLAP_ERR_DIM, "mat_mul_cache1", "incompatible dimensions"); return NULL; }
//	m = mat_new(m1->n_rows, m2->n_cols); // also set all values to zero
//	if(!m) return NULL;
//	for(r=0; r<m->n_rows; r++){
//		for(i=0; i<m1->n_cols; i++){ // swapped with the for below
//			for(c=0; c<m->n_cols; c++){
//				m->data[r*m->n_cols+c] += m1->data[r*m1->n_cols+i] * m2->data[i*m2->n_cols+c];
//			}
//		}
//	}
//	SLAP_SUCCESS();
//	return m;
//}


int mat_mul_Hadamard_r(mat* A, mat* B)
{
	// tensor inner product (element-wise)
	// put the result into A (reference)
	unsigned int i;
	if(!A || !B){ SLAP_FAIL(SLAP_ERR_NULL, "mat_mul_Hadamard_r", "A or B is NULL"); return 0; }
	if((A->n_rows != B->n_rows) || (A->n_cols != B->n_cols)){ SLAP_FAIL(SLAP_ERR_DIM, "mat_mul_Hadamard_r", "dimension mismatch"); return 0; } // dimension of A and B must be the same
	for(i=0; i<A->n_rows*A->n_cols; i++) A->data[i] *= B->data[i];
	SLAP_SUCCESS();
	return 1;
}


// --- END: mul.h ---
// --- BEGIN: mul_Strassen.h ---
/*
	Strassen Matrix Multiplication (ANSI C89)
	Dipende da: defs.h, datatype.h, basicops.h
*/
#ifndef SLAP_STRASSEN
#define SLAP_STRASSEN

/* Soglia sotto la quale si usa il prodotto classico cache-friendly.
 * Personalizzabile prima dell'inclusione dell'header. */
#ifndef SLAP_STRASSEN_THRESHOLD
	#define SLAP_STRASSEN_THRESHOLD 64
#endif


/* Caso base n x n con cicli row-major R -> I -> C (come mat_mul) */
static void slap_strassen_base_(const TYPE *A, unsigned int lda,
                                const TYPE *B, unsigned int ldb,
                                TYPE *C, unsigned int ldc,
                                unsigned int n)
{
	unsigned int r, i, c;
	TYPE a_val;

	for (r = 0; r < n; r++) {
		for (c = 0; c < n; c++) {
			C[r * ldc + c] = (TYPE)0.0;
		}
	}

	for (r = 0; r < n; r++) {
		for (i = 0; i < n; i++) {
			a_val = A[r * lda + i];
			if (SLAP_FABS(a_val) < SLAP_ALMOST_ZERO) continue;
			for (c = 0; c < n; c++) {
				C[r * ldc + c] += a_val * B[i * ldb + c];
			}
		}
	}
}


/* Operazioni elementari su blocchi n x n con stride arbitrario */
static void slap_blk_add_(const TYPE *A, unsigned int lda,
                          const TYPE *B, unsigned int ldb,
                          TYPE *D, unsigned int ldd,
                          unsigned int n)
{
	unsigned int r, c;
	for (r = 0; r < n; r++) {
		for (c = 0; c < n; c++) {
			D[r * ldd + c] = A[r * lda + c] + B[r * ldb + c];
		}
	}
}

static void slap_blk_sub_(const TYPE *A, unsigned int lda,
                          const TYPE *B, unsigned int ldb,
                          TYPE *D, unsigned int ldd,
                          unsigned int n)
{
	unsigned int r, c;
	for (r = 0; r < n; r++) {
		for (c = 0; c < n; c++) {
			D[r * ldd + c] = A[r * lda + c] - B[r * ldb + c];
		}
	}
}

static void slap_blk_copy_(const TYPE *S, unsigned int lds,
                           TYPE *D, unsigned int ldd,
                           unsigned int n)
{
	unsigned int r;
	for (r = 0; r < n; r++) {
		memcpy(&D[r * ldd], &S[r * lds], n * sizeof(TYPE));
	}
}

static void slap_blk_acc_add_(TYPE *D, unsigned int ldd,
                              const TYPE *S, unsigned int lds,
                              unsigned int n)
{
	unsigned int r, c;
	for (r = 0; r < n; r++) {
		for (c = 0; c < n; c++) {
			D[r * ldd + c] += S[r * lds + c];
		}
	}
}

static void slap_blk_acc_sub_(TYPE *D, unsigned int ldd,
                              const TYPE *S, unsigned int lds,
                              unsigned int n)
{
	unsigned int r, c;
	for (r = 0; r < n; r++) {
		for (c = 0; c < n; c++) {
			D[r * ldd + c] -= S[r * lds + c];
		}
	}
}


/*
 * Nucleo ricorsivo di Strassen su matrici quadrate n x n.
 * Richiede che n sia divisibile per 2 ad ogni livello fino a <= SLAP_STRASSEN_THRESHOLD.
 * work deve puntare a un buffer di almeno n * n elementi TYPE.
 */
static void slap_strassen_rec_(const TYPE *A, unsigned int lda,
                               const TYPE *B, unsigned int ldb,
                               TYPE *C, unsigned int ldc,
                               unsigned int n, TYPE *work)
{
	unsigned int h, h2;
	const TYPE *A11, *A12, *A21, *A22;
	const TYPE *B11, *B12, *B21, *B22;
	TYPE *C11, *C12, *C21, *C22;
	TYPE *T1, *T2, *M, *next_work;

	if (n <= SLAP_STRASSEN_THRESHOLD) {
		slap_strassen_base_(A, lda, B, ldb, C, ldc, n);
		return;
	}

	h  = n >> 1;
	h2 = h * h;

	/* Puntatori ai 4 quadranti (nessuna copia) */
	A11 = A;
	A12 = A + h;
	A21 = A + h * lda;
	A22 = A + h * lda + h;

	B11 = B;
	B12 = B + h;
	B21 = B + h * ldb;
	B22 = B + h * ldb + h;

	C11 = C;
	C12 = C + h;
	C21 = C + h * ldc;
	C22 = C + h * ldc + h;

	/* Suddivisione del workspace per il livello corrente */
	T1        = work;
	T2        = work + h2;
	M         = work + 2 * h2;
	next_work = work + 3 * h2;

	/* M1 = (A11 + A22) * (B11 + B22)  -->  C11 = M1, C22 = M1 */
	slap_blk_add_(A11, lda, A22, lda, T1, h, h);
	slap_blk_add_(B11, ldb, B22, ldb, T2, h, h);
	slap_strassen_rec_(T1, h, T2, h, M, h, h, next_work);
	slap_blk_copy_(M, h, C11, ldc, h);
	slap_blk_copy_(M, h, C22, ldc, h);

	/* M2 = (A21 + A22) * B11          -->  C21 = M2, C22 -= M2 */
	slap_blk_add_(A21, lda, A22, lda, T1, h, h);
	slap_strassen_rec_(T1, h, B11, ldb, M, h, h, next_work);
	slap_blk_copy_(M, h, C21, ldc, h);
	slap_blk_acc_sub_(C22, ldc, M, h, h);

	/* M3 = A11 * (B12 - B22)          -->  C12 = M3, C22 += M3 */
	slap_blk_sub_(B12, ldb, B22, ldb, T2, h, h);
	slap_strassen_rec_(A11, lda, T2, h, M, h, h, next_work);
	slap_blk_copy_(M, h, C12, ldc, h);
	slap_blk_acc_add_(C22, ldc, M, h, h);

	/* M4 = A22 * (B21 - B11)          -->  C11 += M4, C21 += M4 */
	slap_blk_sub_(B21, ldb, B11, ldb, T2, h, h);
	slap_strassen_rec_(A22, lda, T2, h, M, h, h, next_work);
	slap_blk_acc_add_(C11, ldc, M, h, h);
	slap_blk_acc_add_(C21, ldc, M, h, h);

	/* M5 = (A11 + A12) * B22          -->  C11 -= M5, C12 += M5 */
	slap_blk_add_(A11, lda, A12, lda, T1, h, h);
	slap_strassen_rec_(T1, h, B22, ldb, M, h, h, next_work);
	slap_blk_acc_sub_(C11, ldc, M, h, h);
	slap_blk_acc_add_(C12, ldc, M, h, h);

	/* M6 = (A21 - A11) * (B11 + B12)  -->  C22 += M6 */
	slap_blk_sub_(A21, lda, A11, lda, T1, h, h);
	slap_blk_add_(B11, ldb, B12, ldb, T2, h, h);
	slap_strassen_rec_(T1, h, T2, h, M, h, h, next_work);
	slap_blk_acc_add_(C22, ldc, M, h, h);

	/* M7 = (A12 - A22) * (B21 + B22)  -->  C11 += M7 */
	slap_blk_sub_(A12, lda, A22, lda, T1, h, h);
	slap_blk_add_(B21, ldb, B22, ldb, T2, h, h);
	slap_strassen_rec_(T1, h, T2, h, M, h, h, next_work);
	slap_blk_acc_add_(C11, ldc, M, h, h);
}


/*
 * Calcola la dimensione minima >= max_dim divisibile per 2^d
 * tale che (padded / 2^d) <= SLAP_STRASSEN_THRESHOLD.
 * Ritorna 0 in caso di overflow su unsigned int.
 */
static unsigned int slap_strassen_padded_size_(unsigned int max_dim)
{
	unsigned int shift = 1;
	unsigned int rem;

	while (((max_dim - 1) / shift + 1) > SLAP_STRASSEN_THRESHOLD) {
		if (shift > ((unsigned int)-1) / 2) return 0;
		shift <<= 1;
	}

	rem = max_dim % shift;
	if (rem == 0) return max_dim;
	if (max_dim > ((unsigned int)-1) - (shift - rem)) return 0;
	return max_dim + (shift - rem);
}


/*
 * Moltiplicazione matriciale con algoritmo di Strassen: C = m1 * m2.
 * Supporta matrici di dimensioni arbitrarie (anche rettangolari e dispari).
 */
mat* mat_mul_Strassen(const mat *m1, const mat *m2)
{
	unsigned int m, k, p, max_dim, padded, padded_sq, r;
	TYPE *work, *Ap, *Bp, *Cp;
	mat *C;

	if (!m1 || !m2) { SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
	if (m1->n_cols != m2->n_rows) { SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }

	m = m1->n_rows;
	k = m1->n_cols;
	p = m2->n_cols;

	/* Se almeno una dimensione e' sotto soglia, conviene il prodotto classico */
	if (m <= SLAP_STRASSEN_THRESHOLD ||
	    k <= SLAP_STRASSEN_THRESHOLD ||
	    p <= SLAP_STRASSEN_THRESHOLD) {
		return mat_mul(m1, m2);
	}

	max_dim = MAX(m, MAX(k, p));
	padded  = slap_strassen_padded_size_(max_dim);
	if (padded == 0 || padded > ((unsigned int)-1) / padded) {
		SLAP_SET_ERR(SLAP_ERR_OVERFLOW);
		return NULL;
	}
	padded_sq = padded * padded;
	if (padded_sq > ((unsigned int)-1) / sizeof(TYPE)) {
		SLAP_SET_ERR(SLAP_ERR_OVERFLOW);
		return NULL;
	}

	work = (TYPE *)malloc(padded_sq * sizeof(TYPE));
	if (!work) {
		SLAP_SET_ERR(SLAP_ERR_MEM);
		return NULL;
	}

	/* Percorso veloce: matrici gia' quadrate della dimensione richiesta (zero padding) */
	if (m == padded && k == padded && p == padded) {
		C = mat_new(m, p);
		if (!C) {
			free(work);
			return NULL;
		}
		slap_strassen_rec_(m1->data, padded, m2->data, padded,
		                   C->data, padded, padded, work);
		free(work);
		SLAP_SET_ERR(SLAP_OK);
		return C;
	}

	/* Allocazione buffer con zero-padding */
	Ap = (TYPE *)calloc(padded_sq, sizeof(TYPE));
	Bp = (TYPE *)calloc(padded_sq, sizeof(TYPE));
	Cp = (TYPE *)calloc(padded_sq, sizeof(TYPE));
	if (!Ap || !Bp || !Cp) {
		free(Ap);
		free(Bp);
		free(Cp);
		free(work);
		SLAP_SET_ERR(SLAP_ERR_MEM);
		return NULL;
	}

	for (r = 0; r < m; r++) {
		memcpy(&Ap[r * padded], &m1->data[r * k], k * sizeof(TYPE));
	}
	for (r = 0; r < k; r++) {
		memcpy(&Bp[r * padded], &m2->data[r * p], p * sizeof(TYPE));
	}

	slap_strassen_rec_(Ap, padded, Bp, padded, Cp, padded, padded, work);

	free(Ap);
	free(Bp);
	free(work);

	C = mat_new(m, p);
	if (!C) {
		free(Cp);
		return NULL;
	}

	for (r = 0; r < m; r++) {
		memcpy(&C->data[r * p], &Cp[r * padded], p * sizeof(TYPE));
	}

	free(Cp);
	SLAP_SET_ERR(SLAP_OK);
	return C;
}

// --------------------------------------------------------------------------------

/*
	Strassen-Winograd Matrix Multiplication con Cache Blocking & Micro-Kernel 4x4
	Standard: 100% ANSI C89
	Dipende da: defs.h, datatype.h, basicops.h
*/

/* Dimensione del blocco L1/L2 (deve essere multiplo di 4) */
#ifndef SLAP_BLOCK_SIZE
	#define SLAP_BLOCK_SIZE 64
#endif

/* Soglia di taglio per la ricorsione di Winograd */
#ifndef SLAP_WINOGRAD_THRESHOLD
	#define SLAP_WINOGRAD_THRESHOLD 128
#endif


/* Micro-kernel 4x4: accumula 16 elementi di C direttamente nei registri */
static void slap_micro_kernel_4x4_(const TYPE *A, unsigned int lda,
                                   const TYPE *B, unsigned int ldb,
                                   TYPE *C, unsigned int ldc,
                                   unsigned int k_len)
{
	unsigned int k;
	const TYPE *b_row;
	TYPE a0, a1, a2, a3;
	TYPE b0, b1, b2, b3;
	TYPE c00 = (TYPE)0.0, c01 = (TYPE)0.0, c02 = (TYPE)0.0, c03 = (TYPE)0.0;
	TYPE c10 = (TYPE)0.0, c11 = (TYPE)0.0, c12 = (TYPE)0.0, c13 = (TYPE)0.0;
	TYPE c20 = (TYPE)0.0, c21 = (TYPE)0.0, c22 = (TYPE)0.0, c23 = (TYPE)0.0;
	TYPE c30 = (TYPE)0.0, c31 = (TYPE)0.0, c32 = (TYPE)0.0, c33 = (TYPE)0.0;

	for (k = 0; k < k_len; k++) {
		a0 = A[0 * lda + k];
		a1 = A[1 * lda + k];
		a2 = A[2 * lda + k];
		a3 = A[3 * lda + k];

		b_row = &B[k * ldb];
		b0 = b_row[0];
		b1 = b_row[1];
		b2 = b_row[2];
		b3 = b_row[3];

		c00 += a0 * b0; c01 += a0 * b1; c02 += a0 * b2; c03 += a0 * b3;
		c10 += a1 * b0; c11 += a1 * b1; c12 += a1 * b2; c13 += a1 * b3;
		c20 += a2 * b0; c21 += a2 * b1; c22 += a2 * b2; c23 += a2 * b3;
		c30 += a3 * b0; c31 += a3 * b1; c32 += a3 * b2; c33 += a3 * b3;
	}

	C[0 * ldc + 0] += c00; C[0 * ldc + 1] += c01; C[0 * ldc + 2] += c02; C[0 * ldc + 3] += c03;
	C[1 * ldc + 0] += c10; C[1 * ldc + 1] += c11; C[1 * ldc + 2] += c12; C[1 * ldc + 3] += c13;
	C[2 * ldc + 0] += c20; C[2 * ldc + 1] += c21; C[2 * ldc + 2] += c22; C[2 * ldc + 3] += c23;
	C[3 * ldc + 0] += c30; C[3 * ldc + 1] += c31; C[3 * ldc + 2] += c32; C[3 * ldc + 3] += c33;
}


/* Nucleo GEMM con cache blocking (C deve essere gia' azzerata) */
static void slap_blocked_gemm_(const TYPE *A, unsigned int lda,
                               const TYPE *B, unsigned int ldb,
                               TYPE *C, unsigned int ldc,
                               unsigned int m, unsigned int k_dim, unsigned int p)
{
	unsigned int r0, c0, k0, r1, c1, k1, k_len;
	unsigned int r, c, k, rr;
	TYPE a_val, sum;

	for (r0 = 0; r0 < m; r0 += SLAP_BLOCK_SIZE) {
		r1 = MIN(r0 + SLAP_BLOCK_SIZE, m);
		for (c0 = 0; c0 < p; c0 += SLAP_BLOCK_SIZE) {
			c1 = MIN(c0 + SLAP_BLOCK_SIZE, p);
			for (k0 = 0; k0 < k_dim; k0 += SLAP_BLOCK_SIZE) {
				k1 = MIN(k0 + SLAP_BLOCK_SIZE, k_dim);
				k_len = k1 - k0;

				/* Blocchi interni 4x4 nei registri */
				for (r = r0; r + 4 <= r1; r += 4) {
					for (c = c0; c + 4 <= c1; c += 4) {
						slap_micro_kernel_4x4_(
							&A[r * lda + k0], lda,
							&B[k0 * ldb + c], ldb,
							&C[r * ldc + c],  ldc,
							k_len
						);
					}
					/* Colonne residue (< 4) */
					for (; c < c1; c++) {
						for (rr = r; rr < r + 4; rr++) {
							sum = (TYPE)0.0;
							for (k = k0; k < k1; k++) {
								sum += A[rr * lda + k] * B[k * ldb + c];
							}
							C[rr * ldc + c] += sum;
						}
					}
				}

				/* Righe residue (< 4) */
				for (; r < r1; r++) {
					for (k = k0; k < k1; k++) {
						a_val = A[r * lda + k];
						for (c = c0; c < c1; c++) {
							C[r * ldc + c] += a_val * B[k * ldb + c];
						}
					}
				}
			}
		}
	}
}


/*
 * Moltiplicazione matriciale con Cache Blocking e Micro-Kernel 4x4.
 * Zero allocazioni ausiliarie oltre alla matrice risultato.
 */
mat* mat_mul_blocked(const mat *m1, const mat *m2)
{
	mat *C;

	if (!m1 || !m2) { SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
	if (m1->n_cols != m2->n_rows) { SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }

	C = mat_new(m1->n_rows, m2->n_cols); /* calloc azzera gia' C */
	if (!C) return NULL;

	slap_blocked_gemm_(m1->data, m1->n_cols,
	                   m2->data, m2->n_cols,
	                   C->data,  C->n_cols,
	                   m1->n_rows, m1->n_cols, m2->n_cols);

	SLAP_SET_ERR(SLAP_OK);
	return C;
}


/* Caso base n x n per la ricorsione di Winograd */
static void slap_wino_base_(const TYPE *A, unsigned int lda,
                            const TYPE *B, unsigned int ldb,
                            TYPE *C, unsigned int ldc,
                            unsigned int n)
{
	unsigned int r, c;

	for (r = 0; r < n; r++) {
		for (c = 0; c < n; c++) {
			C[r * ldc + c] = (TYPE)0.0;
		}
	}

	slap_blocked_gemm_(A, lda, B, ldb, C, ldc, n, n, n);
}


/* Primitive su blocchi n x n con stride arbitrario */
static void slap_wblk_add_(const TYPE *A, unsigned int lda,
                           const TYPE *B, unsigned int ldb,
                           TYPE *D, unsigned int ldd,
                           unsigned int n)
{
	unsigned int r, c;
	for (r = 0; r < n; r++) {
		for (c = 0; c < n; c++) {
			D[r * ldd + c] = A[r * lda + c] + B[r * ldb + c];
		}
	}
}

static void slap_wblk_sub_(const TYPE *A, unsigned int lda,
                           const TYPE *B, unsigned int ldb,
                           TYPE *D, unsigned int ldd,
                           unsigned int n)
{
	unsigned int r, c;
	for (r = 0; r < n; r++) {
		for (c = 0; c < n; c++) {
			D[r * ldd + c] = A[r * lda + c] - B[r * ldb + c];
		}
	}
}

/* D += S */
static void slap_wblk_acc_add_(TYPE *D, unsigned int ldd,
                               const TYPE *S, unsigned int lds,
                               unsigned int n)
{
	unsigned int r, c;
	for (r = 0; r < n; r++) {
		for (c = 0; c < n; c++) {
			D[r * ldd + c] += S[r * lds + c];
		}
	}
}

/* D -= S */
static void slap_wblk_acc_sub_(TYPE *D, unsigned int ldd,
                               const TYPE *S, unsigned int lds,
                               unsigned int n)
{
	unsigned int r, c;
	for (r = 0; r < n; r++) {
		for (c = 0; c < n; c++) {
			D[r * ldd + c] -= S[r * lds + c];
		}
	}
}

/* D = S - D */
static void slap_wblk_rsub_(TYPE *D, unsigned int ldd,
                            const TYPE *S, unsigned int lds,
                            unsigned int n)
{
	unsigned int r, c;
	for (r = 0; r < n; r++) {
		for (c = 0; c < n; c++) {
			D[r * ldd + c] = S[r * lds + c] - D[r * ldd + c];
		}
	}
}


/*
 * Nucleo ricorsivo di Strassen-Winograd (15 somme, 0 copie, 2 buffer/livello).
 */
static void slap_winograd_rec_(const TYPE *A, unsigned int lda,
                               const TYPE *B, unsigned int ldb,
                               TYPE *C, unsigned int ldc,
                               unsigned int n, TYPE *work)
{
	unsigned int h, h2;
	const TYPE *A11, *A12, *A21, *A22;
	const TYPE *B11, *B12, *B21, *B22;
	TYPE *C11, *C12, *C21, *C22;
	TYPE *W1, *W2, *next_work;

	if (n <= SLAP_WINOGRAD_THRESHOLD) {
		slap_wino_base_(A, lda, B, ldb, C, ldc, n);
		return;
	}

	h  = n >> 1;
	h2 = h * h;

	A11 = A;
	A12 = A + h;
	A21 = A + h * lda;
	A22 = A + h * lda + h;

	B11 = B;
	B12 = B + h;
	B21 = B + h * ldb;
	B22 = B + h * ldb + h;

	C11 = C;
	C12 = C + h;
	C21 = C + h * ldc;
	C22 = C + h * ldc + h;

	W1        = work;
	W2        = work + h2;
	next_work = work + 2 * h2;

	/* 1) S3 = A11 - A21, S7 = B22 - B12, C21 = P4 = S3 * S7 */
	slap_wblk_sub_(A11, lda, A21, lda, W1, h, h);
	slap_wblk_sub_(B22, ldb, B12, ldb, W2, h, h);
	slap_winograd_rec_(W1, h, W2, h, C21, ldc, h, next_work);

	/* 2) S1 = A21 + A22, S5 = B12 - B11, C22 = P5 = S1 * S5 */
	slap_wblk_add_(A21, lda, A22, lda, W1, h, h);
	slap_wblk_sub_(B12, ldb, B11, ldb, W2, h, h);
	slap_winograd_rec_(W1, h, W2, h, C22, ldc, h, next_work);

	/* 3) S2 = S1 - A11, S6 = B22 - S5, C12 = P1 = S2 * S6 */
	slap_wblk_acc_sub_(W1, h, A11, lda, h);
	slap_wblk_rsub_(W2, h, B22, ldb, h);
	slap_winograd_rec_(W1, h, W2, h, C12, ldc, h, next_work);

	/* 4) S4 = A12 - S2, C11 = P6 = S4 * B22 */
	slap_wblk_rsub_(W1, h, A12, lda, h);
	slap_winograd_rec_(W1, h, B22, ldb, C11, ldc, h, next_work);

	/* 5) S8 = S6 - B21, W1 = P7 = A22 * S8 */
	slap_wblk_acc_sub_(W2, h, B21, ldb, h);
	slap_winograd_rec_(A22, lda, W2, h, W1, h, h, next_work);

	/* 6) W2 = P2 = A11 * B11 */
	slap_winograd_rec_(A11, lda, B11, ldb, W2, h, h, next_work);

	/* 7) Ricombinazione in-place */
	slap_wblk_acc_add_(C12, ldc, W2,  h,   h);
	slap_wblk_acc_add_(C21, ldc, C12, ldc, h);
	slap_wblk_acc_add_(C12, ldc, C22, ldc, h);
	slap_wblk_acc_add_(C12, ldc, C11, ldc, h);
	slap_wblk_acc_add_(C22, ldc, C21, ldc, h);
	slap_wblk_acc_sub_(C21, ldc, W1,  h,   h);

	/* 8) C11 = P3 = A12 * B21, poi C11 += P2 */
	slap_winograd_rec_(A12, lda, B21, ldb, C11, ldc, h, next_work);
	slap_wblk_acc_add_(C11, ldc, W2, h, h);
}


/* Padding minimo divisibile per 2^d tale che padded / 2^d <= soglia */
static unsigned int slap_wino_padded_size_(unsigned int max_dim)
{
	unsigned int shift = 1;
	unsigned int rem;

	while (((max_dim - 1) / shift + 1) > SLAP_WINOGRAD_THRESHOLD) {
		if (shift > ((unsigned int)-1) / 2) return 0;
		shift <<= 1;
	}

	rem = max_dim % shift;
	if (rem == 0) return max_dim;
	if (max_dim > ((unsigned int)-1) - (shift - rem)) return 0;
	return max_dim + (shift - rem);
}


/*
 * Moltiplicazione matriciale ibrida Strassen-Winograd + Micro-Kernel 4x4.
 */
mat* mat_mul_Winograd(const mat *m1, const mat *m2)
{
	unsigned int m, k, p, max_dim, padded, padded_sq, work_elems, r;
	TYPE *work, *Ap, *Bp, *Cp;
	mat *C;

	if (!m1 || !m2) { SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
	if (m1->n_cols != m2->n_rows) { SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }

#ifdef SLAP_DOS
	return mat_mul_blocked(m1, m2);
#else
	m = m1->n_rows;
	k = m1->n_cols;
	p = m2->n_cols;

	if (m <= SLAP_WINOGRAD_THRESHOLD ||
	    k <= SLAP_WINOGRAD_THRESHOLD ||
	    p <= SLAP_WINOGRAD_THRESHOLD) {
		return mat_mul_blocked(m1, m2);
	}

	max_dim = MAX(m, MAX(k, p));
	padded  = slap_wino_padded_size_(max_dim);
	if (padded == 0 || padded > ((unsigned int)-1) / padded) {
		SLAP_SET_ERR(SLAP_ERR_OVERFLOW);
		return NULL;
	}
	padded_sq = padded * padded;
	if (padded_sq > ((unsigned int)-1) / sizeof(TYPE)) {
		SLAP_SET_ERR(SLAP_ERR_OVERFLOW);
		return NULL;
	}

	work_elems = (padded_sq / 3) * 2 + 2;
	work = (TYPE *)malloc(work_elems * sizeof(TYPE));
	if (!work) {
		SLAP_SET_ERR(SLAP_ERR_MEM);
		return NULL;
	}

	/* Percorso veloce senza padding */
	if (m == padded && k == padded && p == padded) {
		C = mat_new(m, p);
		if (!C) {
			free(work);
			return NULL;
		}
		slap_winograd_rec_(m1->data, padded, m2->data, padded,
		                   C->data, padded, padded, work);
		free(work);
		SLAP_SET_ERR(SLAP_OK);
		return C;
	}

	/* Percorso generale con zero-padding */
	Ap = (TYPE *)calloc(padded_sq, sizeof(TYPE));
	Bp = (TYPE *)calloc(padded_sq, sizeof(TYPE));
	Cp = (TYPE *)calloc(padded_sq, sizeof(TYPE));
	if (!Ap || !Bp || !Cp) {
		free(Ap);
		free(Bp);
		free(Cp);
		free(work);
		SLAP_SET_ERR(SLAP_ERR_MEM);
		return NULL;
	}

	for (r = 0; r < m; r++) {
		memcpy(&Ap[r * padded], &m1->data[r * k], k * sizeof(TYPE));
	}
	for (r = 0; r < k; r++) {
		memcpy(&Bp[r * padded], &m2->data[r * p], p * sizeof(TYPE));
	}

	slap_winograd_rec_(Ap, padded, Bp, padded, Cp, padded, padded, work);

	free(Ap);
	free(Bp);
	free(work);

	C = mat_new(m, p);
	if (!C) {
		free(Cp);
		return NULL;
	}

	for (r = 0; r < m; r++) {
		memcpy(&C->data[r * p], &Cp[r * padded], p * sizeof(TYPE));
	}

	free(Cp);
	SLAP_SET_ERR(SLAP_OK);
	return C;
#endif
}




#endif /* SLAP_STRASSEN */
// --- END: mul_Strassen.h ---
// --- BEGIN: det.h ---

TYPE mat_det(const mat *m)
{
	mat_lup *lu;
	TYPE det;
	unsigned int i;
	
//	if (m->n_rows != m->n_cols) return 0.0; // Solo matrici quadrate LO CONTROLLA LUP_SOLVE
	
	lu = mat_decomp_lup(m);
	if(!lu) return (TYPE)0.0; // Matrice singolare (non invertibile/degenere)
	
	det = (lu->num_permutations % 2 == 0) ? (TYPE)1.0 : (TYPE)-1.0; // Se il numero di permutazioni delle righe e' dispari, il segno si inverte
	for(i=0; i<lu->U->n_rows; i++)det *= lu->U->data[i * lu->U->n_cols + i];
	
	mat_lup_free(lu);
	SLAP_SUCCESS();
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

	if(!m){ SLAP_FAIL(SLAP_ERR_NULL, "mat_det_Chol", "input matrix is NULL"); return (TYPE)0.0; }
	L = mat_decomp_Chol(m);
	if(!L) return (TYPE)0.0; /* Se mat_decomp_Chol fallisce, conserva il codice e il messaggio originali */

	n = L->n_rows;
	for(i=0; i<n; i++) prod *= L->data[i * n + i]; // prodotto degli elementi della diagonale
	
	mat_free(L); /* Evita il memory leak */
	SLAP_SUCCESS();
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
	
	lu = mat_decomp_lup(m);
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
	
	lu = mat_decomp_lup(m);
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

// --- END: norm.h ---
// --- BEGIN: vec_prod.h ---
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
// --- END: vec_prod.h ---
// --- BEGIN: SPD.h ---
/*
 * Verifica se la matrice A e' Simmetrica Definita Positiva (SPD).
 * Restituisce 1 se SPD, 0 altrimenti.
 * Imposta slap_errno a SLAP_OK se il test e' stato eseguito correttamente,
 * oppure a SLAP_ERR_NULL / SLAP_ERR_DIM se l'input non e' valido.
 */
short mat_is_spd(const mat *A)
{
	unsigned int n, i, j;
	TYPE aii, ajj, aij, aji, sqrt_aii, tol;
	mat *L;

	if(!A){ SLAP_SET_ERR(SLAP_ERR_NULL); return 0; }
	if(A->n_rows != A->n_cols){ SLAP_SET_ERR(SLAP_ERR_DIM); return 0; }

	n = A->n_rows;

	/* Filtro rapido O(n): tutti gli elementi diagonali devono essere > 0 */
	for(i=0; i<n; i++){ if(A->data[i*n+i] <= SLAP_MIN_COEF){ SLAP_SET_ERR(SLAP_OK); return 0; } }

	/* Filtro rapido O(n^2) senza allocazioni:
	 * verifica simmetria e minori principali 2x2 (|A_ij| < sqrt(A_ii * A_jj)) */
	for(i=0; i<n; i++){
		aii = A->data[i*n+i];
		sqrt_aii = SLAP_SQRT(aii);

		for(j=i+1; j<n; j++){
			aij = A->data[i*n+j];
			aji = A->data[j*n+i];
			tol = SLAP_MIN_COEF * ((TYPE)1.0 + SLAP_FABS(aij) + SLAP_FABS(aji));

			if(SLAP_FABS(aij - aji) > tol){ SLAP_SET_ERR(SLAP_OK); return 0; }

			ajj = A->data[j * n + j];
			if(SLAP_FABS(aij) >= sqrt_aii * SLAP_SQRT(ajj)){ SLAP_SET_ERR(SLAP_OK); return 0; }
		}
	}

	/* Verifica definitiva O(n^3 / 3) tramite Cholesky */
	L = mat_decomp_Chol(A);
	if(!L){ SLAP_SET_ERR(SLAP_OK); return 0; }

	mat_free(L);
	SLAP_SET_ERR(SLAP_OK);
	return 1;
}
// --- END: SPD.h ---

// SOLVERS:
// --- BEGIN: solvefwd.h ---
/*
	metodi che risolvono sistemi lineari dati da matrici
	L: Lower triangular
	U: Upper triangular
*/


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


// --- END: solvefwd.h ---
// --- BEGIN: Gauss.h ---
/*
	Gauss Elimination
	Gaussian and Gauss-Jordan elimination (ANSI C89)
*/
#ifndef SLAP_GAUSS // QUESTO VIENE CHIAMATO PIU' VOLTE ????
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
// Superata da mat_ref e mat_rref (che usano pivoting scalato e gestiscono meglio slap_errno). !!!
mat *mat_GaussJordan(const mat *m)
{
	mat *r;
	unsigned int i=0, j=0, k;
	int pivot;
	
	r = mat_copy(m);
	if(!r) return NULL;
	
	while(j < r->n_cols && i < r->n_rows){
		// Find the pivot - the first non-zero entry in the first column of the matrix
		pivot = mat_pivot_maxid(r, j, i);
		if(pivot<0){ // All elements on the column are zeros
			j++; // Move to the next column without doing anything
			continue;
		}
		/* ATTENZIONE!!! si fa un cast da int a unsigned int (possibile overflow?) */
		if(pivot != (int)i) mat_swaprows(r, i, pivot); // We interchange rows moving the pivot to the first row that doesn't have already a pivot in place
		mat_row_smul_r(r, i, 1.0/r->data[i*r->n_cols+j]); // Multiply each element in the pivot row by the inverse of the pivot
		for(k=i+1; k<r->n_rows; k++){
			if(SLAP_FABS(r->data[k*r->n_cols+j]) > SLAP_ALMOST_ZERO){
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
// --- BEGIN: conjgrad.h ---
/*
	Conjugate gradient solver
*/


mat* mat_conjgrad(const mat *A, const mat *b)
{
	/* * Risolve il sistema lineare Ax = b usando il Gradiente Coniugato.
	 * A deve essere Simmetrica e Definita Positiva.
	 * x e' il vettore "initial guess" (di solito inizializzato a zero) e 
	 * conterra' il risultato finale.
	 */
	int n;
	int i, k, c, r;
	int max_iter; // Limite di sicurezza classico per CG
	mat *x, *rv, *p, *Ap; // column vector (all zero)
	short converged = 0;
	
	TYPE alpha, beta, r_dot_r, r_dot_r_new, p_Ap_dot, sum, norm_b;
	
	if(!A || !b){ SLAP_FAIL(SLAP_ERR_NULL, "mat_conjgrad", "A or b is NULL"); return NULL; }
	if(A->n_rows == 0 || A->n_rows != A->n_cols || b->n_rows != A->n_rows || b->n_cols != 1){ SLAP_FAIL(SLAP_ERR_DIM, "mat_conjgrad", "incompatible matrix/vector dimensions"); return NULL; }
	
	n = A->n_rows;
	max_iter = n * 2;
	
	x  = mat_new(n, 1);
	rv = mat_new(1, n); // Allocazioni iniziali (vengono fatte UNA SOLA VOLTA)
	p  = mat_new(1, n); // vettori riga sono piu' veloci in row-major
	Ap = mat_new(1, n); 
	if(!x || !rv || !p || !Ap){ mat_free(x); mat_free(rv); mat_free(p); mat_free(Ap); return NULL; }
	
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
	norm_b  = SLAP_SQRT(r_dot_r); // Prima del ciclo calcola la norma di b
	if(norm_b == (TYPE)0.0){
		mat_free(rv);
		mat_free(p);
		mat_free(Ap);
		SLAP_SUCCESS();
		return x;
	}
	
	/* controllo rapido $O(n)$ prima del ciclo per scartare subito matrici con elementi
	diagonali $\le 0$ (condizione necessaria affinché una matrice sia SPD) */
//	for(i=0; i<n; i++){
//		if(A->data[i*n + i] <= SLAP_MIN_COEF){
//			SLAP_FAIL(SLAP_ERR_NOT_SPD, "mat_conjgrad", "non-positive diagonal entry");
//			return NULL;
//		}
//	}
	// controllo costoso (ma funziona "sicuramente"):
	if(!mat_is_spd(A)){
		SLAP_FAIL(SLAP_ERR_NOT_SPD, "mat_conjgrad", "non-positive diagonal entry");
		return NULL;
	}
	
	// CICLO PRINCIPALE
	for(k=0; k<max_iter; k++){
		
		if(sqrt(r_dot_r) / norm_b < SLAP_MIN_COEF){ converged = 1; break; } // Condizione di uscita: il residuo e' abbastanza vicino a zero?
		// in questo caso SLAP_MIN_COEF e' usata come una tolleranza normalizzata
		
		// -----------------------------------------------------------
		// CALCOLO DI Ap = A * p (INLINE E IN-PLACE)
		// -----------------------------------------------------------
		// Niente chiamate a funzione, niente malloc. Calcolo puro.
		for(r=0; r<n; r++){
			sum = (TYPE)0.0;
			for(c=0; c<n; c++) sum += A->data[r*n+c] * p->data[c];
			Ap->data[r] = sum; // Scriviamo nel vettore pre-allocato!
		}
		// -----------------------------------------------------------
		
		p_Ap_dot = mat_dot(p, Ap); // Prodotto scalare p^T * A * p
		if(p_Ap_dot <= SLAP_ALMOST_ZERO){ // Sicurezza per evitare divisioni per zero se la matrice e' malcondizionata
			mat_free(x);
			mat_free(rv);
			mat_free(p);
			mat_free(Ap);
			SLAP_FAIL(SLAP_ERR_NOT_SPD, "mat_conjgrad", "matrix is not positive-definite");
			return NULL;
		}
//		if (fabs(p_Ap_dot) < SLAP_ALMOST_ZERO) break;
		
		alpha = r_dot_r / p_Ap_dot; // alpha = (r^T * r) / (p^T * A * p)
		
		// AGGIORNAMENTO VETTORIALE INLINE
		// Sostituisce mat_add, mat_sub, mat_scale risparmiando 4 allocazioni a ciclo!
		for(i=0; i<n; i++){
			x ->data[i] += alpha * p->data[i];  // x_{k+1} = x_k + alpha * p_k
			rv->data[i] -= alpha * Ap->data[i]; // r_{k+1} = r_k - alpha * A * p_k
		}
		r_dot_r_new = mat_dot(rv, rv); // r_{k+1}^T * r_{k+1}
		/* conviene spostare il controllo di convergenza subito dopo r_dot_r_new = mat_dot(rv, rv); 
		per uscire prima di aggiornare beta e p quando il residuo e' gia' sotto soglia.*/
		if(SLAP_SQRT(r_dot_r_new) / norm_b < SLAP_MIN_COEF){
			converged = 1;
			break;
		}
		
		// AGGIORNAMENTO DIREZIONE INLINE
		beta = r_dot_r_new / r_dot_r; // beta = (r_{k+1}^T * r_{k+1}) / (r_k^T * r_k)
		for(i=0; i<n; i++) p->data[i] = rv->data[i] + beta * p->data[i]; // p_{k+1} = r_{k+1} + beta * p_k
		r_dot_r = r_dot_r_new; // Prepariamo r_dot_r per il prossimo ciclo
	}
	
	// Pulizia finale della memoria
	mat_free(rv);
	mat_free(p);
	mat_free(Ap);
	
	if(!converged) SLAP_FAIL(SLAP_ERR_CONVERGENCE, "mat_conjgrad", "failed to converge within max_iter");
	else SLAP_SUCCESS();
	
	return x;
}


//SLAP_INLINE TYPE first_member(mat *m){ return m->data[0]; }
//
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


// --- END: conjgrad.h ---
// --- BEGIN: LUp.h ---


mat *solve_lu(const mat *m, const mat *b)
{
	// sarebbe meglio "mat_solve_lup" come nome
	mat_lup *lu = mat_decomp_lup(m);
	if(!lu) return NULL; // GESTIRE MEGLIO L'ERRORE?
	mat *x = mat_solve_lup(lu, b);
	mat_lup_free(lu); // libera memoria per non avere memory-leak
	return x;
}



// --- END: LUp.h ---
// --- BEGIN: QR.h ---

mat *solve_qr(const mat *m, const mat *b)
{
	// sarebbe meglio "mat_solve_lup" come nome
	mat_qr *qr = mat_decomp_qr(m);
	if(!qr) return NULL; // GESTIRE MEGLIO L'ERRORE?
	mat *x = mat_solve_qr(qr, b);
	mat_qr_free(qr); // libera memoria per non avere memory-leak
	return x;
}

// --- END: QR.h ---

// EIGEN:
// --- BEGIN: eigen_qr.h ---
/*
	Eigen-analysis using QR decomposition
*/


mat* eigen_qr(const mat *m, TYPE tolerance, unsigned int max_iter)
{
	/* l'algoritmo QR base senza shift funziona bene per matrici simmetriche 
	(autovalori reali), ma su matrici generiche con autovalori complessi coniugati 
	(come una matrice di rotazione) gli elementi sottodiagonali oscillano senza mai andare a zero, 
	consumando sempre tutte le max_iter iterazioni. 
	Tienilo a mente nei test finché non aggiungerai la riduzione di Hessenberg e lo shift di Wilkinson. */
	mat *A, *A_next, *diag;
	mat_qr *qr;
	TYPE mu, tol;
	unsigned int n, i, r, c;
	short converged = 0;
	
	if(!m){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
	if(m->n_rows != m->n_cols){ SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; } // ERROR!! not square matrix
	
	n = m->n_rows;
	tol = (tolerance > (TYPE)0.0) ? tolerance : SLAP_MIN_COEF;
	if(max_iter == 0) max_iter = 1000;
	
	A = mat_copy(m);
	if(!A) return NULL; // niente codice di errore???
	
	for(i=0; i<max_iter; i++){
		/* Shift di Rayleigh: mu = A[n-1, n-1] 
		aggiunge lo shift di Rayleigh ($\mu = A_{n-1, n-1}$): sottrae $\mu I$ prima della QR 
		e lo riaggiunge dopo R * Q. Questo mantiene il codice semplicissimo ma velocizza 
		nettamente la convergenza sugli autovalori reali.*/
		// + exceptional shift su diagonale nulla
		mu = A->data[(n-1)*n+(n-1)];
		if(i>0 && (i%10)==0 && SLAP_FABS(mu) <= tol) mu = SLAP_FABS(A->data[(n-1)*n+(n-2)]) + (TYPE)0.5;
		for(r=0; r<n; r++) A->data[r*n+r] -= mu;
		
		qr = mat_decomp_qr(A);
		if(!qr){
			/* Se A - mu*I e' singolare, ritenta senza shift */
			for(r=0; r<n; r++) A->data[r * n + r] += mu;
			mu = (TYPE)0.0;
			qr = mat_decomp_qr(A);
			if(!qr){ mat_free(A); return NULL; }
		}
		A_next = mat_mul(qr->R, qr->Q); // new A matrix for i-th step
		mat_qr_free(qr); // free used memory for QR decomposition
		mat_free(A); // avoid memory leakage
		if(!A_next) return NULL;
		A = A_next; // update A matrix for i-th step
		
		/* Ripristina lo shift: A = R*Q + mu*I */
		for(r=0; r<n; r++) A->data[r*n + r] += mu;
		
		/* Controlla la parte sotto la diagonale principale */
		converged = 1; // Assumiamo sia convergente
		// Esaminiamo solo la parte SOTTO la diagonale principale
		for(c=0; c<n-1; c++){
			for(r=c+1; r<n; r++){
				if(SLAP_FABS(A->data[r*n+c]) > tol) {
					converged = 0; // Trovato un elemento troppo grande, non ha ancora finito!
					break; 
				}
			}
			if(!converged) break;
		}

		if(converged) {
			#if SLAP_DEBUG
			printf("QR Autovalori convergenza raggiunta in %d iterazioni.\n", i+1);
			#endif
			break;
		}
	}
//	mat_print(A);
	diag = mat_get_diag(A);
	mat_free(A); // libera la memoria prima di uscire
	
	if(!diag) return NULL;
	if(!converged) SLAP_SET_ERR(SLAP_ERR_CONVERGENCE);
	else SLAP_SET_ERR(SLAP_OK);
    
	return diag;
}


// --- END: eigen_qr.h ---
// --- BEGIN: eigen_iterative.h ---
/*
	Eigen-analysis using iterative methods
*/



TYPE eigen_power_method(const mat *A, mat *eigenvec_out, TYPE tolerance, unsigned int max_iter) 
{
	/* * Trova l'autovalore dominante e il suo autovettore.
	 * A: Matrice quadrata
	 * eigenvec_out: (Opzionale) Vettore colonna pre-allocato nx1 dove salvare l'autovettore
	 * tolerance: Tolleranza per la convergenza (es. 1e-6)
	 * max_iter: Limite di sicurezza (es. 1000)
	 */
	unsigned int n, i, r, c, iter;
	mat *v, *w;
	TYPE lambda = (TYPE)0.0, lambda_old = (TYPE)0.0, norm, tol;
	short converged = 0;
	
	if(!A){ SLAP_SET_ERR(SLAP_ERR_NULL); return (TYPE)0.0; }
	if(A->n_rows != A->n_cols){ SLAP_SET_ERR(SLAP_ERR_DIM); return (TYPE)0.0; } // Solo matrici quadrate
	
	n = A->n_rows;
	tol = (tolerance > (TYPE)0.0) ? tolerance : SLAP_MIN_COEF;
	if(max_iter == 0) max_iter = 1000;
	
	v = mat_new(n, 1);
	w = mat_new(n, 1);
	if(!v || !w){ mat_free(v); mat_free(w); SLAP_SET_ERR(SLAP_ERR_MEM); return (TYPE)0.0; } // errore: non riesce ad allocare i vettori

	// Inizializziamo il vettore v con tutti 1.0 e lo normalizziamo
//	for(i=0; i<n; i++) v->data[i] = 1.0;
	/* inizializza v con valori non tutti uguali per evitare che v sia ortogonale 
	all'autovettore dominante su matrici simmetriche. */
	for(i=0; i<n; i++) v->data[i] = (TYPE)(1.0 + 0.1 * (double)i);
	norm = mat_l2norm(v);
	for(i=0; i<n; i++) v->data[i] /= norm; // versore (normalizzato)

	for(iter=0; iter<max_iter; iter++){
		
		// w = A * v (Fatto "inline" per evitare malloc/free lente in DOS)
		for(r=0; r<n; r++){
			w->data[r] = 0.0;
			for(c=0; c<n; c++){
				w->data[r] += A->data[r*n+c] * v->data[c];
			}
		}

		// 3. Calcolo del Quoziente di Rayleigh (lambda = v^T * w)
		lambda = (TYPE)0.0;
		for(i=0; i<n; i++) lambda += v->data[i] * w->data[i];

		// Controllo di convergenza relativo
		if(iter>0 && SLAP_FABS(lambda - lambda_old) <= tol * ((TYPE)1.0 + SLAP_FABS(lambda))){
			converged = 1;
			break;
		}
		lambda_old = lambda;

		// Normalizziamo w per ottenere il nuovo v
		norm = mat_l2norm(w);
		if(norm < SLAP_ALMOST_ZERO){ // Evita divisioni per zero
			lambda = (TYPE)0.0;
			converged = 1;
			break;
		}
		for(i=0; i<n; i++) v->data[i] = w->data[i] / norm;
	}

	// Se l'utente ha passato un vettore output, salviamo l'autovettore
	if(eigenvec_out && eigenvec_out->n_rows == n && eigenvec_out->n_cols == 1) {
		for(i=0; i<n; i++) eigenvec_out->data[i] = v->data[i];
	}

	mat_free(v);
	mat_free(w);
	
	if(!converged) SLAP_SET_ERR(SLAP_ERR_CONVERGENCE);
	else SLAP_SET_ERR(SLAP_OK); // tutto ok.
    
	return lambda;
}


/*
 * Helper interno per eigen_subspace_iter:
 * Dato un autovalore reale 'lambda' di S (k x k) e la sua occorrenza 'occ_idx'
 * (0 per la prima occorrenza, 1 per la seconda se l'autovalore e' doppio, ecc.),
 * trova il corrispondente autovettore linearmente indipendente y di (S - lambda*I)y = 0
 * tramite eliminazione di Gauss con pivoting parziale.
 */
static void slap_small_nullvec_(unsigned int k, const TYPE *S, TYPE lambda,
                                unsigned int occ_idx, TYPE *y, TYPE tol)
{
	unsigned int i, j, r, c, piv_row, row, col, rank, free_count, target_free;
	unsigned int *piv_cols, *free_cols;
	TYPE *M, max_val, val, factor, sum, norm, thresh;

	for (i = 0; i < k; i++) y[i] = (TYPE)0.0;
	if (k == 0) return;
	if (k == 1) { y[0] = (TYPE)1.0; return; }

	M         = (TYPE *)malloc(k * k * sizeof(TYPE));
	piv_cols  = (unsigned int *)malloc(k * sizeof(unsigned int));
	free_cols = (unsigned int *)malloc(k * sizeof(unsigned int));
	if (!M || !piv_cols || !free_cols) {
		free(M); free(piv_cols); free(free_cols);
		y[occ_idx % k] = (TYPE)1.0;
		return;
	}

	/* M = S - lambda * I e stima della norma per la soglia di rango */
	max_val = (TYPE)0.0;
	for (i = 0; i < k * k; i++) {
		M[i] = S[i];
		if (SLAP_FABS(S[i]) > max_val) max_val = SLAP_FABS(S[i]);
	}
	for (i = 0; i < k; i++) {
		M[i * k + i] -= lambda;
		if (SLAP_FABS(M[i * k + i]) > max_val) max_val = SLAP_FABS(M[i * k + i]);
	}
	thresh = (tol > (TYPE)0.0 ? tol : SLAP_MIN_COEF) * ((TYPE)1.0 + max_val) * (TYPE)10.0;

	/* Riduzione a gradini (RREF parziale) con individuazione delle colonne pivot e libere */
	row = 0;
	rank = 0;
	free_count = 0;
	for (col = 0; col < k; col++) {
		if (row >= k) {
			free_cols[free_count++] = col;
			continue;
		}
		piv_row = row;
		max_val = SLAP_FABS(M[row * k + col]);
		for (r = row + 1; r < k; r++) {
			val = SLAP_FABS(M[r * k + col]);
			if (val > max_val) { max_val = val; piv_row = r; }
		}
		if (max_val <= thresh) {
			free_cols[free_count++] = col;
			continue;
		}
		if (piv_row != row) {
			for (j = col; j < k; j++) SLAP_SWAP(M[row * k + j], M[piv_row * k + j]);
		}
		piv_cols[rank] = col;
		for (r = row + 1; r < k; r++) {
			factor = M[r * k + col] / M[row * k + col];
			M[r * k + col] = (TYPE)0.0;
			for (j = col + 1; j < k; j++) M[r * k + j] -= factor * M[row * k + j];
		}
		row++;
		rank++;
	}

	/* Se per arrotondamenti numerici nessuna colonna e' scesa sotto soglia, usa l'ultima */
	if (free_count == 0) {
		free_cols[0] = k - 1;
		free_count = 1;
		if (rank == k) rank = k - 1;
	}

	/* Seleziona la variabile libera corrispondente all'occorrenza 'occ_idx' */
	target_free = free_cols[occ_idx % free_count];
	y[target_free] = (TYPE)1.0;

	/* Sostituzione all'indietro sulle righe pivot */
	for (i = rank; i-- > 0; ) {
		c = piv_cols[i];
		sum = (TYPE)0.0;
		for (j = c + 1; j < k; j++) sum += M[i * k + j] * y[j];
		if (SLAP_FABS(M[i * k + c]) > SLAP_ALMOST_ZERO) {
			y[c] = -sum / M[i * k + c];
		}
	}

	/* Normalizzazione L2 */
	sum = (TYPE)0.0;
	for (i = 0; i < k; i++) sum += y[i] * y[i];
	norm = SLAP_SQRT(sum);
	if (norm > SLAP_ALMOST_ZERO) {
		for (i = 0; i < k; i++) y[i] /= norm;
	}

	free(M);
	free(piv_cols);
	free(free_cols);
}



/*
 * Calcola i 'k' autovalori dominanti (reali) e i relativi autovettori
 * tramite Simultaneous Subspace Iteration (Block Power Method + QR).
 * - eigenvecs_out: se != NULL, riceve una matrice n x k allocata con gli autovettori
 * Ritorna un vettore colonna k x 1 con gli autovalori.

Invece di calcolare gli autovalori uno alla volta con la deflazione (che accumula errori numerici 
su matrici non simmetriche), la Subspace Iteration evolve contemporaneamente un blocco di $k$ vettori 
ortonormali $V \in \mathbb{R}^{n \times k}$ applicando ripetutamente $Z = A V$ e ri-ortogonalizzando 
con la tua mat_decomp_qr.

Restituisce i $k$ autovalori dominanti (in modulo) e, opzionalmente, la matrice $n \times k$ dei 
corrispondenti autovettori (esatti per matrici simmetriche; base di Schur per matrici generiche).

 */
mat* eigen_subspace_iter(const mat *A, unsigned int k, mat **eigenvecs_out, TYPE tolerance, unsigned int max_iter)
{
	unsigned int n, i, j, m, p, pass, iter, max_idx, occ_idx;
	mat *V, *Z, *S_mat, *qr_eigs, *eigvals, *eigvecs;
	mat_qr *qr;
	TYPE *S, *y;
	TYPE tol, a_norm_sq, a_norm, sub_err_sq, sub_err, diff, sum, denom, dot, eq_tol;
	short converged = 0;

	if (!A) { SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
	if (A->n_rows != A->n_cols) { SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }

	n = A->n_rows;
	if (k == 0 || k > n) { SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }

	tol = (tolerance > (TYPE)0.0) ? tolerance : SLAP_MIN_COEF;
	if (max_iter == 0) max_iter = 1000;

	/* Norma di Frobenius di A per il test di arresto relativo */
	a_norm_sq = (TYPE)0.0;
	for (i = 0; i < n * n; i++) a_norm_sq += A->data[i] * A->data[i];
	a_norm = SLAP_SQRT(a_norm_sq);
	if (a_norm < SLAP_ALMOST_ZERO) a_norm = (TYPE)1.0;

	V = mat_new(n, k);
	eigvals = mat_new(k, 1);
	S = (TYPE *)malloc(k * k * sizeof(TYPE));
	if (!V || !eigvals || !S) {
		mat_free(V); mat_free(eigvals); free(S);
		SLAP_SET_ERR(SLAP_ERR_MEM);
		return NULL;
	}

	/* Inizializza V con colonne linearmente indipendenti e ortonormalizza */
	for (i = 0; i < n; i++) {
		for (j = 0; j < k; j++) {
			V->data[i * k + j] = (i == j) ? (TYPE)1.0 : (TYPE)0.05 / (TYPE)(i + j + 1);
		}
	}
	qr = mat_decomp_qr(V);
	mat_free(V);
	if (!qr) { mat_free(eigvals); free(S); return NULL; }
	V = qr->Q;
	qr->Q = NULL;
	mat_qr_free(qr);

	for (iter = 0; iter < max_iter; iter++) {
		/* Z = A * V (n x k) */
		Z = mat_mul(A, V);
		if (!Z) { mat_free(V); mat_free(eigvals); free(S); return NULL; }

		/* S = V^T * Z (k x k) */
		for (i = 0; i < k; i++) {
			for (j = 0; j < k; j++) {
				sum = (TYPE)0.0;
				for (m = 0; m < n; m++) sum += V->data[m * k + i] * Z->data[m * k + j];
				S[i * k + j] = sum;
			}
		}

		/* Verifica invarianza del sottospazio: ||A*V - V*S||_F / ||A||_F */
		sub_err_sq = (TYPE)0.0;
		for (m = 0; m < n; m++) {
			for (j = 0; j < k; j++) {
				sum = (TYPE)0.0;
				for (i = 0; i < k; i++) sum += V->data[m * k + i] * S[i * k + j];
				diff = Z->data[m * k + j] - sum;
				sub_err_sq += diff * diff;
			}
		}
		sub_err = SLAP_SQRT(sub_err_sq) / a_norm;

		if (iter > 0 && sub_err <= tol) {
			mat_free(Z);
			converged = 1;
			break;
		}

		/* Ortonormalizzazione di Z -> nuovo V */
		qr = mat_decomp_qr(Z);
		mat_free(Z);
		if (!qr) { mat_free(V); mat_free(eigvals); free(S); return NULL; }
		mat_free(V);
		V = qr->Q;
		qr->Q = NULL;
		mat_qr_free(qr);
	}

	/* Estrazione degli autovalori della piccola matrice S (k x k) */
	if (k == 1) {
		eigvals->data[0] = S[0];
	} else if (k == 2) {
		TYPE tr     = S[0] + S[3];
		TYPE diff_d = S[0] - S[3];
		TYPE disc   = diff_d * diff_d + (TYPE)4.0 * S[1] * S[2];
		TYPE root   = (disc > (TYPE)0.0) ? SLAP_SQRT(disc) : (TYPE)0.0;
		TYPE l1     = (TYPE)0.5 * (tr + root);
		TYPE l2     = (TYPE)0.5 * (tr - root);

		if (SLAP_FABS(l1) >= SLAP_FABS(l2)) {
			eigvals->data[0] = l1;
			eigvals->data[1] = l2;
		} else {
			eigvals->data[0] = l2;
			eigvals->data[1] = l1;
		}
	} else {
		S_mat = mat_init(k, k, S);
		if (!S_mat) { mat_free(V); mat_free(eigvals); free(S); return NULL; }

		qr_eigs = eigen_qr(S_mat, tol * (TYPE)0.01, 1000);
		mat_free(S_mat);
		if (!qr_eigs) {
			mat_free(V); mat_free(eigvals); free(S);
			return NULL;
		}
		for (i = 0; i < k; i++) eigvals->data[i] = qr_eigs->data[i];
		mat_free(qr_eigs);

		/* Ordina gli autovalori per modulo decrescente */
		for (i = 0; i < k - 1; i++) {
			max_idx = i;
			for (j = i + 1; j < k; j++) {
				if (SLAP_FABS(eigvals->data[j]) > SLAP_FABS(eigvals->data[max_idx])) {
					max_idx = j;
				}
			}
			if (max_idx != i) {
				SLAP_SWAP(eigvals->data[i], eigvals->data[max_idx]);
			}
		}
	}

	/* Ricostruzione degli autovettori con supporto a molteplicita' > 1 */
	if (eigenvecs_out) {
		eigvecs = mat_new(n, k);
		y = (TYPE *)malloc(k * sizeof(TYPE));
		if (!eigvecs || !y) {
			mat_free(eigvecs); free(y);
			mat_free(V); mat_free(eigvals); free(S);
			SLAP_SET_ERR(SLAP_ERR_MEM);
			return NULL;
		}

		eq_tol = SLAP_SQRT(tol) * ((TYPE)1.0 + a_norm);

		for (j = 0; j < k; j++) {
			/* Conta quante volte lo stesso autovalore e' gia' apparso in 0..j-1 */
			occ_idx = 0;
			for (p = 0; p < j; p++) {
				if (SLAP_FABS(eigvals->data[p] - eigvals->data[j]) <= eq_tol) {
					occ_idx++;
				}
			}

			slap_small_nullvec_(k, S, eigvals->data[j], occ_idx, y, tol);

			/* x_j = V * y_j */
			for (m = 0; m < n; m++) {
				sum = (TYPE)0.0;
				for (i = 0; i < k; i++) sum += V->data[m * k + i] * y[i];
				eigvecs->data[m * k + j] = sum;
			}

			/* Se autovalore ripetuto, ortogonalizza x_j contro i precedenti dello stesso autospazio */
			if (occ_idx > 0) {
				for (pass = 0; pass < 2; pass++) {
					for (p = 0; p < j; p++) {
						if (SLAP_FABS(eigvals->data[p] - eigvals->data[j]) <= eq_tol) {
							dot = (TYPE)0.0;
							for (m = 0; m < n; m++) {
								dot += eigvecs->data[m * k + p] * eigvecs->data[m * k + j];
							}
							for (m = 0; m < n; m++) {
								eigvecs->data[m * k + j] -= dot * eigvecs->data[m * k + p];
							}
						}
					}
				}
			}

			/* Normalizzazione L2 della colonna j di eigvecs */
			sum = (TYPE)0.0;
			for (m = 0; m < n; m++) {
				diff = eigvecs->data[m * k + j];
				sum += diff * diff;
			}
			denom = SLAP_SQRT(sum);
			if (denom > SLAP_ALMOST_ZERO) {
				for (m = 0; m < n; m++) eigvecs->data[m * k + j] /= denom;
			}
		}

		free(y);
		mat_free(V);
		*eigenvecs_out = eigvecs;
	} else {
		mat_free(V);
	}

	free(S);

	if (!converged) SLAP_SET_ERR(SLAP_ERR_CONVERGENCE);
	else SLAP_SET_ERR(SLAP_OK);

	return eigvals;
}

//mat* eigen_subspace_iter_old(const mat *A, unsigned int k, mat **eigenvecs_out, TYPE tolerance, unsigned int max_iter)
//{
//	unsigned int n, i, j, m, iter;
//	unsigned int max_idx;
//	mat *V, *Z, *eigvals, *eigvecs;
//	mat *S_mat, *qr_eigs;
//	mat_qr *qr;
//	TYPE *S, *y;
//	TYPE tol, a_norm_sq, a_norm, sub_err_sq, sub_err, lower_err, diff, sum, denom;
//	short converged = 0;
//
//	if(!A){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
//	if(A->n_rows != A->n_cols){ SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }
//
//	n = A->n_rows;
//	if(k==0 || k>n){ SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }
//
//	tol = (tolerance > (TYPE)0.0) ? tolerance : SLAP_MIN_COEF;
//	if(max_iter == 0) max_iter = 1000;
//
//	/* Norma di Frobenius di A per il test di arresto relativo */
//	a_norm_sq = (TYPE)0.0;
//	for(i=0; i<n*n; i++) a_norm_sq += A->data[i] * A->data[i];
//	a_norm = SLAP_SQRT(a_norm_sq);
//	if(a_norm < SLAP_ALMOST_ZERO) a_norm = (TYPE)1.0;
//
//	V = mat_new(n, k);
//	eigvals = mat_new(k, 1);
//	S = (TYPE*)malloc(k*k * sizeof(TYPE));
//	if(!V || !eigvals || !S){ mat_free(V); mat_free(eigvals); free(S); SLAP_SET_ERR(SLAP_ERR_MEM); return NULL; }
//
//	/* Inizializza V con colonne linearmente indipendenti e ortonormalizza */
//	for(i=0; i<n; i++) for(j=0; j<k; j++) V->data[i*k+j] = (i==j) ? (TYPE)1.0 : (TYPE)0.05 / (TYPE)(i+j+1);
//	qr = mat_decomp_qr(V);
//	mat_free(V);
//	if(!qr){ mat_free(eigvals); free(S); return NULL; }
//	V = qr->Q;
//	qr->Q = NULL;
//	mat_qr_free(qr);
//
//	for(iter=0; iter<max_iter; iter++){
//		/* Z = A * V (n x k) */
//		Z = mat_mul(A, V);
//		if(!Z){ mat_free(V); mat_free(eigvals); free(S); return NULL; }
//
//		/* S = V^T * Z (k x k) */
//		for(i=0; i<k; i++){
//			for(j=0; j<k; j++){
//				sum = (TYPE)0.0;
//				for(m=0; m<n; m++) sum += V->data[m*k+i] * Z->data[m*k+j];
//				S[i*k+j] = sum;
//			}
//			eigvals->data[i] = S[i*k+i];
//		}
//
//		/* 1. Verifica invarianza del sottospazio: ||A*V - V*S||_F / ||A||_F */
//		sub_err_sq = (TYPE)0.0;
//		for(m=0; m<n; m++){
//			for(j=0; j<k; j++){
//				sum = (TYPE)0.0;
//				for(i=0; i<k; i++) sum += V->data[m*k+i] * S[i*k+j];
//				diff = Z->data[m * k + j] - sum;
//				sub_err_sq += diff * diff;
//			}
//		}
//		sub_err = SLAP_SQRT(sub_err_sq) / a_norm;
//
//		/* 2. Verifica triangolarita' superiore di S (forma reale di Schur) */
//		lower_err = (TYPE)0.0;
//		for(i=1; i<k; i++){
//			for(j=0; j<i; j++){
//				diff = SLAP_FABS(S[i*k+j]) / a_norm;
//				if(diff > lower_err) lower_err = diff;
//			}
//		}
//
////		if(iter>0 && sub_err<=tol && lower_err <= tol){
//		if(iter>0 && sub_err<=tol){
//			mat_free(Z);
//			converged = 1;
//			break;
//		}
//
//		/* Ortonormalizzazione di Z -> nuovo V */
//		qr = mat_decomp_qr(Z);
//		mat_free(Z);
//		if(!qr){ mat_free(V); mat_free(eigvals); free(S); return NULL; }
//		mat_free(V);
//		V = qr->Q;
//		qr->Q = NULL;
//		mat_qr_free(qr);
//	}
//	
//	/* Estrazione degli autovalori della piccola matrice S (k x k) */
//	if (k == 1) {
//		eigvals->data[0] = S[0];
//	} else if (k == 2) {
//		/* Formula chiusa esatta per 2x2: risolve istantaneamente anche autovalori opposti (+lam, -lam) */
//		// TUTTAVIA NON CREDO RISOLVA IN GENERALE! per esempio se gli autovalori sono (+lam +lam -lam -lam)...
//		TYPE tr   = S[0] + S[3];
//		TYPE diff_d = S[0] - S[3];
//		TYPE disc = diff_d * diff_d + (TYPE)4.0 * S[1] * S[2];
//		TYPE root = (disc > (TYPE)0.0) ? SLAP_SQRT(disc) : (TYPE)0.0;
//		TYPE l1   = (TYPE)0.5 * (tr + root);
//		TYPE l2   = (TYPE)0.5 * (tr - root);
//
//		if (SLAP_FABS(l1) >= SLAP_FABS(l2)) {
//			eigvals->data[0] = l1;
//			eigvals->data[1] = l2;
//		} else {
//			eigvals->data[0] = l2;
//			eigvals->data[1] = l1;
//		}
//	} else {
//		S_mat = mat_init(k, k, S);
//		if (!S_mat) { mat_free(V); mat_free(eigvals); free(S); return NULL; }
//
//		qr_eigs = eigen_qr(S_mat, tol * (TYPE)0.01, 1000);
//		mat_free(S_mat);
//		if (!qr_eigs) {
//			mat_free(V); mat_free(eigvals); free(S);
//			return NULL;
//		}
//		for (i = 0; i < k; i++) eigvals->data[i] = qr_eigs->data[i];
//		mat_free(qr_eigs);
//
//		/* Ordina gli autovalori per modulo decrescente */
//		for (i = 0; i < k - 1; i++) {
//			max_idx = i;
//			for (j = i + 1; j < k; j++) {
//				if (SLAP_FABS(eigvals->data[j]) > SLAP_FABS(eigvals->data[max_idx])) {
//					max_idx = j;
//				}
//			}
//			if (max_idx != i) {
//				SLAP_SWAP(eigvals->data[i], eigvals->data[max_idx]);
//			}
//		}
//	}
//	/* A questo punto S è già triangolare superiore con gli autovalori ordinati 
//	sulla diagonale (es. [5, -5]) e V è già ruotata nella base di Schur corrispondente, 
//	quindi il blocco if (eigenvecs_out) { ... } successivo funzionerà senza alcuna altra modifica. */
//	
//	/* Ricostruzione degli autovettori: per ogni lambda_j trova y_j di S, poi x_j = V * y_j */
//	if(eigenvecs_out){
//		eigvecs = mat_new(n, k);
//		y = (TYPE*)malloc(k * sizeof(TYPE));
//		if(!eigvecs || !y){ mat_free(eigvecs); free(y); mat_free(V); mat_free(eigvals); free(S); SLAP_SET_ERR(SLAP_ERR_MEM); return NULL; }
//
//		/* Calcola gli autovettori y_j della matrice triangolare superiore S
//		 * e li proietta nello spazio originale: x_j = V * y_j */
//		for(j=0; j<k; j++){
////			for(i=0; i<k; i++) y[i] = (TYPE)0.0;
////			y[j] = (TYPE)1.0;
////
////			for(i=j; i-->0; ){
////				sum = (TYPE)0.0;
////				for(m=i+1; m<=j; m++) sum += S[i*k+m] * y[m];
////				denom = S[i*k+i] - S[j*k+j];
////				if(SLAP_FABS(denom) > tol * a_norm) y[i] = -sum / denom;
////				else y[i] = (TYPE)0.0;
////			}
//			slap_small_nullvec_(k, S, eigvals->data[j], y);
//
//			/* x_j = sum_{i=0..j} y[i] * V[:, i] PER IL VECCHIO CODICE */
//			/* x_j = V * y_j */
//			for(m=0; m<n; m++){
//				sum = (TYPE)0.0;
//				for(i=0; i<k; i++) sum += V->data[m*k+i] * y[i];
//				eigvecs->data[m * k + j] = sum;
//			}
//
//			/* Normalizzazione L2 della colonna j di eigvecs */
//			sum = (TYPE)0.0;
//			for(m=0; m<n; m++){
//				diff = eigvecs->data[m*k+j];
//				sum += diff * diff;
//			}
//			denom = SLAP_SQRT(sum);
//			if(denom > SLAP_ALMOST_ZERO) for(m=0; m<n; m++) eigvecs->data[m*k+j] /= denom;
//		}
//
//		free(y);
//		mat_free(V);
//		*eigenvecs_out = eigvecs;
//	} else {
//		mat_free(V);
//	}
//
//	free(S);
//
//	if(!converged) SLAP_SET_ERR(SLAP_ERR_CONVERGENCE);
//	else SLAP_SET_ERR(SLAP_OK);
//
//	return eigvals;
//}

// vecchia versione che non usa la funzione "slap_small_nullvec_"
//mat* eigen_subspace_iter(const mat *A, unsigned int k, mat **eigenvecs_out, TYPE tolerance, unsigned int max_iter)
//{
//	unsigned int n, i, j, m, iter;
//	mat *V, *Z, *eigvals, *eigvecs;
//	mat_qr *qr;
//	TYPE *S, *y;
//	TYPE tol, a_norm_sq, a_norm, sub_err_sq, sub_err, lower_err, diff, sum, denom;
//	short converged = 0;
//
//	if(!A){ SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
//	if(A->n_rows != A->n_cols){ SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }
//
//	n = A->n_rows;
//	if(k==0 || k>n){ SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }
//
//	tol = (tolerance > (TYPE)0.0) ? tolerance : SLAP_MIN_COEF;
//	if(max_iter == 0) max_iter = 1000;
//
//	/* Norma di Frobenius di A per il test di arresto relativo */
//	a_norm_sq = (TYPE)0.0;
//	for(i=0; i<n*n; i++) a_norm_sq += A->data[i] * A->data[i];
//	a_norm = SLAP_SQRT(a_norm_sq);
//	if(a_norm < SLAP_ALMOST_ZERO) a_norm = (TYPE)1.0;
//
//	V = mat_new(n, k);
//	eigvals = mat_new(k, 1);
//	S = (TYPE*)malloc(k*k * sizeof(TYPE));
//	if(!V || !eigvals || !S){ mat_free(V); mat_free(eigvals); free(S); SLAP_SET_ERR(SLAP_ERR_MEM); return NULL; }
//
//	/* Inizializza V con colonne linearmente indipendenti e ortonormalizza */
//	for(i=0; i<n; i++) for(j=0; j<k; j++) V->data[i*k+j] = (i==j) ? (TYPE)1.0 : (TYPE)0.05 / (TYPE)(i+j+1);
//	qr = mat_decomp_qr(V);
//	mat_free(V);
//	if(!qr){ mat_free(eigvals); free(S); return NULL; }
//	V = qr->Q;
//	qr->Q = NULL;
//	mat_qr_free(qr);
//
//	for(iter=0; iter<max_iter; iter++){
//		/* Z = A * V (n x k) */
//		Z = mat_mul(A, V);
//		if(!Z){ mat_free(V); mat_free(eigvals); free(S); return NULL; }
//
//		/* S = V^T * Z (k x k) */
//		for(i=0; i<k; i++){
//			for(j=0; j<k; j++){
//				sum = (TYPE)0.0;
//				for(m=0; m<n; m++) sum += V->data[m*k+i] * Z->data[m*k+j];
//				S[i*k+j] = sum;
//			}
//			eigvals->data[i] = S[i*k+i];
//		}
//
//		/* 1. Verifica invarianza del sottospazio: ||A*V - V*S||_F / ||A||_F */
//		sub_err_sq = (TYPE)0.0;
//		for(m=0; m<n; m++){
//			for(j=0; j<k; j++){
//				sum = (TYPE)0.0;
//				for(i=0; i<k; i++) sum += V->data[m*k+i] * S[i*k+j];
//				diff = Z->data[m * k + j] - sum;
//				sub_err_sq += diff * diff;
//			}
//		}
//		sub_err = SLAP_SQRT(sub_err_sq) / a_norm;
//
//		/* 2. Verifica triangolarita' superiore di S (forma reale di Schur) */
//		lower_err = (TYPE)0.0;
//		for(i=1; i<k; i++){
//			for(j=0; j<i; j++){
//				diff = SLAP_FABS(S[i*k+j]) / a_norm;
//				if(diff > lower_err) lower_err = diff;
//			}
//		}
//
//		if(iter>0 && sub_err<=tol && lower_err <= tol){
//			mat_free(Z);
//			converged = 1;
//			break;
//		}
//
//		/* Ortonormalizzazione di Z -> nuovo V */
//		qr = mat_decomp_qr(Z);
//		mat_free(Z);
//		if(!qr){
//			mat_free(V);
//			mat_free(eigvals);
//			free(S);
//			return NULL;
//		}
//		mat_free(V);
//		V = qr->Q;
//		qr->Q = NULL;
//		mat_qr_free(qr);
//	}
//
//	if(eigenvecs_out){
//		eigvecs = mat_new(n, k);
//		y = (TYPE*)malloc(k * sizeof(TYPE));
//		if(!eigvecs || !y){
//			mat_free(eigvecs);
//			free(y);
//			mat_free(V);
//			mat_free(eigvals);
//			free(S);
//			SLAP_SET_ERR(SLAP_ERR_MEM);
//			return NULL;
//		}
//
//		/* Calcola gli autovettori y_j della matrice triangolare superiore S
//		 * e li proietta nello spazio originale: x_j = V * y_j */
//		for(j=0; j<k; j++){
//			for(i=0; i<k; i++) y[i] = (TYPE)0.0;
//			y[j] = (TYPE)1.0;
//
//			for(i=j; i-->0; ){
//				sum = (TYPE)0.0;
//				for(m=i+1; m<=j; m++) sum += S[i*k+m] * y[m];
//				denom = S[i*k+i] - S[j*k+j];
//				if(SLAP_FABS(denom) > tol * a_norm) y[i] = -sum / denom;
//				else y[i] = (TYPE)0.0;
//			}
//
//			/* x_j = sum_{i=0..j} y[i] * V[:, i] */
//			for(m=0; m<n; m++){
//				sum = (TYPE)0.0;
//				for(i=0; i<=j; i++) sum += V->data[m*k+i] * y[i];
//				eigvecs->data[m * k + j] = sum;
//			}
//
//			/* Normalizzazione L2 della colonna j di eigvecs */
//			sum = (TYPE)0.0;
//			for(m=0; m<n; m++){
//				diff = eigvecs->data[m*k+j];
//				sum += diff * diff;
//			}
//			denom = SLAP_SQRT(sum);
//			if(denom > SLAP_ALMOST_ZERO){
//				for(m=0; m<n; m++) eigvecs->data[m*k+j] /= denom;
//			}
//		}
//
//		free(y);
//		mat_free(V);
//		*eigenvecs_out = eigvecs;
//	} else {
//		mat_free(V);
//	}
//
//	free(S);
//
//	if(!converged) SLAP_SET_ERR(SLAP_ERR_CONVERGENCE);
//	else SLAP_SET_ERR(SLAP_OK);
//
//	return eigvals;
//}



// vecchia versione: piu' semplice, ma ha qualcosa di strano agli autovettori:
//mat* eigen_subspace_iter(const mat *A, unsigned int k, mat **eigenvecs_out, TYPE tolerance, unsigned int max_iter)
//{
//    unsigned int n, i, j, iter;
//    mat *V, *Z, *eigvals;
//    mat_qr *qr;
//    TYPE tol, diff, max_diff, prev_val, cur_val;
//    short converged = 0;
//
//    if(!A) { SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
//    if(A->n_rows != A->n_cols){ SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }
//
//    n = A->n_rows;
//    if(k==0 || k>n){ SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }
//
//    tol = (tolerance > (TYPE)0.0) ? tolerance : SLAP_MIN_COEF;
//    if(max_iter == 0) max_iter = 1000;
//
//    V = mat_new(n, k);
//    eigvals = mat_new(k, 1);
//    if(!V || !eigvals){ mat_free(V); mat_free(eigvals); return NULL; }
//
//    /* Inizializza V con colonne linearmente indipendenti e ortonormalizza */
//    for(i=0; i<n; i++){
//        for(j=0; j<k; j++){
//            V->data[i*k+j] = (i==j) ? (TYPE)1.0 : (TYPE)0.05 / (TYPE)(i+j+1);
//        }
//    }
//    qr = mat_decomp_qr(V);
//    mat_free(V);
//    if(!qr){ mat_free(eigvals); return NULL; }
//    V = qr->Q;
//    qr->Q = NULL;
//    mat_qr_free(qr);
//
//    for(iter=0; iter<max_iter; iter++){
//        /* Z = A * V (n x k) */
//        Z = mat_mul(A, V);
//        if(!Z){ mat_free(V); mat_free(eigvals); return NULL; }
//
//        /* R = V^T * Z (diagonale = quozienti di Rayleigh R_{j,j} = v_j^T * A * v_j) */
//        max_diff = (TYPE)0.0;
//        for(j=0; j<k; j++){
//            cur_val = (TYPE)0.0;
//            for(i=0; i<n; i++) cur_val += V->data[i*k+j] * Z->data[i*k+j];
//            prev_val = eigvals->data[j];
//            eigvals->data[j] = cur_val;
//
//            diff = SLAP_FABS(cur_val - prev_val) / ((TYPE)1.0 + SLAP_FABS(cur_val));
//            if(diff > max_diff) max_diff = diff;
//        }
//
//        /* Ortonormalizzazione di Z -> nuovo V */
//        qr = mat_decomp_qr(Z);
//        mat_free(Z);
//        if(!qr){ mat_free(V); mat_free(eigvals); return NULL; }
//        mat_free(V);
//        V = qr->Q;
//        qr->Q = NULL;
//        mat_qr_free(qr);
//
//        if(iter>0 && max_diff<=tol){
//            converged = 1;
//            break;
//        }
//    }
//
//    if(eigenvecs_out) *eigenvecs_out = V;
//    else mat_free(V);
//
//    if(!converged) SLAP_SET_ERR(SLAP_ERR_CONVERGENCE);
//    else SLAP_SET_ERR(SLAP_OK);
//
//    return eigvals;
//}






// --- END: eigen_iterative.h ---
// --- BEGIN: eigen_inverse_method.h ---
/*
 * Trova l'autovalore piu' vicino a 'shift' (con shift = 0 trova il minimo in modulo)
 * e il relativo autovettore tramite Inverse Iteration.

Con shift = 0.0, trova l'autovalore più piccolo in modulo ($\lambda_{\min}$), 
fondamentale ad esempio per stimare il numero di condizionamento 
$\kappa(A) = \vert{}\lambda_{\max}\vert{} / \vert{}\lambda_{\min}\vert{}$ 
o verificare la singolarità.

Con shift = sigma, trova l'autovalore più vicino a $\sigma$ e il suo autovettore.

Poiché $(A - \sigma I)$ resta costante durante le iterazioni, 
la fattorizzazione LU viene eseguita una sola volta fuori dal ciclo.   

 */
TYPE eigen_inverse_method(const mat *A, TYPE shift, mat *eigenvec_out,
                          TYPE tolerance, unsigned int max_iter)
{
    unsigned int n, i, iter;
    mat *A_shifted, *v, *w;
    mat_lup *lu;
    TYPE lambda = (TYPE)0.0, lambda_old = (TYPE)0.0, norm, tol, dot;
    short converged = 0;

    if (!A) { SLAP_SET_ERR(SLAP_ERR_NULL); return (TYPE)0.0; }
    if (A->n_rows != A->n_cols) { SLAP_SET_ERR(SLAP_ERR_DIM); return (TYPE)0.0; }

    n = A->n_rows;
    tol = (tolerance > (TYPE)0.0) ? tolerance : SLAP_MIN_COEF;
    if (max_iter == 0) max_iter = 1000;

    /* Costruisce A_shifted = A - shift * I */
    A_shifted = mat_copy(A);
    if (!A_shifted) return (TYPE)0.0;
    for (i = 0; i < n; i++) A_shifted->data[i * n + i] -= shift;

    /* Fattorizzazione LU eseguita una sola volta */
    lu = mat_decomp_lup(A_shifted);
    mat_free(A_shifted);
    if (!lu) return (TYPE)0.0; /* Se singolare, 'shift' e' gia' un autovalore esatto */

    v = mat_new(n, 1);
    if (!v) {
        mat_lup_free(lu);
        return (TYPE)0.0;
    }

    for (i = 0; i < n; i++) v->data[i] = (TYPE)1.0 + (TYPE)0.1 * (TYPE)i;
    norm = mat_l2norm(v);
    for (i = 0; i < n; i++) v->data[i] /= norm;

    for (iter = 0; iter < max_iter; iter++) {
        /* Risolve (A - shift*I) * w = v */
        w = mat_solve_lup(lu, v);
        if (!w) {
            mat_free(v);
            mat_lup_free(lu);
            return (TYPE)0.0;
        }

        /* Autovalore stimato tramite quoziente di Rayleigh inverso:
         * v^T * w = v^T * (A - shift*I)^(-1) * v ~= 1 / (lambda - shift) */
        dot = (TYPE)0.0;
        for (i = 0; i < n; i++) dot += v->data[i] * w->data[i];

        if (SLAP_FABS(dot) < SLAP_ALMOST_ZERO) {
            mat_free(w);
            break;
        }
        lambda = shift + ((TYPE)1.0 / dot);

        norm = mat_l2norm(w);
        if (norm < SLAP_ALMOST_ZERO) {
            mat_free(w);
            break;
        }
        for (i = 0; i < n; i++) v->data[i] = w->data[i] / norm;
        mat_free(w);

        if (iter > 0 && SLAP_FABS(lambda - lambda_old) <= tol * ((TYPE)1.0 + SLAP_FABS(lambda))) {
            converged = 1;
            break;
        }
        lambda_old = lambda;
    }

    if (eigenvec_out && eigenvec_out->n_rows == n && eigenvec_out->n_cols == 1) {
        for (i = 0; i < n; i++) eigenvec_out->data[i] = v->data[i];
    }

    mat_free(v);
    mat_lup_free(lu);

    if (!converged) SLAP_SET_ERR(SLAP_ERR_CONVERGENCE);
    else SLAP_SET_ERR(SLAP_OK);

    return lambda;
}
// --- END: eigen_inverse_method.h ---

// SPARSE:
// --- BEGIN: sparse.h ---
/*
	Compressed Sparse Row (CSR) matrix format and basic sparse solvers
*/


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

// --- END: sparse.h ---
// --- BEGIN: eigen_Lancsoz.h ---

/*
 * Funzione ausiliaria interna: verifica se la matrice sparsa CSR 'A' e' simmetrica.
 * Sfrutta matsp_find_ (ricerca binaria per riga) senza allocare memoria.
 */
static int slap_matsp_is_sym_(const matsp *A)
{
	unsigned int r, idx, c;
	long pos;
	TYPE v, v_sym, tol;

	for (r = 0; r < A->n_rows; r++) {
		for (idx = A->row_ptr[r]; idx < A->row_ptr[r + 1]; idx++) {
			c = A->col_ind[idx];
			if (r == c) continue;

			v = A->val[idx];
			pos = matsp_find_(A, c, r);
			if (pos < 0) {
				if (SLAP_FABS(v) > SLAP_MIN_COEF) return 0;
			} else {
				v_sym = A->val[pos];
				tol = SLAP_MIN_COEF * ((TYPE)1.0 + SLAP_FABS(v) + SLAP_FABS(v_sym));
				if (SLAP_FABS(v - v_sym) > tol) return 0;
			}
		}
	}
	return 1;
}


/*
 * Funzione ausiliaria interna: rotazione di Givens (c, s) tale che
 * [ c  s ] [ a ] = [ r ]
 * [-s  c ] [ b ]   [ 0 ]
 */
static void slap_sp_givens_(TYPE a, TYPE b, TYPE *c, TYPE *s)
{
	TYPE abs_a, abs_b, scale, r;

	abs_a = SLAP_FABS(a);
	abs_b = SLAP_FABS(b);

	if (abs_b <= SLAP_ALMOST_ZERO) {
		*c = (TYPE)1.0;
		*s = (TYPE)0.0;
		return;
	}
	if (abs_a <= SLAP_ALMOST_ZERO) {
		*c = (TYPE)0.0;
		*s = (b >= (TYPE)0.0) ? (TYPE)1.0 : (TYPE)-1.0;
		return;
	}

	scale = (abs_a > abs_b) ? abs_a : abs_b;
	r = scale * SLAP_SQRT((a / scale) * (a / scale) + (b / scale) * (b / scale));
	*c = a / r;
	*s = b / r;
}


/*
 * Funzione ausiliaria interna: calcola autovalori e autovettori della matrice
 * tridiagonale simmetrica T (m x m) definita da diagonale 'd' e sottodiagonale 'e'
 * tramite algoritmo QR implicito con shift di Wilkinson (complessita' O(m^2)).
 *
 * Zt (m x m, row-major) contiene per riga i-esima l'i-esimo autovettore di T
 * (ovvero la trasposta della matrice degli autovettori).
 * Al termine ordina gli autovalori per modulo decrescente.
 */
static int slap_tridiag_qr_(unsigned int m, TYPE *d, TYPE *e, TYPE *Zt, TYPE tol)
{
	unsigned int m_end, l, i, r, iter, max_iter, max_idx;
	TYPE delta, disc, sgn, mu, x, z, c, s, t1, t2, thresh;
	TYPE *zi, *zi1;

	/* Inizializza Zt = I_m */
	for (i = 0; i < m * m; i++) Zt[i] = (TYPE)0.0;
	for (i = 0; i < m; i++) Zt[i * m + i] = (TYPE)1.0;

	if (m <= 1) return 1;

	max_iter = 60 * m;
	m_end = m - 1;

	for (iter = 0; iter < max_iter && m_end > 0; iter++) {
		/* Cerca l'indice 'l' piu' grande con elemento sottodiagonale trascurabile */
		l = m_end;
		while (l > 0) {
			thresh = tol * (SLAP_FABS(d[l - 1]) + SLAP_FABS(d[l])) + SLAP_ALMOST_ZERO;
			if (SLAP_FABS(e[l - 1]) <= thresh) {
				e[l - 1] = (TYPE)0.0;
				break;
			}
			l--;
		}

		/* Se l == m_end, l'autovalore d[m_end] e' isolato e convergente */
		if (l == m_end) {
			m_end--;
			continue;
		}

		/* Shift di Wilkinson dal blocco 2x2 inferiore [d[m_end-1], e[m_end-1]; e[m_end-1], d[m_end]] */
		delta = (TYPE)0.5 * (d[m_end - 1] - d[m_end]);
		disc  = SLAP_SQRT(delta * delta + e[m_end - 1] * e[m_end - 1]);
		sgn   = (delta >= (TYPE)0.0) ? (TYPE)1.0 : (TYPE)-1.0;
		mu    = d[m_end] - (e[m_end - 1] * e[m_end - 1]) / (delta + sgn * disc);

		/* Inseguimento del bulge (bulge chasing) da l a m_end - 1 */
		x = d[l] - mu;
		z = e[l];

		for (i = l; i < m_end; i++) {
			slap_sp_givens_(x, z, &c, &s);

			if (i > l) {
				e[i - 1] = c * x + s * z;
			}

			/* Aggiornamento del blocco 2x2 centrale (i, i+1) */
			t1 = d[i];
			t2 = d[i + 1];
			mu = e[i]; /* riusa mu come temporaneo per e[i] */

			d[i]     = c * c * t1 + (TYPE)2.0 * c * s * mu + s * s * t2;
			d[i + 1] = s * s * t1 - (TYPE)2.0 * c * s * mu + c * c * t2;
			e[i]     = c * s * (t2 - t1) + (c * c - s * s) * mu;

			/* Propagazione del bulge alla riga/colonna i + 2 */
			if (i + 1 < m_end) {
				x        = e[i];
				z        = s * e[i + 1];
				e[i + 1] = c * e[i + 1];
			}

			/* Accumulo della rotazione sulle righe i e i+1 di Zt (contigue in memoria) */
			zi  = &Zt[i * m];
			zi1 = &Zt[(i + 1) * m];
			for (r = 0; r < m; r++) {
				t1     = zi[r];
				t2     = zi1[r];
				zi[r]  =  c * t1 + s * t2;
				zi1[r] = -s * t1 + c * t2;
			}
		}
	}

	if (m_end > 0) {
		SLAP_SET_ERR(SLAP_ERR_CONVERGENCE);
		return 0;
	}

	/* Ordinamento degli autovalori per modulo decrescente (selection sort) */
	for (i = 0; i < m - 1; i++) {
		max_idx = i;
		for (r = i + 1; r < m; r++) {
			if (SLAP_FABS(d[r]) > SLAP_FABS(d[max_idx])) {
				max_idx = r;
			}
		}
		if (max_idx != i) {
			SLAP_SWAP(d[i], d[max_idx]);
			zi  = &Zt[i * m];
			zi1 = &Zt[max_idx * m];
			for (r = 0; r < m; r++) {
				SLAP_SWAP(zi[r], zi1[r]);
			}
		}
	}

	return 1;
}


/*
 * RISOLUTORE SPETTRALE SPARSO: Algoritmo di Lanczos con ri-ortogonalizzazione completa.
 *
 * Calcola i 'k' autovalori reali estremi (ordinati per modulo decrescente) e,
 * opzionalmente, i corrispondenti autovettori ortonormali di una matrice sparsa
 * simmetrica A (n x n).
 *
 * Parametri:
 *   A             : matrice sparsa simmetrica in formato CSR (n x n)
 *   k             : numero di autovalori/autovettori richiesti (1 <= k <= n)
 *   max_krylov    : dimensione m del sottospazio di Krylov (k <= m <= n).
 *                   Se 0, sceglie automaticamente min(n, max(2*k + 12, 32)).
 *   eigenvecs_out : se != NULL, riceve una matrice densa n x k con gli autovettori
 *                   ortonormali (uno per colonna).
 *   tolerance     : tolleranza sul residuo di Ritz (se <= 0 usa SLAP_MIN_COEF).
 *
 * Restituisce:
 *   Vettore colonna denso (k x 1) con gli autovalori stimati, oppure NULL in caso
 *   di errore di allocazione/input (controllare slap_errno).
 *   Nota: se il numero di passi di Krylov non basta a raggiungere 'tolerance' su
 *   tutti i k autovalori, restituisce comunque le migliori stime di Ritz impostando
 *   slap_errno = SLAP_ERR_CONVERGENCE.
 */
mat* matsp_eigen_lanczos(const matsp *A, unsigned int k, unsigned int max_krylov,
                         mat **eigenvecs_out, TYPE tolerance)
{
	unsigned int n, m, actual_m, j, i, p, idx, c, pass;
	TYPE *V, *w, *alpha, *beta, *Zt, *vj, *vp;
	TYPE tol, norm, scale, abs_val, ratio, dot, sum, beta_prev, beta_last;
	TYPE t_frob_sq, res_bound;
	mat *eigvals, *X;
	short converged;

	if (!A) { SLAP_SET_ERR(SLAP_ERR_NULL); return NULL; }
	if (A->n_rows != A->n_cols) { SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }

	n = A->n_rows;
	if (k == 0 || k > n) { SLAP_SET_ERR(SLAP_ERR_DIM); return NULL; }

	/* Verifica di simmetria della matrice sparsa */
	if (!slap_matsp_is_sym_(A)) {
		SLAP_SET_ERR(SLAP_ERR_NOT_SPD);
		return NULL;
	}

	tol = (tolerance > (TYPE)0.0) ? tolerance : SLAP_MIN_COEF;

	/* Dimensione dello spazio di Krylov m (con m >= k e m <= n) */
	if (max_krylov == 0) {
		m = 2 * k + 12;
		if (m < 32) m = 32;
	} else {
		m = max_krylov;
		if (m < k) m = k;
	}
	if (m > n) m = n;

	/* Controllo overflow prima di allocare V (m x n) */
	if (m > ((unsigned int)-1) / n || (m * n) > ((unsigned int)-1) / sizeof(TYPE)) {
		SLAP_SET_ERR(SLAP_ERR_OVERFLOW);
		return NULL;
	}

	/* V e' memorizzata (m x n): ogni riga V[j*n .. (j+1)*n - 1] e' un vettore di Lanczos */
	V     = (TYPE *)malloc(m * n * sizeof(TYPE));
	w     = (TYPE *)malloc(n * sizeof(TYPE));
	alpha = (TYPE *)calloc(m, sizeof(TYPE));
	beta  = (TYPE *)calloc(m, sizeof(TYPE));
	Zt    = (TYPE *)malloc(m * m * sizeof(TYPE));

	if (!V || !w || !alpha || !beta || !Zt) {
		free(V); free(w); free(alpha); free(beta); free(Zt);
		SLAP_SET_ERR(SLAP_ERR_MEM);
		return NULL;
	}

	/* 1. Inizializzazione del primo vettore v_0 con componenti non uniformi */
	vj = &V[0];
	scale = (TYPE)0.0;
	for (i = 0; i < n; i++) {
		vj[i] = (TYPE)1.0 + (TYPE)0.13 * (TYPE)(i % 17);
		abs_val = SLAP_FABS(vj[i]);
		if (abs_val > scale) scale = abs_val;
	}
	sum = (TYPE)0.0;
	for (i = 0; i < n; i++) {
		ratio = vj[i] / scale;
		sum += ratio * ratio;
	}
	norm = scale * SLAP_SQRT(sum);
	for (i = 0; i < n; i++) vj[i] /= norm;

	/* 2. Ciclo principale di Lanczos con ri-ortogonalizzazione completa */
	actual_m  = m;
	beta_prev = (TYPE)0.0;

	for (j = 0; j < m; j++) {
		vj = &V[j * n];

		/* w = A * v_j in complessita' O(nnz) sfruttando il formato CSR */
		for (i = 0; i < n; i++) {
			sum = (TYPE)0.0;
			for (idx = A->row_ptr[i]; idx < A->row_ptr[i + 1]; idx++) {
				sum += A->val[idx] * vj[A->col_ind[idx]];
			}
			w[i] = sum;
		}

		/* alpha_j = v_j^T * w */
		dot = (TYPE)0.0;
		for (i = 0; i < n; i++) dot += vj[i] * w[i];
		alpha[j] = dot;

		/* Ricorrenza a tre termini: w = w - alpha_j * v_j - beta_{j-1} * v_{j-1} */
		for (i = 0; i < n; i++) w[i] -= alpha[j] * vj[i];
		if (j > 0 && beta_prev != (TYPE)0.0) {
			vp = &V[(j - 1) * n];
			for (i = 0; i < n; i++) w[i] -= beta_prev * vp[i];
		}

		/* Ri-ortogonalizzazione completa (doppio passaggio Gram-Schmidt su v_0..v_j)
		 * Previene la perdita di ortogonalita' e gli autovalori fantasma (Teorema di Paige) */
		for (pass = 0; pass < 2; pass++) {
			for (p = 0; p <= j; p++) {
				vp = &V[p * n];
				dot = (TYPE)0.0;
				for (i = 0; i < n; i++) dot += vp[i] * w[i];
				for (i = 0; i < n; i++) w[i] -= dot * vp[i];
			}
		}

		/* Calcolo norma L2 scalata: beta_j = ||w||_2 */
		scale = (TYPE)0.0;
		for (i = 0; i < n; i++) {
			abs_val = SLAP_FABS(w[i]);
			if (abs_val > scale) scale = abs_val;
		}
		if (scale == (TYPE)0.0) {
			norm = (TYPE)0.0;
		} else {
			sum = (TYPE)0.0;
			for (i = 0; i < n; i++) {
				ratio = w[i] / scale;
				sum += ratio * ratio;
			}
			norm = scale * SLAP_SQRT(sum);
		}
		beta[j] = norm;

		if (j + 1 < m) {
			if (norm <= SLAP_MIN_COEF) {
				/* Breakdown invariante: span(v_0..v_j) e' un sottospazio A-invariante esatto.
				 * Se abbiamo gia' almeno k dimensioni e siamo vicini a convergenza o a n,
				 * possiamo fermarci; altrimenti ripartiamo con un vettore ortogonale. */
				beta[j]   = (TYPE)0.0;
				beta_prev = (TYPE)0.0;

				if (j + 1 == n) {
					actual_m = j + 1;
					break;
				}

				/* Costruisce un nuovo versore v_{j+1} ortogonale a v_0..v_j */
				vp = &V[(j + 1) * n];
				for (c = 0; c < n; c++) {
					for (i = 0; i < n; i++) vp[i] = (i == c) ? (TYPE)1.0 : (TYPE)0.0;
					for (pass = 0; pass < 2; pass++) {
						for (p = 0; p <= j; p++) {
							vj = &V[p * n];
							dot = (TYPE)0.0;
							for (i = 0; i < n; i++) dot += vj[i] * vp[i];
							for (i = 0; i < n; i++) vp[i] -= dot * vj[i];
						}
					}
					scale = (TYPE)0.0;
					for (i = 0; i < n; i++) {
						abs_val = SLAP_FABS(vp[i]);
						if (abs_val > scale) scale = abs_val;
					}
					if (scale > (TYPE)0.0) {
						sum = (TYPE)0.0;
						for (i = 0; i < n; i++) {
							ratio = vp[i] / scale;
							sum += ratio * ratio;
						}
						norm = scale * SLAP_SQRT(sum);
						if (norm > (TYPE)0.1) {
							for (i = 0; i < n; i++) vp[i] /= norm;
							break;
						}
					}
				}
			} else {
				vp = &V[(j + 1) * n];
				for (i = 0; i < n; i++) vp[i] = w[i] / norm;
				beta_prev = norm;
			}
		}
	}

	beta_last = (actual_m == m) ? beta[actual_m - 1] : (TYPE)0.0;

	/* Norma di Frobenius di T_m per la soglia relativa di arresto */
	t_frob_sq = (TYPE)0.0;
	for (j = 0; j < actual_m; j++) {
		t_frob_sq += alpha[j] * alpha[j];
		if (j + 1 < actual_m) t_frob_sq += (TYPE)2.0 * beta[j] * beta[j];
	}
	norm = SLAP_SQRT(t_frob_sq);

	/* 3. Risoluzione dello spettro della matrice tridiagonale T_m (actual_m x actual_m) */
	if (!slap_tridiag_qr_(actual_m, alpha, beta, Zt, tol * (TYPE)0.01)) {
		free(V); free(w); free(alpha); free(beta); free(Zt);
		return NULL;
	}

	/* 4. Verifica del residuo esatto di Ritz: ||A*x_j - theta_j*x_j||_2 = |beta_last * Zt[j, actual_m-1]| */
	converged = 1;
	if (actual_m < n && beta_last > (TYPE)0.0) {
		for (j = 0; j < k; j++) {
			res_bound = SLAP_FABS(beta_last * Zt[j * actual_m + (actual_m - 1)]);
			if (res_bound > tol * (norm + SLAP_FABS(alpha[j]) + (TYPE)1.0)) {
				converged = 0;
				break;
			}
		}
	}

	/* 5. Estrazione dei primi 'k' autovalori (valori di Ritz) */
	eigvals = mat_new(k, 1);
	if (!eigvals) {
		free(V); free(w); free(alpha); free(beta); free(Zt);
		return NULL;
	}
	for (j = 0; j < k; j++) eigvals->data[j] = alpha[j];

	/* 6. Ricostruzione degli autovettori (vettori di Ritz): X = V_m^T * S_k (n x k) */
	if (eigenvecs_out) {
		X = mat_new(n, k);
		if (!X) {
			mat_free(eigvals);
			free(V); free(w); free(alpha); free(beta); free(Zt);
			return NULL;
		}

		/* Ciclo cache-friendly: accumula per ciascun vettore di base p = 0..actual_m-1 */
		for (p = 0; p < actual_m; p++) {
			vp = &V[p * n];
			for (j = 0; j < k; j++) {
				dot = Zt[j * actual_m + p];
				if (SLAP_FABS(dot) < SLAP_ALMOST_ZERO) continue;
				for (i = 0; i < n; i++) {
					X->data[i * k + j] += dot * vp[i];
				}
			}
		}

		/* Normalizzazione finale delle colonne di X */
		for (j = 0; j < k; j++) {
			scale = (TYPE)0.0;
			for (i = 0; i < n; i++) {
				abs_val = SLAP_FABS(X->data[i * k + j]);
				if (abs_val > scale) scale = abs_val;
			}
			if (scale > (TYPE)0.0) {
				sum = (TYPE)0.0;
				for (i = 0; i < n; i++) {
					ratio = X->data[i * k + j] / scale;
					sum += ratio * ratio;
				}
				norm = scale * SLAP_SQRT(sum);
				for (i = 0; i < n; i++) X->data[i * k + j] /= norm;
			}
		}

		*eigenvecs_out = X;
	}

	free(V);
	free(w);
	free(alpha);
	free(beta);
	free(Zt);

	if (!converged) SLAP_SET_ERR(SLAP_ERR_CONVERGENCE);
	else SLAP_SET_ERR(SLAP_OK);

	return eigvals;
}

// --- END: eigen_Lancsoz.h ---


// UTILITIES:
// --- BEGIN: utils.h ---
#ifndef SLAP_UTILS // non so se viene chiamato piu' volte
#define SLAP_UTILS

#include <stdio.h> // per "FILE"


mat* mat_fromfile(FILE *f)
{
	mat *m;
	unsigned int r, c;
	unsigned int num_rows = 0, num_cols = 0;
	
	if(!f){ SLAP_FAIL(SLAP_ERR_NULL, "mat_fromfile", "FILE pointer is NULL"); return NULL; }
	if(fscanf(f, "%u %u", &num_rows, &num_cols) != 2){
		SLAP_FAIL(SLAP_ERR_PARSE, "mat_fromfile", "failed to read matrix dimensions");
		return NULL;
	}
	
	m = mat_new(num_rows, num_cols);
	if(!m) return NULL;
	
	for(r=0; r<m->n_rows; r++){
		for(c=0; c<m->n_cols; c++){
			if (fscanf(f, SLAP_FORMAT, &m->data[r * m->n_cols + c]) != 1) {
				mat_free(m);
				SLAP_FAIL(SLAP_ERR_PARSE, "mat_fromfile", "unexpected EOF or invalid number");
				return NULL;
			}
		}
	}
	
	SLAP_SUCCESS();
	return m;
}


mat* mat_fromfilename(const char *file)
{
	mat *m;
	FILE *m_file;

	if(!file){ SLAP_FAIL(SLAP_ERR_NULL, "mat_fromfilename", "filename is NULL"); return NULL; }
	m_file = fopen(file, "r");
	if(!m_file){ SLAP_FAIL(SLAP_ERR_IO, "mat_fromfilename", "cannot open file"); return NULL; }
	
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









// --- END: random.h ---
// --- BEGIN: constant.h ---
/*
	scientific constants
*/
#define PI 3.14159265359
#define E  2.718281828459045
#define FI 1.61803398875 // golden ratio

// METTERE UN ifndef PER NON SOVRASCRIVERE NIENTE DI IMPORTANTE???

// --- END: constant.h ---


#endif /* MRC_SLAP */
