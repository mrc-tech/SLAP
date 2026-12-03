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


#endif /* SLAP_DEFS */
