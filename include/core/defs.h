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
