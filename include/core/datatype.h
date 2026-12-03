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




#endif // SLAP_DATATYPE
