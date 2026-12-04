<!--# SLAP
Simple Linear Algebra Package (SLAP) -->
![cover](doc/cover.png)

Simple library for computational linear algebra.

## Features
- Written in `C` for maximum compatibility among various systems (C89)
- No external libraries (all-in-one header file)
- Small enough to fit inside **MS-DOS** (and eventually embedded systems)
- Tailored to be used in *Finite Element* and *Machine Learning* projects


# Functions

All the functions that return a matrix allocate new memory for the returned matrix.
| function | operation | math |
| --- | --- | --- |
| `A = mat_new(n,m)` | allocate memory for $n\times m$ matrix ($n$ rows and $m$ cols); set all values to zero | |
| `mat_free(A)` | free the allocated memory for matrix $\mathbf{A}$ | |
| `mat_set(A,i,j,a)` | set the member of $\mathbf{A}$ at row $i$ and column $j$ equal to $a$ | $A_{ij}=a$ |
| `a = mat_get(A,i,j)` | get the member of $\mathbf{A}$ at row $i$ and column $j$ | $a=A_{ij}$ |
| `A = mat_init(n_rows,n_cols,a)` | initialize matrix $\mathbf{A}$ ($n$ rows and $m$ cols) and set data from array `a` | $A_{ij}=a_{i \cdot m+j}$ |
| `N = mat_size(A,i,j)` | get the total data number of $\mathbf{A}$ ($n \times m$) | $N=n \cdot m$ |
| `B = mat_copy(A)` | copy the matrix $\mathbf{A}$ into $\mathbf{B}$ allocating memory | |
| `mat_add_r(A,B)` | add matrix $\mathbf{A}$ and $\mathbf{B}$ and put the result in $\mathbf{A}$ (_reference_) | $\mathbf{A}\gets\mathbf{A}+\mathbf{B}$ |
| `mat_sub_r(A,B)` | subtract matrix $\mathbf{A}$ and $\mathbf{B}$ and put the result in $\mathbf{A}$ (_reference_) | $\mathbf{A}\gets\mathbf{A}-\mathbf{B}$ |
| `C = mat_add(A,B)` | add matrix $\mathbf{A}$ and $\mathbf{B}$ and put the result in $\mathbf{C}$ | $\mathbf{C}=\mathbf{A}+\mathbf{B}$ |
| `C = mat_sub(A,B)` | subtract matrix $\mathbf{A}$ and $\mathbf{B}$ and put the result in $\mathbf{C}$ | $\mathbf{C}=\mathbf{A}-\mathbf{B}$ |
| `B = mat_scale(A,c)` | scale the matrix $\mathbf{A}$ with the scalar $c$ and put into $\mathbf{C}$ | $\mathbf{B}=c\mathbf{A}$ |
| `mat_scale_r(A,c)` | scale the matrix $\mathbf{A}$ with the scalar $c$ and put into $\mathbf{A}$ (_reference_) | $\mathbf{A}\gets c\mathbf{A}$ |
| `C = mat_mul(A,B)` | multiply $\mathbf{A}$ and $\mathbf{B}$ and put the result in $\mathbf{C}$; also works with scalar (row times column vector) and tensor (column times row vector) product | $\mathbf{A}=\mathbf{A}\mathbf{B}\quad$  $\mathbf{u}\cdot\mathbf{v}=\mathbf{u}^T\mathbf{v}\quad$   $\mathbf{u}\otimes\mathbf{v}=\mathbf{u}\mathbf{v}^T$ |
| `mat_equal(A,B,tol)` | check if matrix $\mathbf{A}$ and $\mathbf{B}$ are equal | true if $abs(A_{ij}-B_{ij}) < tol$ |
| `B = mat_transpose(A)` | transpose the matrix $\mathbf{A}$ and put into matrix $\mathbf{B}$ | $\mathbf{B}=\mathbf{A}^T$ |
| `mat_transpose_r(A)` | transpose the matrix $\mathbf{A}$ without allocating memory (_reference_) | $\mathbf{A}\gets\mathbf{A}^T$ |
| `t = mat_trace(A)` | return the trace of $\mathbf{A}$ | $a = tr(\mathbf{A}) = \sum_{i=1}^{min(n,m)} A_{ii}$ |
| `I = mat_eye(n)` | create an $n\times n$ identity matrix | |
| `U = mat_GaussJordan(A)` | transform matrix $\mathbf{A}$ in row echelon form $\mathbf{U}$ (upper triangular) via Gauss elimination | |
| `LUP = mat_decomp_lup(A)` | find the LU(P) decomposition of $\mathbf{A}$; $\mathbf{L}$ is a lower triangular, $\mathbf{U}$ an upper triangular and $\mathbf{P}$ a permutation matrix (return a `lup` struct) | $\{\mathbf{L},\mathbf{U},\mathbf{P}\}\gets\mathbf{A}\quad$ $\mathbf{P}\mathbf{A}=\mathbf{L}\mathbf{U}$ |
| `QR = mat_decomp_qr(A)` | find the QR decomposition of $\mathbf{A}$; $\mathbf{Q}$ is a orthogonal, $\mathbf{R}$ an upper triangular matrix (return a `qr` struct) | $\{\mathbf{Q},\mathbf{R}\}\gets\mathbf{A}\quad$ $\mathbf{A}=\mathbf{Q}\mathbf{R}$ |
| `USV = mat_decomp_svd(A)` | find the Singular Value Decomposition of $\mathbf{A}$ of dimension $m \times n$; $\mathbf{U}$ is a $m \times m$ unitary matrix, $\mathbf{V}$ is a $n \times n$ unitary matrix (and $\mathbf{V}^*$ is the conjugate transpose of $\mathbf{V}$), $\mathbf{S}$ is a $m \times n$ diagonal matrix with non-negative real numbers on the diagonal (return a `mat_svd` struct) | $\{\mathbf{U},\mathbf{S},\mathbf{V}\}\gets\mathbf{A}\quad$ $\mathbf{A}=\mathbf{U}\mathbf{S}\mathbf{V}^*$ |
| `a = eigen_qr(A,tol,max_iter)` | calculate eigenvalues of $\mathbf{A}$ with QR decomposition and put the result in $\mathbf{a}$. Approximate the solution between tolerance `tol` and maximum number of steps `max_iter` | |
| `a = eigen_power_method(A,eigv,tol,max_iter)` | calculate eigenvalues of $\mathbf{A}$ with power iteration method and put the result in $\mathbf{a}$. Evaluates also eigenvector `eigv`. Approximate the solution between tolerance `tol` and maximum number of steps `max_iter` | |
| `mat_print(A)` | print matrix $\mathbf{A}$ on `stdout` (if not allocated prints "NULL") | |



# Examples

### Matrix creation
```C++
#include "SLAP.h"

void main()
{
	// allocate the matrix structure and set the values:
	mat *A = mat_init(3,3, (double[]){1,2,3,4,5,6,7,8,9});
	printf("A = \n"); mat_print(A); // print the matrix
	
	mat_free(A); // free the allocated memory
}
```

### Multiplication
```C++
#include "SLAP.h"

void main()
{
	mat *A, *I, *u, *v;
	
	A = mat_init(3,3, (double[]){1,2,3,4,5,6,7,8,9});
	I = mat_init(3,3, (double[]){1,0,0,0,1,0,0,0,1}); // identity matrix
	
	// scalar-matrix multiplication:
	mat_print(mat_scale(A, 2.5)); // print 2.5 * A
	
	// vector-vector multiplication:
	u = mat_init(3,1, (double[]){1,2,3}); // column vector
	v = mat_init(3,1, (double[]){2,2,2}); // column vector
	printf("u^T * v =\n"); mat_print(mat_mul(mat_transpose(u), v)); // scalar product
	printf("u * v^T = ");  mat_print(mat_mul(u, mat_transpose(v))); // tensor product
	
	// matrix-vector multiplication:
	mat_print(mat_mul(A,u)); // A * u
	
	// matrix-matrix multiplication:
	mat_print(mat_mul(A,I)); // A * I
	mat_print(mat_mul(A,A)); // A * A
	
	mat_free(A); mat_free(I); mat_free(u); mat_free(v);
}
```

### Solve linear system
```C++
#include "SLAP.h"

void main()
{
	mat *A = mat_init(3,3, (TYPE[]){1,3,3,4,5,6,7,8,9});
	mat *b = mat_init(3,1, (TYPE[]){1,1,1});
	
	printf("A =\n"); mat_print(A);
	printf("b =\n"); mat_print(b);
	printf("Solve  A * x = b  for x\n\n");
	
	printf("LU(P) decomposition:\n");
	mat_lup *lu = mat_decomp_lup(A); // LU(P) decomposition of matrix A
	mat* x = mat_solve_lu(lu, b); // solve linear system using LU decomposition
	printf("x =\n"); mat_print(x);
	
	printf("\n\n\nGauss elimination of A:\n");
	mat_print(mat_GaussJordan(A));
	
	mat_free(A); mat_free(b);
}
```

### Eigenvalues / Eigenvectors
```C++
#include "SLAP.h"

void main()
{
	mat *A = mat_init(3,3, (double[]){1,3,3,4,5,6,7,8,9});
	mat_print(eigen_qr(A)); // print eigenvalues using QR decomposition
}
```



# ToDo
<!--  v0.4-beta  to  v0.5-beta  -->
- [ ] seguire il *Semantic Versioning* (semver.org) (dalla versione 1.0 in poi) solamente per major e minor
- [ ] Crash su input NULL o allocazione fallita in varie funzioni: mancano i controlli iniziali (if (!m), if (!A || !b), if (!u || !v)) e i controlli dopo mat_new in mat_conjgrad, mat_get_diag, mat_new_diag, mat_cathor, mat_catver, mat_mul_Hadamard_r, mat_norm_col, mat_norm_row, vec_prod e eigen_power_method.
- [ ] Migliorare i benchmark: provare altre librerie e fare piu' confronti
- [ ] Sistemare l'ordine e i nomi dei file .h
	- [ ] potrei anche mettere tutte le routine di soluzione in `mat_solve(M, method)` in cui specifico il metodo di soluzione
	- [ ] per esempio `solvefwd_lup` potrei chiamarlo `mat_solve_L` per la Lower triangular e `mat_solve_U` per la Upper triangular e metterle in un file `solver/solvefwd.h`
	- [ ] modificare il README e il manuale mettendo i nomi corretti e come funzionano (pensando bene alla API)
- [ ] benchmark
	- [ ] confronto con LAPACK
	- [ ] confronto con Eigen
	- [ ] confronto tra versioni
		- aggiungere controlli su altre funzioni (ripensare meglio)
	- [ ] aggiungere confronti sulle matrici sparse
- [ ] **CORE**
	- [ ] BTC++ `mat_init_DOS`
		- [ ] Pericolo di crash con mat_init_DOS: in C gli argomenti variadici float vengono promossi automaticamente a double sullo stack; se un domani TYPE fosse float, va_arg(valist, TYPE) provoca undefined behavior (su GCC moderno inserisce direttamente un'istruzione di trap).
	- [ ] `push_back()` like `vector<TYPE>` for vectors (column or row matrices)
	- [ ] `__attribute__((cleanup(mat_free)))` prima della definizione delle matrici che devono auto-eliminarsi? (NON COMPATIBILE CON DOS)
	- [ ] capire se i vettori colonna in _row-major_ li mette comunque in posti contigui nella RAM (fare un test vedendo i puntatori ai valori). *Mi pare che sia cosi'!*
	- [ ] chiamare, invece di `TYPE`, `REAL`? Sarebbe piu' chiaro
	- [ ] Mettere, con `SLAP_IMPLEMENTATION` l'implementazione delle funzioni separate dalle dichiarazioni? Non so come mai dovrei fare questa cosa... (vedere quello che mi aveva consigliato Gemini il 01/12/2026)
		- [ ] Definizione globale di slap_errno nell'header: int slap_errno = SLAP_OK; senza #ifdef SLAP_IMPLEMENTATION (insieme alle funzioni non-SLAP_INLINE) impedisce di includere SLAP.h in più di un file .c nello stesso progetto (errore di multiple definition al linker)
- [ ] **BASIC OPERATIONS**
	- [ ] ...
- [ ] **DECOMPOSITION**
	- [ ] QR
		- [ ] Householder method <!-- numericamente superiore a MGS (Gram-Schmidt modificato) -->
		- [ ] Gibs rotations? Rotazioni di Givens? <!-- Sono eccellenti per annullare singoli elementi (utili per matrici sparse o a banda), ma per matrici dense piene, Householder richiede meno operazioni matematiche (Flops). -->
		- [ ] Dimensioni incoerenti di qr->R: mat_qr_solve alloca R come m->n_rows x m->n_cols, ma poi la indicizza ovunque con passo cols `(k * cols + j)`. Su una matrice rettangolare 5 x 3 spreca memoria e rompe mat_mul(qr->Q, qr->R) (che fallisce perché Q è 5 x 3 e R è 5 x 3 invece di 3 x 3). Alloca qr->R = mat_new(cols, cols);
	- [ ] ...
- [ ] **SOLVER**
	- [ ] controllare la stabilità (e la velocità)
	- [ ] LU decomposition
		- [ ] use Cholesky factorialization for positive definite matrix to improve speed
	- [ ] iterative algorithms (for large scale problems)
		- [ ] Jacobi iterative method
		- [ ] Gauss-Seidel iterative method
		- [ ] Successive over Relaxation SOR method
		- [ ] Bi-conjugate gradient
- [ ] **EIGEN**
	- [ ] QR decomposition
		- [ ] valori di default per tolleranza e massimo numero di iterazioni
		- [ ] forma di Hessenberg per aumentare l'efficienza <!-- Prima di avviare il ciclo QR, usa Householder per ridurre la matrice originale in forma di Hessenberg superiore (zeri sotto la prima sotto-diagonale). Una matrice di Hessenberg conserva questa forma attraverso le iterazioni QR, abbassando il costo iterativo da O(n^4) a O(n^3) -->
		- [ ] implicit QR algorithm? <!-- Se non implementi uno "Shift" (es. Wilkinson Shift), l'algoritmo QR standard potrebbe convergere così lentamente da sembrare bloccato. Sottraendo una costante sI prima di QR accelera enormemente la convergenza. -->
- [ ] **ADVANCED OPERATIONS**
	- [ ] determinant
		- [ ] Sviluppo di Laplace
		- [ ] Bareiss algorithm
		- [ ] Division-free algorithm
		- [ ] Fast matrix multiplication
	- [ ] inverse
		- [ ] matrice aggiunta e determinante
	- [ ] positive defined check
		- [ ] Eigenvalues? <!-- in realta' e' lento in questo modo. Usare altri metodi -->
		- [ ] altri metodi definiti nei video Youtube?
	- [ ] exponent
	- [ ] norms
	- [ ] least squares (_example_)
	- [ ] order of a matrix
	- [ ] conjugate matrix
	- [ ] Hessenberg form
	- [ ] Vandermonde, Hankel, etc.
	- [ ] Jacobian
	- [ ] Hessian
	- [ ] FFT
	- [ ] _Control systems methods_
	- [ ] ...
- [ ] **UTILS**
	- [ ] random number generator
		- [ ] simple mod-type pseudo-random generator
   		- [ ] sample from gaussian distribution
	- [ ] complex matrices <!-- questo mi sembra un po troppo fuori luogo, non saprei poi cosa farci -->
	- [ ] ...
- [ ] **SPARSE**
	- [ ] inizializzatore COO
	- [ ] solver _CSR_
		- [ ] preconditioning?
	- [ ] eigen
		- [ ] Arnoldi
		- [ ] Metodo delle Potenze
	- [ ] core _BSR_
	- [ ] moltiplicazione _BSR_
	- [ ] Solver _BSR_


<!--
- [ ] **SOLVER**
	- [ ] iterative algorithms (for large scale problems)
		- [ ] preconditioned conjugate gradients (`pcg`)
		- [ ] least squares (`lsqr`)
		- [ ] minimum residual (`minres`)
		- [ ] symmetric LQ (`symmlq`)
		- [ ] biconjugate gradient (`bicg`)
		- [ ] biconjugate gradient stabilized (`bicgstab`)
		- [ ] conjugate gradient squared (`cgs`)
		- [ ] generalized minimum residual (`gmres`)
		- [ ] quasi-minimal residual (`qmr`)
		- [ ] transpose-free quasi-minimal residual (`tfqmr`)
-->

<!-- --------------------------------------------------------------------------------- -->

<!-- v0.3-beta
- [x] **CORE**
	- [x] `const mat*` come arg alle funzioni migliora la gestione della memoria?
- [x] **BASIC OPERATIONS**
	- [x] multiplication
		- [x] cache aligned (for _row-major_)
	- [x] Hadamard product
	- [x] trace
	- [x] diagonal square matrix from vector
	- [x] rename `smul` into `scale`
- [x] **SOLVER**
	- [x] iterative algorithms (for large scale problems)
		- [x] Conjugate gradient
			- [x] Fix for 3x3 example (2x2 works)
- [x] **EIGEN**
	- [x] QR decomposition
		- [x] definire meglio quando finire la procedura iterativa
	- [x] Iterative power methods
- [x] **ADVANCED OPERATIONS**
	- [x] determinant
		- [x] LU(P) decomposition (_nml_)
	- [x] inverse
		- [x] LU(P) decomposition (_nml_)
	- [x] matrix norms
	- [x] vector product `vec3 * vec3`
-->


<!-- v0.4-beta
- [x] fixed convertion from int to unsigned int
- [x] better memory menagement and code cleanup
- [x] initial error handling through enum
- [x] mettere ifndef in SLAP.h, in maniera tale che non devo rifarlo per tutti i file header che includo all'interno?
- [x] Plotter BIL per visualizzare le sezioni della libreria single-header
- [x] Sistemare l'ordine e i nomi dei file .h
	- [x] separare le cartelle dei solutori e la scomposizione delle matrici
	- [x] mettere le routine per la decomposizione in una cartella apposita e separarle dalle routine per la soluzione (separare `mat_decomp_lup` da `mat_solve_lup`)
- [x] benchmark
	- [x] confronto con Python/Scipy
- [x] **CORE**
	- [x] error handling
- [x] **BASIC OPERATIONS**
	- [x] multiplication
		- [x] Strassen
- [x] **DECOMPOSITION**
	- [x] LUp: updated with scale on rows
	- [x] Cholesky factorization
	- [x] Singular Value Decomposition (SVD)
		- [x] Rango numerico tramite SVD
	- [x] Principal Component Analysis (PCA)
- [x] **SOLVER**
	- [x] QR decomposition
		- [x] devo solamente implementare la routine che risolve il sistema
	- [x] Conjugate Gradient: control if matrix is SPD
- [x] **EIGEN**
	- [x] QR decomposition
		- [x] Valori di default per tolleranza/iterazioni e shift di Rayleigh in eigen_qr (eigen_qr.h)
	- [x] inverse method
	- [x] subspace itereration
		- [x] test sugli autovalori
		- [x] il test sugli autovettori non passa al 100%
		- [x] controllo sulla matrice $S$ per calcolare gli autovalori in casi (+lam -lam)
- [x] **ADVANCED OPERATIONS**
	- [x] inverse
		- [x] pseudoinversa di Moore-Penrose (aggiunta in `SVD`)
	- [x] positive defined check
		- [x] Cholesky
	- [x] norms
		- [x] mat_norm_Frobenius ha ancora memory leak e formula errata: fa tmp = mat_transpose(m); tmp = mat_mul(m, tmp); perdendo il primo puntatore, esegue un prodotto $O(n^3)$ inutile e restituisce $\Vert{}A\Vert{}_F^2$ invece della radice quadrata. Va sostituita con un ciclo lineare $O(n^2)$ su m->data e sqrt(sum).
- [x] **SPARSE**
	- [x] core _CSR_
	- [x] solver _CSR_
		- [x] Conjugate gradient
		- [x] Gauss-Sidel
	- [x] eigen
		- [x] Lanczos
-->