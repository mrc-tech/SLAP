/*
	Simple Linear Algebra Package (SLAP)
	Author: Andrea Marchi
*/
#include <stdlib.h>
#include <string.h>	// for memory menagement functions
#include <stdio.h>	// for error messages
#include <math.h>

/*****************************/
#define SLAP_VERSION "0.5-beta"
/*****************************/

#ifndef MRC_SLAP
#define MRC_SLAP

// INITIAL DEFs:
#include "core/defs.h"

// CORE:
#include "core/datatype.h" // matrix and other data type and menagement
#include "core/basicops.h" // basic operations
#include "core/strmod.h" // matrix structure modification

// DECOMPOSITIONS:
#include "decomposition/LUp.h" // LU(P) factorialization with partial pivoting
#include "decomposition/QR.h" // QR decomposition
#include "decomposition/Cholesky.h" // Cholesky decomposition
#include "decomposition/SVD.h" // Singular Value Decomposition
#include "decomposition/PCA.h" // Principal Component Analysis

// OPERATIONS:
#include "operations/mul.h" // multiplication
#include "operations/mul_Strassen.h" // Strassen Multiplication (also Winograd)
#include "operations/det.h" // determinant
#include "operations/inv.h" // inverse matrix
#include "operations/exp.h" // exponent
#include "operations/conj.h" // conjugate matrix
#include "operations/norm.h" // matrix norms
#include "operations/vec_prod.h" // vector product
#include "operations/SPD.h" // check if is Symmetric and Positive Defined

// SOLVERS:
#include "solvers/solvefwd.h" // CHIAMARE DIFFERENTEMENTE E USARE QUESTE FUNZIONI NELLE ROUTINE SUCCESSIVE!!!
#include "solvers/Gauss.h"
#include "solvers/conjgrad.h" // conjugate gradient (richiede mat_is_spd)
#include "solvers/LUp.h"
#include "solvers/QR.h"

// EIGEN:
#include "eigen/eigen_qr.h" // Eigen-analysis using QR decomposition
#include "eigen/eigen_iterative.h" // metodi iterativi
#include "eigen/eigen_inverse_method.h" // inverse method

// SPARSE:
#include "sparse/sparse.h" // matrici sparse in formato CSR
#include "sparse/eigen_Lancsoz.h"


// UTILITIES:
#include "utils/utils.h"
#include "utils/random.h"
#include "utils/constant.h" // scientific constants


#endif /* MRC_SLAP */
