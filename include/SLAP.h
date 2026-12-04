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

// INITIAL DEFs:
#include "core/defs.h"

// CORE:
#include "core/datatype.h" // matrix and other data type and menagement
#include "core/basicops.h" // basic operations
#include "core/strmod.h" // matrix structure modification

// DECOMPOSITIONS:
#include "solvers/LUp.h" // LU(P) factorialization with partial pivoting
#include "solvers/QR.h" // QR decomposition
#include "solvers/Cholesky.h" // Cholesky decomposition
#include "solvers/SVD.h" // Singular Value Decomposition
#include "solvers/PCA.h" // Principal Component Analysis

// OPERATIONS:
#include "fun/FUN.h" // additional functions (det, inv, etc.)
#include "solvers/conjgrad.h" // conjugate gradient (SPOSTATO QUA PER mat_is_spd !!!)

// SOLVERS:
#include "solvers/Gauss.h"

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




