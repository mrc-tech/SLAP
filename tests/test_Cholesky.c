#include <stdio.h>
#include <stdlib.h>
#include "../include/SLAP.h"


#define TEST_TOL ((TYPE)1e-9)

#define ASSERT_TRUE(cond, msg)                                       \
	do {                                                             \
		if (!(cond)) {                                               \
			fprintf(stderr, "  [FAIL] %s (linea %d)\n", (msg), __LINE__); \
			return 0;                                                \
		}                                                            \
	} while (0)


/*
 * TEST 1: Matrice SPD 3x3 con fattori, soluzione e determinante interi esatti
 */
static int test_spd_3x3(void)
{
	static TYPE a_data[] = {
		  4.0,  12.0, -16.0,
		 12.0,  37.0, -43.0,
		-16.0, -43.0,  98.0
	};
	static TYPE l_expected_data[] = {
		 2.0, 0.0, 0.0,
		 6.0, 1.0, 0.0,
		-8.0, 5.0, 3.0
	};
	static TYPE b_data[] = { -68.0, -191.0, 364.0 };
	static TYPE x_expected_data[] = { 1.0, -2.0, 3.0 };

	mat *A, *L_exp, *Lt, *LLt, *b, *x, *x_exp, *L;
	TYPE det_val;
	int ok = 1;

	printf("Test 1: Fattorizzazione 3x3, ricostruzione L*L^T, sistema Ax=b e det(A)...\n");

	A     = mat_init(3, 3, a_data);
	L_exp = mat_init(3, 3, l_expected_data);
	b     = mat_init(3, 1, b_data);
	x_exp = mat_init(3, 1, x_expected_data);

	L = mat_decomp_Chol(A);
	if (!L || slap_errno != SLAP_OK) {
		fprintf(stderr, "  [FAIL] mat_decomp_Chol ha fallito inattesamente (errno=%d)\n", slap_errno);
		ok = 0;
		goto cleanup;
	}

	/* 1a. Confronto diretto con L teorica */
	if (!mat_equal(L, L_exp, TEST_TOL)) {
		fprintf(stderr, "  [FAIL] Matrice L diversa dall'attesa:\n");
		mat_print(L);
		ok = 0;
		goto cleanup;
	}

	/* 1b. Verifica ricostruzione A == L * L^T */
	Lt  = mat_transpose(L);
	LLt = mat_mul(L, Lt);
	if (!mat_equal(A, LLt, TEST_TOL)) {
		fprintf(stderr, "  [FAIL] Ricostruzione L * L^T != A\n");
		ok = 0;
	}
	mat_free(Lt);
	mat_free(LLt);
	if (!ok) goto cleanup;

	/* 1c. Verifica soluzione del sistema lineare A * x = b */
	x = mat_solve_Chol(L, b);
	if (!x || !mat_equal(x, x_exp, TEST_TOL)) {
		fprintf(stderr, "  [FAIL] Soluzione x errata:\n");
		mat_print(x);
		mat_free(x);
		ok = 0;
		goto cleanup;
	}
	mat_free(x);

	/* 1d. Verifica determinante: det(A) = (2 * 1 * 3)^2 = 36 */
	det_val = mat_det_Chol(A);
	if (SLAP_FABS(det_val - (TYPE)36.0) > TEST_TOL) {
		fprintf(stderr, "  [FAIL] det(A) atteso 36.0, ottenuto " SLAP_FORMAT "\n", det_val);
		ok = 0;
	}

cleanup:
	mat_free(L);
	mat_free(A);
	mat_free(L_exp);
	mat_free(b);
	mat_free(x_exp);

	if (ok) printf("  [PASS]\n");
	return ok;
}


/*
 * TEST 2: Confronto incrociato su matrice 4x4 SPD con LUP e mat_det di SLAP
 */
static int test_crosscheck_4x4(void)
{
	/* Matrice tridiagonale a dominanza diagonale stretta (SPD, det = 209) */
	static TYPE a4_data[] = {
		 4.0, -1.0,  0.0,  0.0,
		-1.0,  4.0, -1.0,  0.0,
		 0.0, -1.0,  4.0, -1.0,
		 0.0,  0.0, -1.0,  4.0
	};
	static TYPE b4_data[] = { 3.0, 2.0, 2.0, 3.0 }; /* Soluzione esatta: [1, 1, 1, 1]^T */

	mat *A, *b, *x_chol, *x_lup, *L;
	mat_lup *lu;
	TYPE det_chol, det_lu;
	int ok = 1;

	printf("Test 2: Confronto incrociato 4x4 Cholesky vs LUP...\n");

	A  = mat_init(4, 4, a4_data);
	b  = mat_init(4, 1, b4_data);

	L      = mat_decomp_Chol(A);
	lu     = mat_decomp_lup(A);
	x_chol = mat_solve_Chol(L, b);
	x_lup  = mat_solve_lup(lu, b);

	if (!L || !lu || !x_chol || !x_lup) {
		fprintf(stderr, "  [FAIL] Errore di allocazione o risoluzione nel test 4x4\n");
		ok = 0;
		goto cleanup;
	}

	if (!mat_equal(x_chol, x_lup, TEST_TOL)) {
		fprintf(stderr, "  [FAIL] Discrepanza tra soluzione Cholesky e LUP\n");
		ok = 0;
	}

	det_chol = mat_det_Chol(A);
	det_lu   = mat_det(A);
	if (SLAP_FABS(det_chol - det_lu) > TEST_TOL) {
		fprintf(stderr, "  [FAIL] Discrepanza determinante: chol=" SLAP_FORMAT " vs lu=" SLAP_FORMAT "\n",
		        det_chol, det_lu);
		ok = 0;
	}

cleanup:
	mat_free(x_chol);
	mat_free(x_lup);
	mat_free(L);
	mat_lup_free(lu);
	mat_free(A);
	mat_free(b);

	if (ok) printf("  [PASS]\n");
	return ok;
}


/*
 * TEST 3: Gestione errori su matrici non valide
 */
static int test_error_cases(void)
{
	/* Simmetrica ma indefinita (autovalori 3 e -1) */
	static TYPE indef_data[] = {
		1.0, 2.0,
		2.0, 1.0
	};
	/* Simmetrica semidefinita positiva / singolare (rango 1) */
	static TYPE semidef_data[] = {
		1.0, 1.0,
		1.0, 1.0
	};
	/* Non simmetrica */
	static TYPE nonsym_data[] = {
		4.0, 12.0,
		0.0, 37.0
	};
	/* Rettangolare 2x3 */
	static TYPE rect_data[] = {
		1.0, 2.0, 3.0,
		4.0, 5.0, 6.0
	};

	mat *M, *L;

	printf("Test 3: Verifica gestione errori (indefinita, singolare, asimmetrica, dim, NULL)...\n");

	/* 3a. Puntatore NULL */
	L = mat_decomp_Chol(NULL);
	ASSERT_TRUE(L == NULL && slap_errno == SLAP_ERR_NULL, "Atteso SLAP_ERR_NULL su input NULL");

	/* 3b. Matrice non quadrata */
	M = mat_init(2, 3, rect_data);
	L = mat_decomp_Chol(M);
	mat_free(M);
	ASSERT_TRUE(L == NULL && slap_errno == SLAP_ERR_DIM, "Atteso SLAP_ERR_DIM su matrice 2x3");

	/* 3c. Matrice non simmetrica */
	M = mat_init(2, 2, nonsym_data);
	L = mat_decomp_Chol(M);
	mat_free(M);
	ASSERT_TRUE(L == NULL && slap_errno == SLAP_ERR_NOT_SPD, "Atteso SLAP_ERR_NOT_SPD su matrice asimmetrica");

	/* 3d. Matrice simmetrica ma non definita positiva */
	M = mat_init(2, 2, indef_data);
	L = mat_decomp_Chol(M);
	mat_free(M);
	ASSERT_TRUE(L == NULL && slap_errno == SLAP_ERR_NOT_SPD, "Atteso SLAP_ERR_NOT_SPD su matrice indefinita");

	/* 3e. Matrice simmetrica semidefinita positiva (diag_val == 0) */
	M = mat_init(2, 2, semidef_data);
	L = mat_decomp_Chol(M);
	mat_free(M);
	ASSERT_TRUE(L == NULL && slap_errno == SLAP_ERR_NOT_SPD, "Atteso SLAP_ERR_NOT_SPD su matrice singolare");

	printf("  [PASS]\n");
	return 1;
}


int main(void)
{
	int passed = 0;
	int total  = 3;

	printf("=== SLAP Cholesky Test Suite ===\n\n");

	passed += test_spd_3x3();
	passed += test_crosscheck_4x4();
	passed += test_error_cases();

	printf("\nRisultato: %d/%d test superati.\n", passed, total);
	return (passed == total) ? EXIT_SUCCESS : EXIT_FAILURE;
}
