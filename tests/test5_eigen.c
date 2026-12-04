#include "../include/SLAP.h" // Simple Linear Algebra Package

#define OUTPUT_FORMAT "%-30s : "

int main()
{
	mat *A, *B, *C, *D, *tmp;
	mat *v;
	TYPE l;
//	mat **eig_vecs;
	mat *vecs = NULL;
	
	mat *X, *Z, *X_rec;
	mat_pca *pca;
	TYPE lam, mse;
	
	
	
	printf(OUTPUT_FORMAT, "eigen_inverse_method");
//	A = mat_init(3,3, (double[]){1,2,3,4,5,2,7,5,9});
	A = mat_init(3,3, (double[]){2,0,3,1,5,-1,3,0,2}); // autovalori: -1, 5, 5
	v = mat_new(3,1);
	l = eigen_inverse_method(A, 0,v, 1.0e-10, 1000); // il piu' vicino e' -1
	if(fabs(l-(-1.0))<1.0e-9) printf("passed\n"); else printf("NOT PASSED!!!\n");
//	printf("%lf\n", l);
	printf(OUTPUT_FORMAT, " ");
	l = eigen_inverse_method(A, 4,v, 1.0e-10, 1000); // il piu' vicino a 4 e' 5
	if(fabs(l-(5.0))<1.0e-9) printf("passed\n"); else printf("NOT PASSED!!!\n");
	
	// TESTARE ANCHE GLI AUTOVETTORI
//	mat_print(v);
	/*
	gli autovettori della matrice A sono
	[1,0,1]^T per lambda=5
	[-1,1/3,1]^T per lambda=-1
	*/
	
	printf(OUTPUT_FORMAT, "eigen_subspace_iter");
	B = eigen_subspace_iter(A, 3, NULL, 1.0e-10, 1000); // restituisce 3 autovalori
	tmp = mat_init(3,1, (double[]){5,5,-1}); // vettore colonna con i 3 autovalori
	if(mat_equal(B,tmp,1.0e-8)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	printf(OUTPUT_FORMAT, " ");
	A = mat_init(4,4, (double[]){2,0,0,0,1,3,0,0,0,2,-1,0,0,0,4,5}); // autovalori: 2, 3, -1, 5
	B = eigen_subspace_iter(A, 4, &vecs, 1.0e-10, 1000); // restituisce 4 autovalori in ordine (dal piu' grande al piu' piccolo)
	tmp = mat_init(4,1, (double[]){5,3,2,-1}); // vettore colonna con i 4 autovalori
	if(mat_equal(B,tmp,1.0e-8)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	
	// TESTARE ANCHE GLI AUTOVETTORI A*v=lambda*v
//	mat_print(vecs);
//	v = mat_getcol(vecs, 0); // prende la prima colonna
//	mat_print(mat_mul(A,v));
//	mat_print(mat_scale(v,mat_get(B,0,0)));
	printf(OUTPUT_FORMAT, " ");
	v = mat_getcol(vecs, 0); // primo autovettore
	C = mat_mul(A,v);
	D = mat_scale(v,mat_get(B,0,0)); // primo autovalore
	if(mat_equal(C,D,1.0e-9)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	printf(OUTPUT_FORMAT, " ");
	v = mat_getcol(vecs, 1); // secondo autovettore
	C = mat_mul(A,v);
	D = mat_scale(v,mat_get(B,1,0)); // secondo autovalore
	if(mat_equal(C,D,1.0e-9)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	printf(OUTPUT_FORMAT, " ");
	v = mat_getcol(vecs, 2); // terzo autovettore
	if(mat_equal(mat_mul(A,v),mat_scale(v,mat_get(B,2,0)),1.0e-9)) printf("passed\n"); else printf("NOT PASSED!!!\n");
//	mat_print(mat_mul(A,v));
//	mat_print(mat_scale(v,mat_get(B,2,0)));
	printf(OUTPUT_FORMAT, " ");
	v = mat_getcol(vecs, 3); // quarto autovettore
	if(mat_equal(mat_mul(A,v),mat_scale(v,mat_get(B,3,0)),1.0e-9)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	
	printf(OUTPUT_FORMAT, "eigen_subspace (2x+-)");
	A = mat_init(4, 4, (TYPE[]){
		0,  3,  4,  0,
		3,  0,  0,  4,
		4,  0,  0, -3,
		0,  4, -3,  0
	}); // autovalori esatti: +5, +5, -5, -5
	vecs = NULL;
	B = eigen_subspace_iter(A, 4, &vecs, 1e-10, 1000);
	tmp = mat_init(4, 1, (TYPE[]){5, 5, -5, -5});
	short ok_vals = (B != NULL && mat_equal(B, tmp, 1e-8)); /* 1. Verifica tutti e 4 gli autovalori */
	short ok_vecs = (vecs != NULL); /* 2. Verifica che ogni colonna j soddisfi A * v_j = lambda_j * v_j */
	if (ok_vecs) {
		unsigned int col;
		for (col = 0; col < 4; col++) {
			mat *vj = mat_getcol(vecs, col);
			mat *Av = mat_mul(A, vj);
			mat *lv = mat_scale(vj, mat_get(B, col, 0));
			if (!mat_equal(Av, lv, 1e-8)) ok_vecs = 0;
			mat_free(vj); mat_free(Av); mat_free(lv);
		}
		/* 3. Verifica che i 4 autovettori siano ortonormali (V^T * V = I_4),
		 *    cioe' che i due autovettori di +5 (e i due di -5) siano distinti! */
		mat *Vt = mat_transpose(vecs);
		mat *VtV = mat_mul(Vt, vecs);
		mat *I4 = mat_eye(4);
		if (!mat_equal(VtV, I4, 1e-8)) ok_vecs = 0;
		mat_free(Vt); mat_free(VtV); mat_free(I4);
	}
	if (ok_vals && ok_vecs) printf("passed\n"); else printf("NOT PASSED!!!\n");
	mat_free(A); mat_free(B); mat_free(tmp); mat_free(vecs);
	
	
	

	printf(OUTPUT_FORMAT, "eigen_power_method");
	A = mat_init(2, 2, (TYPE[]){2, 1, 1, 2}); // autovalori: 3 e 1
	v = mat_new(2, 1);
	lam = eigen_power_method(A, v, 1e-10, 1000);
	if(fabs(lam - 3.0) < 1e-9) printf("passed\n"); else printf("NOT PASSED!!!\n");
	mat_free(A); mat_free(v);

	printf(OUTPUT_FORMAT, "eigen_inverse (vec)");
	A = mat_init(3, 3, (TYPE[]){2, 0, 3, 1, 5, -1, 3, 0, 2}); // autovalori: -1, 5, 5
	v = mat_new(3, 1);
	lam = eigen_inverse_method(A, 0.0, v, 1e-10, 1000); // autovalore -1
	if(mat_equal(mat_mul(A, v), mat_scale(v, lam), 1e-9)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	mat_free(A); mat_free(v);

	printf(OUTPUT_FORMAT, "eigen_subspace (opp)");
	A = mat_init(2, 2, (TYPE[]){0, 5, 5, 0}); // autovalori opposti: 5 e -5
	vecs = NULL;
	B = eigen_subspace_iter(A, 2, &vecs, 1e-10, 1000);
	tmp = mat_init(2, 1, (TYPE[]){5, -5});
	if(mat_equal(B, tmp, 1e-8)) printf("passed\n"); else printf("NOT PASSED!!!\n");
	mat_free(A); mat_free(B); mat_free(tmp); mat_free(vecs);

	printf(OUTPUT_FORMAT, "mat_pca (exact)");
	X = mat_init(4, 3, (TYPE[]){
		1.0, 2.0, 3.0,
		2.0, 4.0, 5.0,
		3.0, 6.0, 8.0,
		4.0, 8.0, 10.0
	});
	pca = mat_pca_fit(X, 3, 0);
	Z = mat_pca_transform(pca, X);
	X_rec = mat_pca_inverse_transform(pca, Z);
	mse = mat_pca_reconstruction_mse(X, X_rec);
	if(mse < 1e-20) printf("passed\n"); else printf("NOT PASSED!!!\n");
	mat_pca_free(pca); mat_free(X); mat_free(Z); mat_free(X_rec);

	printf(OUTPUT_FORMAT, "mat_pca (std+const)");
	X = mat_init(4, 3, (TYPE[]){
		1.0, 5.0, 10.0,
		2.0, 5.0, 20.0,
		3.0, 5.0, 30.0,
		4.0, 5.0, 40.0
	}); // seconda colonna costante (varianza zero)
	pca = mat_pca_fit(X, 3, 1);
	Z = mat_pca_transform(pca, X);
	X_rec = mat_pca_inverse_transform(pca, Z);
	mse = mat_pca_reconstruction_mse(X, X_rec);
	if(mse < 1e-20) printf("passed\n"); else printf("NOT PASSED!!!\n");
	
	
	
	
	
	
	mat_pca_free(pca); mat_free(X); mat_free(Z); mat_free(X_rec);
	
	mat_free(A);
	mat_free(B);
	mat_free(C);
	mat_free(D);
	
	return 0;
}
